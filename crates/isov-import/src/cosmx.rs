//! CosMx 的转录本、轮廓和 metadata 共享全局像素坐标和视野内的细胞编号。
use std::collections::HashMap;
use std::path::{Path, PathBuf};

use crate::{lower_name, table};
use anyhow::{Context, Result, ensure};
use isov_core::{Affine, Builder, Geometry, Progress, SpotShape, lang::tr};

pub fn global(header: &[String]) -> bool {
    ["x_global_px", "y_global_px"].iter().all(|name| table::find(header, &[name]).is_some())
}

pub fn is_tx(name: &str) -> bool {
    let name = name.strip_suffix(".gz").unwrap_or(name);
    name == "tx_file.csv" || name.ends_with("_tx_file.csv")
}

fn unique(dir: &Path, matches: impl Fn(&str) -> bool) -> Option<PathBuf> {
    let mut files = dir.read_dir().ok()?.flatten().map(|e| e.path()).filter(|p| matches(&lower_name(p)) && p.is_file());
    let path = files.next()?;
    files.next().is_none().then_some(path)
}

pub fn transcripts(dir: &Path) -> Option<PathBuf> {
    unique(dir, is_tx)
}

pub fn polygons(tx: &Path) -> Option<PathBuf> {
    let name = tx.file_name()?.to_str()?;
    let start = lower_name(tx).rfind("tx_file.csv")?;
    let prefix = name.get(..start)?.trim_end_matches('_');
    let expected = if prefix.is_empty() { "polygons.csv".to_owned() } else { format!("{prefix}-polygons.csv") };
    let p = tx.with_file_name(expected);
    p.is_file().then_some(p)
}

pub fn pixel_size(path: &Path, warning: &mut Option<String>) -> f64 {
    path.parent().and_then(scale).unwrap_or_else(|| {
        *warning = Some(
            tr("请核对 CosMx 像素大小，暂用 0.12028 μm。", "Verify the assumed CosMx pixel size of 0.12028 µm.").into(),
        );
        0.12028
    })
}

pub fn metadata(source: &Path) -> Option<PathBuf> {
    let name = source.file_name()?.to_str()?;
    let lower = name.to_ascii_lowercase();
    let stem = lower.strip_suffix(".gz").unwrap_or(&lower);
    let start = stem.strip_suffix("exprmat_file.csv").or_else(|| stem.strip_suffix("tx_file.csv"))?.len();
    let prefix = &name[..start];
    ["csv", "csv.gz"]
        .iter()
        .map(|ext| source.with_file_name(format!("{prefix}metadata_file.{ext}")))
        .find(|p| p.is_file())
}

pub fn matrix(dir: &Path) -> Option<PathBuf> {
    // 多份转录本表没有唯一入口时，也不能退回去擅自选中另一份矩阵。
    if dir.read_dir().ok()?.flatten().any(|e| is_tx(&lower_name(&e.path())) && e.path().is_file()) {
        return None;
    }
    let file = unique(dir, |n| {
        let name = n.strip_suffix(".gz").unwrap_or(n);
        name == "exprmat_file.csv" || name.ends_with("_exprmat_file.csv")
    })?;
    let cells = table::header(&metadata(&file)?).ok()?;
    if !["fov", "cell_ID", "CenterX_global_px", "CenterY_global_px"]
        .iter()
        .all(|key| table::find(&cells, &[key]).is_some())
    {
        return None;
    }
    let header = table::header(&file).ok()?;
    (header.len() > 2 && header[0].eq_ignore_ascii_case("fov") && header[1].eq_ignore_ascii_case("cell_ID"))
        .then_some(file)
}

/// 只有细胞矩阵时，表达量定位在细胞中心。没有细胞归属的计数不能定位。
pub fn import_cells(
    path: &Path,
    out: &Path,
    sample: &str,
    unit: f64,
    progress: &Progress,
    report: &mut crate::Report,
) -> Result<Option<Affine>> {
    let meta = metadata(path).context("missing CosMx metadata")?;
    report.input("expression", &meta, None);
    let header = table::header(&meta)?;
    let cols = ["fov", "cell_ID", "CenterX_global_px", "CenterY_global_px"].map(|key| table::find(&header, &[key]));
    let mut centers = HashMap::new();
    let mut origin = [f64::MAX; 2];
    table::rows(
        &meta,
        &cols,
        |row| {
            let fov = row[0].text()?.context("missing fov")?.parse::<u32>()?;
            let id = row[1].text()?.context("missing cell_ID")?.parse::<u32>()?;
            let xy = [row[2].num()? * unit, row[3].num()? * unit];
            ensure!(xy.iter().all(|x| x.is_finite()), "invalid CosMx center");
            for i in 0..2 {
                origin[i] = origin[i].min(xy[i].floor());
            }
            ensure!(centers.insert((fov, id), xy).is_none(), "duplicate CosMx center {fov}_{id}");
            Ok(())
        },
        |f| progress.report(tr("读取细胞中心", "Reading cell centers"), f),
    )?;
    ensure!(!centers.is_empty(), "empty CosMx metadata");
    let geometry =
        Geometry { unit_um: 0.1, origin_um: origin, tile_size: 1024, spot_shape: SpotShape::Point, spot_um: 0. };
    let mut b = Builder::new(out, crate::Platform::CosmxCells.id(), sample, geometry)?;
    let mut csv = csv::Reader::from_reader(table::open_text(path)?.reader);
    let mut seen = std::collections::HashSet::new();
    for gene in csv.headers()?.iter().skip(2) {
        ensure!(!gene.is_empty() && seen.insert(gene.to_owned()), "invalid or duplicate CosMx target {gene}");
        b.add_gene(gene, gene);
    }
    let mut record = csv::ByteRecord::new();
    let (mut skipped, mut n) = (0u64, 0usize);
    let total = centers.len();
    while csv.read_byte_record(&mut record)? {
        let fov = table::parse_u32(record.get(0))?;
        let id = table::parse_u32(record.get(1))?;
        if id == 0 {
            for v in record.iter().skip(2) {
                skipped += table::parse_u32(Some(v))? as u64;
            }
            continue;
        }
        let center =
            centers.remove(&(fov, id)).with_context(|| format!("missing or repeated CosMx cell {fov}_{id}"))?;
        let [x, y] = [0, 1].map(|k| ((center[k] - origin[k]) / geometry.unit_um).floor() as u32);
        for (i, v) in record.iter().skip(2).enumerate() {
            if v != b"0" {
                b.push(i as u32, x, y, table::parse_u32(Some(v))?)?;
            }
        }
        n += 1;
        if n.is_multiple_of(1024) {
            progress.report(tr("读取细胞表达矩阵", "Reading cell matrix"), n as f32 / total as f32)?;
        }
    }
    report.removed("no_cell", "umi", skipped, None);
    ensure!(centers.is_empty(), "CosMx matrix missing {} cells", centers.len());
    report.push(format!(
        "{} {skipped}",
        tr("表达量按细胞中心显示。已略去无细胞归属的计数", "Counts shown at cell centers. Unassigned counts omitted:")
    ));
    b.finish(progress)?;
    Ok(Some(Affine::scale_offset(unit, [0.; 2])))
}

pub fn scale(dir: &Path) -> Option<f64> {
    let path = unique(&dir.join("RunSummary"), |n| n.ends_with("exptconfig.txt"))?;
    let config = std::fs::read_to_string(path).ok()?;
    let nm = config.lines().find_map(|s| s.trim().strip_prefix("ImPixel_nm:"))?.trim().parse::<f64>().ok()?;
    (nm.is_finite() && nm > 0.).then_some(nm / 1000.)
}
