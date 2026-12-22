//! 单文库靶向 Visium 的 Space Ranger 分子表。只在没有 MTX 时自动选择。
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, ensure};
use isov_core::{Affine, Builder, Progress, lang::tr};
use rust_hdf5::H5File;

use crate::{Report, mtx};

pub fn find(dir: &Path) -> Option<PathBuf> {
    let h5 = dir.join("molecule_info.h5");
    (h5.is_file() && dir.join("spatial/tissue_positions.csv").is_file()).then_some(h5)
}

#[derive(serde::Deserialize)]
struct Library {
    library_type: String,
    gem_group: u32,
    target_set_name: Option<String>,
}

fn open(path: &Path) -> Result<(H5File, Library)> {
    let f = H5File::options().best_effort_locking().open(path)?;
    let info = f.dataset("library_info")?.read_strings()?;
    let mut libs: Vec<Library> = serde_json::from_str(info.first().context("empty library_info")?)?;
    let lib = libs.pop().context("no libraries")?;
    ensure!(
        libs.is_empty() && lib.library_type == "Gene Expression" && lib.gem_group > 0,
        "expected a single Visium Gene Expression library"
    );
    let target = lib.target_set_name.as_deref().context("expected a targeted Visium library")?;
    ensure!(!target.is_empty() && !target.contains('/'), "invalid target set name");
    f.dataset(&format!("features/target_sets/{target}"))?;
    for key in ["barcode_info/pass_filter", "barcodes", "barcode_idx", "feature_idx", "features/id", "features/name"] {
        f.dataset(key)?;
    }
    Ok((f, lib))
}

pub fn validate(path: &Path) -> Result<()> {
    open(path)?;
    Ok(())
}

pub fn import(
    path: &Path,
    out: &Path,
    sample: &str,
    pitch_um: f64,
    progress: &Progress,
    report: &mut Report,
) -> Result<Option<Affine>> {
    let (f, lib) = open(path)?;
    let positions = path.with_file_name("spatial").join("tissue_positions.csv");
    report.input("expression", &positions, None);
    let codes = f.dataset("barcodes")?.read_strings()?;
    let barcodes = codes.iter().map(|code| Ok(format!("{code}-{}", lib.gem_group)));
    let layout = mtx::layout(&positions, barcodes, true, pitch_um, report)?;
    let mut b = Builder::new(out, "spot-matrix", sample, layout.geometry)?;
    layout.add_spots(&mut b)?;

    // pass_filter 的三列是 barcode、文库和基因组的下标。
    let pass = f.dataset("barcode_info/pass_filter")?;
    ensure!(matches!(pass.shape()?.as_slice(), [_, 3]), "invalid barcode_info/pass_filter");
    let mut keep = vec![false; codes.len()];
    for row in pass.read_numeric_as::<u64>()?.as_chunks::<3>().0 {
        ensure!(row[1..] == [0, 0], "expected one library and one genome");
        let i = usize::try_from(row[0])?;
        ensure!(i < codes.len() && layout.grid[i][0] != u32::MAX, "missing position for barcode {i}");
        keep[i] = true;
    }

    let ids = f.dataset("features/id")?.read_strings()?;
    let names = f.dataset("features/name")?.read_strings()?;
    ensure!(ids.len() == names.len(), "inconsistent features");
    let target = lib.target_set_name.context("missing target set")?;
    let mut genes = vec![None; ids.len()];
    for i in f.dataset(&format!("features/target_sets/{target}"))?.read_numeric_as::<u32>()? {
        let i = i as usize;
        ensure!(i < genes.len() && genes[i].is_none(), "invalid target index {i}");
        genes[i] = Some(b.add_gene(&ids[i], &names[i]));
    }

    // 每行已经是去重后的一个 UMI。count 是支持它的 reads 数，不能累加为表达量。
    let barcodes = f.dataset("barcode_idx")?;
    let features = f.dataset("feature_idx")?;
    let shape = barcodes.shape()?;
    ensure!(shape.len() == 1 && features.shape()? == shape, "inconsistent molecule columns");
    let n = shape[0];
    let mut at = 0;
    let (mut filtered, mut off_target) = (0u64, 0u64);
    while at < n {
        let len = (n - at).min(1 << 20);
        let spots = barcodes.read_numeric_slice_as::<u64>(&[at], &[len])?;
        let keys = features.read_numeric_slice_as::<u32>(&[at], &[len])?;
        for (&spot, &key) in spots.iter().zip(&keys) {
            let i = usize::try_from(spot)?;
            let gene = genes.get(key as usize).context("invalid feature_idx")?;
            match gene {
                _ if !*keep.get(i).context("invalid barcode_idx")? => filtered += 1,
                None => off_target += 1,
                Some(gene) => {
                    let [x, y] = layout.grid[i];
                    b.push(*gene, x, y, 1)?;
                }
            }
        }
        at += len;
        progress.report(tr("读取分子表", "Reading molecules"), at as f32 / n as f32)?;
    }
    report.removed("filtered_barcode", "umi", filtered, None);
    report.removed("not_targeted", "umi", off_target, None);
    report.push(
        tr(
            "仅计入通过过滤的捕获点和靶标基因，每个分子计一次。",
            "Counted one UMI per molecule for passing barcodes and target genes.",
        )
        .into(),
    );
    b.finish(progress)?;
    Ok(Some(Affine::scale_offset(layout.um, [0.; 2])))
}
