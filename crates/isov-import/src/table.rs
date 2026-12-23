//! 行式表格：GEM、转录本坐标表、细胞边界顶点表。支持 csv/tsv（可 gzip）和 parquet。

use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

use anyhow::{Context, Result, bail, ensure};
use flate2::read::MultiGzDecoder;
use parquet::arrow::ProjectionMask;
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
use isov_core::lang::tr;
use isov_core::{Affine, Builder, Geometry, Polygon, Problem, Progress, SegmentationWriter, SpotShape};

use crate::{Genes, Report, h5ad};

const GENE: &[&str] = &["feature_name", "gene", "geneName", "gene_name", "target", "geneID", "gene_id"];
const X: &[&str] = &["x_location", "global_x", "x_global_px", "x"];
const Y: &[&str] = &["y_location", "global_y", "y_global_px", "y"];
const COUNT: &[&str] = &["MIDCount", "MIDCounts", "UMICount", "count", "counts"];
const EXON: &[&str] = &["ExonCount", "ExonCounts"];
const QV: &[&str] = &["qv"];
const CELL: &[&str] = &["cell_id", "cellID", "cell", "label_id", "EntityID"];
const VX: &[&str] = &["vertex_x", "x"];
const VY: &[&str] = &["vertex_y", "y"];

/// Xenium 官方流程使用的质量阈值。
const MIN_QV: f64 = 20.0;
/// 转录本坐标的量化步长，远小于光学定位精度。
const TRANSCRIPT_UNIT_UM: f64 = 0.1;

pub enum Kind {
    Gem,
    Transcripts,
    Unknown(#[allow(dead_code)] Vec<String>),
}

pub fn is_table(name: &str) -> bool {
    let name = name.strip_suffix(".gz").unwrap_or(name);
    [".gem", ".csv", ".tsv", ".txt", ".parquet"].iter().any(|e| name.ends_with(e))
}

fn is_parquet(path: &Path) -> bool {
    path.extension().is_some_and(|e| e.eq_ignore_ascii_case("parquet"))
}

/// 统计从磁盘读了多少字节，用来估计进度。
struct Counting<R> {
    inner: R,
    read: Arc<AtomicU64>,
}

impl<R: Read> Read for Counting<R> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let n = self.inner.read(buf)?;
        self.read.fetch_add(n as u64, Ordering::Relaxed);
        Ok(n)
    }
}

pub struct Text {
    pub reader: Box<dyn BufRead>,
    read: Arc<AtomicU64>,
    size: u64,
}

impl Text {
    pub fn fraction(&self) -> f32 {
        fraction(&self.read, self.size)
    }
}

fn fraction(read: &AtomicU64, size: u64) -> f32 {
    read.load(Ordering::Relaxed) as f32 / size.max(1) as f32
}

/// 打开文本文件，按内容而不是扩展名判断是否 gzip。
pub fn open_text(path: &Path) -> Result<Text> {
    let file = File::open(path).with_context(|| path.display().to_string())?;
    let size = file.metadata()?.len();
    let read = Arc::new(AtomicU64::new(0));
    let mut raw = BufReader::with_capacity(1 << 20, Counting { inner: file, read: read.clone() });
    let reader: Box<dyn BufRead> = if raw.fill_buf()?.starts_with(&[0x1F, 0x8B]) {
        Box::new(BufReader::with_capacity(1 << 20, MultiGzDecoder::new(raw)))
    } else {
        Box::new(raw)
    };
    Ok(Text { reader, read, size })
}

struct Delimited {
    csv: csv::Reader<Box<dyn BufRead>>,
    header: Vec<String>,
    read: Arc<AtomicU64>,
    size: u64,
}

fn open_delimited(path: &Path) -> Result<Delimited> {
    let Text { mut reader, read, size } = open_text(path)?;
    let mut line = String::new();
    loop {
        line.clear();
        ensure!(reader.read_line(&mut line)? > 0, "{}", tr("文件是空的", "the file is empty"));
        if !line.starts_with('#') && !line.trim().is_empty() {
            break;
        }
    }
    let line = line.trim_start_matches('\u{feff}').trim_end();
    let delimiter = if line.contains('\t') { b'\t' } else { b',' };
    let header = line.split(delimiter as char).map(|c| c.trim().trim_matches('"').to_owned()).collect();
    let csv = csv::ReaderBuilder::new().has_headers(false).delimiter(delimiter).flexible(true).from_reader(reader);
    Ok(Delimited { csv, header, read, size })
}

fn parquet_columns(path: &Path) -> Result<Vec<String>> {
    let b = ParquetRecordBatchReaderBuilder::try_new(File::open(path)?)?;
    Ok(b.schema().fields().iter().map(|f| f.name().clone()).collect())
}

pub fn find(header: &[String], names: &[&str]) -> Option<usize> {
    names.iter().find_map(|n| header.iter().position(|h| h.eq_ignore_ascii_case(n)))
}

fn require(header: &[String], names: &[&str]) -> Result<usize> {
    match find(header, names) {
        Some(i) => Ok(i),
        None => bail!(Problem::new(
            "missing_column",
            format!("{} {}", tr("缺少列", "missing column"), names.join(" / ")),
            format!("{} {}", tr("文件里的列：", "columns in the file:"), header.join(", ")),
        )),
    }
}

pub fn kind(path: &Path) -> Result<Kind> {
    let header = if is_parquet(path) { parquet_columns(path)? } else { open_delimited(path)?.header };
    let has = |names| find(&header, names).is_some();
    let gem = has(&["geneID"]) && has(&["x"]) && has(&["y"]) && has(&COUNT[..3]);
    Ok(if gem {
        Kind::Gem
    } else if has(GENE) && has(X) && has(Y) {
        Kind::Transcripts
    } else {
        Kind::Unknown(header)
    })
}

/// 表格中的一行，按请求的列顺序给出文本。数值列也以文本传递，由使用方解析。
pub enum Cell<'a> {
    Text(&'a [u8]),
    Num(f64),
    Missing,
}

impl Cell<'_> {
    pub fn text(&self) -> Result<Option<std::borrow::Cow<'_, str>>> {
        Ok(match self {
            Cell::Text(b) => Some(std::str::from_utf8(b).context(tr("不是 UTF-8 文本", "not UTF-8 text"))?.into()),
            Cell::Num(v) => Some(v.to_string().into()),
            Cell::Missing => None,
        })
    }

    pub fn num(&self) -> Result<f64> {
        Ok(match self {
            Cell::Num(v) => *v,
            Cell::Text(b) => std::str::from_utf8(b)?.trim().parse().with_context(|| {
                format!("{}: {:?}", tr("不是数字", "not a number"), String::from_utf8_lossy(b))
            })?,
            Cell::Missing => bail!("{}", tr("缺少数值", "missing value")),
        })
    }
}

/// 逐行读取指定的列。`columns` 是表头中的下标，`None` 表示该列不存在。
pub fn rows(
    path: &Path,
    columns: &[Option<usize>],
    mut each: impl FnMut(&[Cell]) -> Result<()>,
    mut tick: impl FnMut(f32) -> Result<()>,
) -> Result<()> {
    if is_parquet(path) {
        return parquet_rows(path, columns, each, tick);
    }
    if h5ad::is_h5ad(path) {
        return h5ad::rows(path, columns, each, tick);
    }
    let mut d = open_delimited(path)?;
    let mut rec = csv::ByteRecord::new();
    let mut n = 0u64;
    while d.csv.read_byte_record(&mut rec)? {
        let cells = columns
            .iter()
            .map(|c| c.and_then(|i| rec.get(i)).filter(|b| !b.is_empty()).map_or(Cell::Missing, Cell::Text));
        with_cells(cells, &mut each).with_context(|| format!("{} {}", tr("数据行", "data row"), n + 1))?;
        n += 1;
        if n.is_multiple_of(1 << 20) {
            tick(fraction(&d.read, d.size))?;
        }
    }
    Ok(())
}

// Keep the common expression-only path allocation-free. Review tables can be wider.
fn with_cells<'a>(cells: impl ExactSizeIterator<Item = Cell<'a>>, each: &mut impl FnMut(&[Cell]) -> Result<()>) -> Result<()> {
    let n = cells.len();
    let mut buf = [const { Cell::Missing }; 16];
    if n > buf.len() {
        return each(&cells.collect::<Vec<_>>());
    }
    for (dst, value) in buf.iter_mut().zip(cells) {
        *dst = value;
    }
    each(&buf[..n])
}

fn parquet_rows(
    path: &Path,
    columns: &[Option<usize>],
    mut each: impl FnMut(&[Cell]) -> Result<()>,
    mut tick: impl FnMut(f32) -> Result<()>,
) -> Result<()> {
    use arrow_array::cast::AsArray;
    use arrow_array::types::Float64Type;
    use arrow_array::{Array, ArrayRef};
    use arrow_schema::DataType;

    let b = ParquetRecordBatchReaderBuilder::try_new(File::open(path)?)?;
    let names: Vec<String> = b.schema().fields().iter().map(|f| f.name().clone()).collect();
    let total = b.metadata().file_metadata().num_rows().max(1);
    let wanted: Vec<Option<&String>> = columns.iter().map(|c| c.map(|i| &names[i])).collect();
    let mask = ProjectionMask::roots(b.parquet_schema(), columns.iter().flatten().copied());
    let mut done = 0i64;
    for batch in b.with_projection(mask).with_batch_size(65_536).build()? {
        let batch = batch?;
        enum Col {
            Text(ArrayRef),
            Binary(ArrayRef),
            Num(ArrayRef),
            None,
        }
        let cols: Vec<Col> = wanted
            .iter()
            .map(|name| -> Result<Col> {
                let Some(name) = name else { return Ok(Col::None) };
                let a = batch.column_by_name(name).context("column")?;
                // 64 位细胞编号可能超过 f64 的精确整数范围。
                let wide_id = matches!(a.data_type(), DataType::Int64 | DataType::UInt64)
                    && (crate::metadata::ID.iter().chain(["fov", "transcript_id", "molecule_id"].iter()).any(|id| name.eq_ignore_ascii_case(id))
                        || review_column(name));
                let is_num = !wide_id
                    && (a.data_type().is_numeric() || a.data_type() == &DataType::Boolean);
                Ok(if matches!(a.data_type(), DataType::Binary | DataType::LargeBinary) && name.eq_ignore_ascii_case("Geometry") {
                    Col::Binary(arrow_cast::cast(a, &DataType::Binary)?)
                } else if is_num {
                    Col::Num(arrow_cast::cast(a, &DataType::Float64)?)
                } else {
                    Col::Text(arrow_cast::cast(a, &DataType::Utf8)?)
                })
            })
            .collect::<Result<_>>()?;
        for i in 0..batch.num_rows() {
            let cells = cols
                .iter()
                .map(|c| match c {
                    Col::Text(a) if a.is_valid(i) => Cell::Text(a.as_string::<i32>().value(i).as_bytes()),
                    Col::Binary(a) if a.is_valid(i) => Cell::Text(a.as_binary::<i32>().value(i)),
                    Col::Num(a) if a.is_valid(i) => Cell::Num(a.as_primitive::<Float64Type>().value(i)),
                    _ => Cell::Missing,
                });
            with_cells(cells, &mut each)?;
        }
        done += batch.num_rows() as i64;
        tick(done as f32 / total as f32)?;
    }
    Ok(())
}

pub fn header(path: &Path) -> Result<Vec<String>> {
    if is_parquet(path) {
        parquet_columns(path)
    } else if h5ad::is_h5ad(path) {
        h5ad::header(path)
    } else {
        Ok(open_delimited(path)?.header)
    }
}

pub(crate) fn parse_u32(b: Option<&[u8]>) -> Result<u32> {
    let b = b.context(tr("列数不足", "too few columns"))?.trim_ascii();
    let mut v = 0u32;
    ensure!(!b.is_empty(), "{}", tr("缺少数值", "missing value"));
    for &c in b {
        ensure!(
            c.is_ascii_digit(),
            "{}: {:?}",
            tr("应为非负整数", "expected a non-negative integer"),
            String::from_utf8_lossy(b)
        );
        v = v.checked_mul(10).and_then(|v| v.checked_add((c - b'0') as u32)).context("integer overflow")?;
    }
    Ok(v)
}

pub(crate) fn stereo_geometry() -> Geometry {
    // DNB 中心距 500 nm，直径约 220 nm；按占满格子显示，便于看清。
    Geometry { unit_um: 0.5, origin_um: [0.0; 2], tile_size: 256, spot_shape: SpotShape::Square, spot_um: 0.5 }
}

/// 外显子 UMI 是全部 UMI 的一部分，不可能更多。个别记录矛盾时以 UMI 数为准，并计入 `excess`。
pub(crate) fn cap_exon(exon: u32, count: u32, excess: &mut u64) -> u32 {
    *excess += exon.saturating_sub(count) as u64;
    exon.min(count)
}

pub(crate) fn note_exon_excess(excess: u64, report: &mut Report) {
    if excess > 0 {
        report.removed("exon_exceeds_count", "exon_umi", excess, None);
        report.push(format!(
            "{} {excess}",
            tr("外显子计数超过总计数的部分已略去，数量", "exon counts above the total count of their record omitted:")
        ));
    }
}

/// GEM：`geneID [geneName] x y MIDCount ...`，坐标是 DNB 编号。
pub fn import_gem(path: &Path, out: &Path, sample: &str, progress: &Progress, report: &mut Report) -> Result<Option<Affine>> {
    for line in open_text(path)?.reader.lines().take(50) {
        let line = line?;
        if !line.starts_with('#') {
            break;
        }
        if let Some((k, v)) = line.trim_start_matches('#').split_once('=')
            && matches!(k.trim(), "OffsetX" | "OffsetY")
            && v.trim() != "0"
        {
            report.parameter(&format!("gem_{}", k.trim()), v.trim());
            report.push(format!(
                "{} {}",
                line.trim(),
                tr(
                    "：坐标按文件原样保留。若染色图与表达错位，请在导入图像时填写偏移",
                    ": coordinates kept as written; if images look shifted, set an offset when adding them"
                )
            ));
        }
    }
    let mut d = open_delimited(path)?;
    let id = require(&d.header, &["geneID"])?;
    let name = find(&d.header, &["geneName", "gene_name"]).unwrap_or(id);
    let (x, y) = (require(&d.header, &["x"])?, require(&d.header, &["y"])?);
    let count = require(&d.header, COUNT)?;
    let exon = find(&d.header, EXON);
    let used = [Some(id), Some(name), Some(x), Some(y), Some(count), exon];
    report.columns_not_imported(d.header.iter().enumerate().filter(|(i, _)| !used.contains(&Some(*i))).map(|(_, h)| h));

    let geometry = stereo_geometry();
    let mut b = Builder::new(out, "stereo-seq", sample, geometry)?;
    if exon.is_some() {
        b = b.with_exon();
    }
    let mut excess = 0u64;
    let mut genes = Genes::default();
    let mut rec = csv::ByteRecord::new();
    let mut n = 0u64;
    while d.csv.read_byte_record(&mut rec)? {
        let mut row = || -> Result<()> {
            let key = rec.get(id).context(tr("列数不足", "too few columns"))?;
            let g = genes.get(&mut b, key, || String::from_utf8_lossy(rec.get(name).unwrap_or(key)).into_owned());
            let (x, y, n) = (parse_u32(rec.get(x))?, parse_u32(rec.get(y))?, parse_u32(rec.get(count))?);
            match exon {
                Some(e) => b.push_exon(g, x, y, n, cap_exon(parse_u32(rec.get(e))?, n, &mut excess)),
                None => b.push(g, x, y, n),
            }
        };
        row().with_context(|| format!("{} {}", tr("数据行", "data row"), n + 1))?;
        n += 1;
        if n.is_multiple_of(1 << 20) {
            progress.report(tr("读取表达", "Reading expression"), fraction(&d.read, d.size))?;
        }
    }
    note_exon_excess(excess, report);
    b.finish(progress)?;
    Ok(Some(Affine::scale_offset(geometry.unit_um, geometry.origin_um)))
}

fn review_column(name: &str) -> bool {
    let name = name.to_ascii_lowercase();
    matches!(name.as_str(), "cell_id" | "overlaps_nucleus" | "qv" | "z_location" | "nucleus_distance")
        || name.starts_with("assignment_") || name.starts_with("meta_")
}

/// 单分子坐标表。表达量化到 0.1 µm，检查图层保留原始坐标。
pub fn import_transcripts(
    path: &Path,
    out: &Path,
    sample: &str,
    unit_um: f64,
    review: bool,
    progress: &Progress,
    report: &mut Report,
) -> Result<Option<Affine>> {
    let h = header(path)?;
    let cols = [Some(require(&h, GENE)?), Some(require(&h, X)?), Some(require(&h, Y)?), find(&h, COUNT), find(&h, QV)];
    if cols[4].is_some() {
        report.parameter("min_qv", MIN_QV);
    }
    // 单分子表的列比表达需要的多：z、细胞归属等只在逐分子检查时保留。
    let id = find(&h, &["transcript_id", "molecule_id"]);
    report.columns_not_imported(h.iter().enumerate().filter(|(i, name)| {
        let kept = review && (Some(*i) == id || review_column(name));
        !kept && !cols[..4].contains(&Some(*i))
    }).map(|(_, name)| name));
    let keep = |c: &[Cell]| -> Result<bool> { Ok(matches!(c[4], Cell::Missing) || c[4].num()? >= MIN_QV) };

    // 坐标可能为负，先扫一遍确定原点。
    let mut lo = [f64::MAX; 2];
    let stage = tr("扫描坐标范围", "Scanning coordinates");
    rows(
        path,
        &cols,
        |c| {
            if keep(c)? {
                for k in 0..2 {
                    lo[k] = lo[k].min(c[k + 1].num()? * unit_um);
                }
            }
            Ok(())
        },
        |f| progress.report(stage, f),
    )?;
    // 原点非负时保持 0，这样坐标与原始文件一致。
    let origin = lo.map(|v| if v < 0.0 { v.floor() } else { 0.0 });
    let geometry = Geometry {
        unit_um: TRANSCRIPT_UNIT_UM,
        origin_um: origin,
        tile_size: 1024,
        spot_shape: SpotShape::Point,
        spot_um: 0.0,
    };
    let mut b = Builder::new(out, "transcripts", sample, geometry)?;
    let mut cols = cols.to_vec();
    let mut writer = if review {
        let mut names = vec![id.map_or_else(|| "source_row".to_owned(), |i| h[i].clone())];
        cols.push(id);
        for (i, name) in h.iter().enumerate().filter(|(_, name)| review_column(name)) {
            ensure!(!names.iter().any(|n| n.eq_ignore_ascii_case(name)), "duplicate transcript column {name}");
            names.push(name.clone());
            cols.push(Some(i));
        }
        ensure!(names.len() > 1, "{}", tr("未找到 cell_id、assignment_*、meta_* 或质量等列", "no cell_id, assignment_*, meta_* or quality columns"));
        let dir = out.parent().filter(|p| !p.as_os_str().is_empty()).unwrap_or(Path::new("."));
        Some(isov_core::transcripts::TranscriptWriter::new(dir, names)?)
    } else {
        None
    };
    let mut row = 0u64;
    let mut genes = Genes::default();
    let mut dropped = 0u64;
    rows(
        path,
        &cols,
        |c| {
            row += 1;
            if !keep(c)? {
                dropped += 1;
                return Ok(());
            }
            let Cell::Text(key) = c[0] else { bail!("{}", tr("缺少基因名", "missing gene name")) };
            let g = genes.get(&mut b, key, || String::from_utf8_lossy(key).into_owned());
            let xy = [c[1].num()? * unit_um, c[2].num()? * unit_um];
            ensure!(xy.iter().all(|v| v.is_finite()), "non-finite transcript coordinate");
            let [x, y] = [0, 1].map(|k| ((xy[k] - origin[k]) / TRANSCRIPT_UNIT_UM).floor().max(0.0) as u32);
            let n = if matches!(c[3], Cell::Missing) { 1.0 } else { c[3].num()? };
            if let Some(w) = &mut writer {
                ensure!(n == 1.0, "{}", tr("逐分子检查要求每行一个分子", "transcript review requires one molecule per row"));
                let mut fields = c[5..].iter().map(|v| Ok(v.text()?.unwrap_or_default())).collect::<Result<Vec<_>>>()?;
                if id.is_none() {
                    fields[0] = row.to_string().into();
                }
                ensure!(!fields[0].is_empty(), "missing transcript ID in row {row}");
                let tile = [x, y].map(|v| v / geometry.tile_size);
                ensure!(tile.iter().all(|&v| v <= 65535), "transcript out of bounds");
                w.push(isov_core::morton::encode(tile[0], tile[1]), g, xy, &fields.iter().map(|v| v.as_ref()).collect::<Vec<_>>())?;
            }
            b.push(g, x, y, n as u32)
        },
        |f| progress.report(tr("读取表达", "Reading expression"), f),
    )?;
    report.removed("low_quality", "transcripts", dropped, None);
    if dropped > 0 {
        report.push(format!("{} {dropped}", tr("已略去 QV < 20 的低质量转录本，数量", "transcripts with QV < 20 omitted:")));
    }
    b.finish(progress)?;
    if let Some(w) = writer {
        let file = rust_hdf5::H5File::open_rw(out)?;
        w.finish(&file, progress)?;
        file.close()?;
    }
    Ok(None)
}

/// 同一细胞的顶点连续出现。返回编号是否由 fov 和 cellID 共同组成。
pub fn import_vertices(
    path: &Path,
    placement: Option<Affine>,
    pixel: Option<Affine>,
    out: &mut SegmentationWriter,
    progress: &Progress,
) -> Result<bool> {
    let h = header(path)?;
    let global = crate::cosmx::global(&h);
    let (vx, vy): (&[&str], &[&str]) = if global { (&["x_global_px"], &["y_global_px"]) } else { (VX, VY) };
    let to_um = if global {
        placement.or(pixel).context("CosMx: specify --um-per-px for global pixel coordinates")?
    } else if matches!(crate::stem(path).as_str(), "cell_boundaries" | "nucleus_boundaries")
        && find(&h, &["vertex_x"]).is_some() && find(&h, &["vertex_y"]).is_some()
    {
        // Xenium 导出的顶点已经是微米，手动设置图像像素大小不应再次缩放。
        Affine::scale_offset(1.0, [0.; 2])
    } else {
        placement.unwrap_or(Affine::scale_offset(1.0, [0.; 2]))
    };
    let fov = if global { find(&h, &["fov"]) } else { None };
    let cols = [Some(require(&h, CELL)?), Some(require(&h, vx)?), Some(require(&h, vy)?), fov];
    let mut cur = Polygon { id: String::new(), points: Vec::new() };
    rows(
        path,
        &cols,
        |c| {
            let id = c[0].text()?.context("missing cell id")?;
            let id = match fov {
                Some(_) => format!("{}_{}", c[3].text()?.context("missing fov")?.trim(), id.trim()),
                None => id.into_owned(),
            };
            if id != cur.id {
                let done = std::mem::replace(&mut cur, Polygon { id, points: Vec::new() });
                if !done.points.is_empty() {
                    out.push(done);
                }
            }
            cur.points.push(to_um.apply(c[1].num()?, c[2].num()?).map(|v| v as f32));
            Ok(())
        },
        |f| progress.report(tr("读取细胞边界", "Reading cell boundaries"), f),
    )?;
    if !cur.points.is_empty() {
        out.push(cur);
    }
    Ok(fov.is_some())
}
