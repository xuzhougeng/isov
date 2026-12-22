//! Stereo-seq GEF：`/geneExp/bin1` 是表达，`/cellBin` 是细胞边界。

use std::path::Path;

use anyhow::{Context, Result, bail, ensure};
use rust_hdf5::{DatatypeMessage, H5Dataset, H5File, H5Type};
use isov_core::lang::tr;
use isov_core::{Affine, Builder, Polygon, Problem, Progress, SegmentationWriter};

use crate::Report;
use crate::table::{cap_exon, note_exon_excess, stereo_geometry};

/// `cellBorder` 里表示“没有更多顶点”的填充值。
const BORDER_PADDING: i16 = 32767;

fn open(path: &Path) -> Result<H5File> {
    Ok(H5File::options().best_effort_locking().open(path)?)
}

pub fn has_expression(path: &Path) -> Result<bool> {
    Ok(open(path)?.dataset("geneExp/bin1/expression").is_ok())
}

/// 复合类型中的一个成员。不同版本的 GEF 成员名和宽度不同，按文件里的声明读取。
#[derive(Clone)]
struct Field {
    at: usize,
    kind: DatatypeMessage,
}

struct Compound {
    size: usize,
    fields: Vec<(String, Field)>,
}

impl Compound {
    fn of(ds: &H5Dataset) -> Result<Self> {
        let DatatypeMessage::Compound { size, members, .. } = ds.datatype()? else { bail!("{}: not a compound", ds.name()) };
        let fields = members
            .iter()
            .map(|m| (m.name.clone(), Field { at: m.offset as usize, kind: m.datatype.clone() }))
            .collect();
        Ok(Self { size: size as usize, fields })
    }

    fn field(&self, names: &[&str]) -> Result<Field> {
        names
            .iter()
            .find_map(|n| self.fields.iter().find(|f| f.0 == *n))
            .map(|f| f.1.clone())
            .with_context(|| format!("GEF: {}", names.join(" / ")))
    }
}

impl Field {
    fn int(&self, rec: &[u8]) -> Result<i64> {
        let DatatypeMessage::FixedPoint { size, signed, .. } = self.kind else { bail!("GEF: expected an integer") };
        let size = size as usize;
        let mut b = [0u8; 8];
        b[..size].copy_from_slice(&rec[self.at..self.at + size]);
        let v = i64::from_le_bytes(b);
        let shift = 64 - 8 * size as u32;
        Ok(if signed { v << shift >> shift } else { v })
    }

    fn uint(&self, rec: &[u8]) -> Result<u32> {
        let v = self.int(rec)?;
        u32::try_from(v).with_context(|| format!("GEF: {v}"))
    }

    fn text(&self, rec: &[u8]) -> Result<String> {
        let DatatypeMessage::FixedString { size, .. } = self.kind else { bail!("GEF: expected a string") };
        let b = &rec[self.at..self.at + size as usize];
        let end = b.iter().position(|&c| c == 0).unwrap_or(b.len());
        Ok(String::from_utf8_lossy(&b[..end]).trim_end().to_owned())
    }
}

/// 任意 N 字节的元素，用来分段读取复合类型而不必为每种布局定义结构体。
#[derive(Clone, Copy)]
#[repr(transparent)]
struct Raw<const N: usize>([u8; N]);

// SAFETY: `[u8; N]` 的任意字节都是合法值，且没有填充。
unsafe impl<const N: usize> H5Type for Raw<N> {
    fn hdf5_type() -> DatatypeMessage {
        DatatypeMessage::Opaque { size: N as u32, tag: String::new() }
    }
    fn element_size() -> usize {
        N
    }
}

fn read_raw(ds: &H5Dataset, size: usize, at: u64, n: u64) -> Result<Vec<u8>> {
    macro_rules! sized {
        ($($n:literal)*) => {
            match size {
                $($n => ds.read_slice::<Raw<$n>>(&[at], &[n])?.iter().flat_map(|r| r.0).collect(),)*
                _ => bail!("GEF: {size}-byte records"),
            }
        };
    }
    Ok(sized!(5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 24 28 32))
}

pub fn import(path: &Path, out: &Path, sample: &str, progress: &Progress, report: &mut Report) -> Result<Option<Affine>> {
    let file = open(path)?;
    let genes = file.dataset("geneExp/bin1/gene")?;
    let exp = file.dataset("geneExp/bin1/expression")?;
    let geometry = stereo_geometry();
    let mut b = Builder::new(out, "stereo-seq", sample, geometry)?;
    // 与 expression 逐条对应的外显子 UMI 数。较早的 GEF 没有这个数据集。
    let exon = match file.root_group().group("geneExp/bin1")?.dataset_names()?.iter().any(|n| n == "exon") {
        true => Some(file.dataset("geneExp/bin1/exon")?),
        false => None,
    };
    if let Some(e) = &exon {
        ensure!(e.shape()? == exp.shape()?, "GEF: exon {:?} / expression {:?}", e.shape()?, exp.shape()?);
        b = b.with_exon();
    }
    let mut excess = 0u64;

    let gl = Compound::of(&genes)?;
    let (id, offset, count) =
        (gl.field(&["geneID", "gene"])?, gl.field(&["offset"])?, gl.field(&["count"])?);
    let name = gl.field(&["geneName", "gene", "geneID"])?;
    let mut ranges = Vec::new();
    for rec in genes.read_raw_bytes()?.chunks_exact(gl.size) {
        b.add_gene(&id.text(rec)?, &name.text(rec)?);
        ranges.push((offset.uint(rec)? as u64, count.uint(rec)? as u64));
    }

    let el = Compound::of(&exp)?;
    let (x, y, c) = (el.field(&["x"])?, el.field(&["y"])?, el.field(&["count"])?);
    let total = exp.shape()?[0];
    const STEP: u64 = 1 << 20;
    // 基因按 offset 依次排列。按固定窗口读取，多个基因共用同一窗口，压缩块不会反复解压。
    let mut window = (u64::MAX, Vec::new(), Vec::new());
    for (g, (start, n)) in ranges.into_iter().enumerate() {
        ensure!(start + n <= total, "GEF: gene {g} out of range");
        let mut at = start;
        while at < start + n {
            let first = at / STEP * STEP;
            if window.0 != first {
                let n = STEP.min(total - first);
                let exons = exon.as_ref().map(|e| e.read_numeric_slice_as::<u32>(&[first], &[n])).transpose()?;
                window = (first, read_raw(&exp, el.size, first, n)?, exons.unwrap_or_default());
            }
            let end = (start + n).min(first + STEP);
            for i in (at - first) as usize..(end - first) as usize {
                let rec = &window.1[i * el.size..][..el.size];
                let (x, y, n) = (x.uint(rec)?, y.uint(rec)?, c.uint(rec)?);
                match window.2.get(i) {
                    Some(&e) => b.push_exon(g as u32, x, y, n, cap_exon(e, n, &mut excess))?,
                    None => b.push(g as u32, x, y, n)?,
                }
            }
            at = end;
        }
        if g.is_multiple_of(64) {
            progress.report(tr("读取表达", "Reading expression"), at as f32 / total as f32)?;
        }
    }
    note_exon_excess(excess, report);
    b.finish(progress)?;
    Ok(Some(Affine::scale_offset(geometry.unit_um, geometry.origin_um)))
}

/// `cellbin.gef`：`cell` 给出中心，`cellBorder` 是相对中心的最多 32 个顶点。
pub fn import_cells(path: &Path, out: &mut SegmentationWriter, progress: &Progress) -> Result<()> {
    let file = open(path)?;
    let (Ok(cells), Ok(border)) = (file.dataset("cellBin/cell"), file.dataset("cellBin/cellBorder")) else {
        bail!(Problem::new(
            "no_cell_boundaries",
            tr("这个 GEF 里没有细胞边界", "this GEF holds no cell boundaries"),
            tr("请选择 .cellbin.gef", "use the .cellbin.gef file"),
        ));
    };
    let layout = Compound::of(&cells)?;
    let (id, x, y) = (layout.field(&["id"])?, layout.field(&["x"])?, layout.field(&["y"])?);
    let shape = border.shape()?;
    ensure!(shape.len() == 3 && shape[2] == 2, "cellBorder {shape:?}");
    let raw = cells.read_raw_bytes()?;
    ensure!(raw.len() / layout.size == shape[0] as usize, "cell / cellBorder");
    let unit = stereo_geometry().unit_um;
    let per = shape[1] as usize;
    const STEP: u64 = 20_000;
    let mut at = 0;
    while at < shape[0] {
        let n = STEP.min(shape[0] - at);
        let pts = border.read_numeric_slice_as::<i16>(&[at, 0, 0], &[n, shape[1], 2])?;
        for (i, poly) in pts.chunks_exact(per * 2).enumerate() {
            let rec = &raw[(at as usize + i) * layout.size..][..layout.size];
            let center = [x.int(rec)? as f64, y.int(rec)? as f64];
            out.push(Polygon {
                id: id.int(rec)?.to_string(),
                points: poly
                    .as_chunks::<2>().0.iter()
                    .take_while(|p| p[0] != BORDER_PADDING && p[1] != BORDER_PADDING)
                    // 顶点是 DNB 编号，加半格落到 DNB 中心。
                    .map(|p| [0, 1].map(|k| ((center[k] + p[k] as f64 + 0.5) * unit) as f32))
                    .collect(),
            });
        }
        at += n;
        progress.report(tr("读取细胞边界", "Reading cell boundaries"), at as f32 / shape[0] as f32)?;
    }
    Ok(())
}
