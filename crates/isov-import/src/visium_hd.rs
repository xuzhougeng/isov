//! Visium HD：2 µm 方格矩阵，行列号编码在 barcode 里，如 `s_002um_00123_00456-1`。

use std::path::{Path, PathBuf};

use anyhow::{Context, Result, ensure};
use rust_hdf5::H5File;
use isov_core::lang::tr;
use isov_core::{Affine, Builder, Capture, Geometry, Progress, SpotShape};

use crate::{Report, exists, table};

const BIN_UM: f64 = 2.0;
const MATRICES: [&str; 2] = ["filtered_feature_bc_matrix.h5", "raw_feature_bc_matrix.h5"];

/// 找到 2 µm 方格所在目录。接受 outs、binned_outputs 或 square_002um 本身。
pub fn find(dir: &Path) -> Option<PathBuf> {
    ["", "square_002um", "binned_outputs/square_002um", "outs/binned_outputs/square_002um"]
        .iter()
        .map(|s| if s.is_empty() { dir.to_owned() } else { dir.join(s) })
        .find(|d| d.canonicalize().is_ok_and(|c| c.ends_with("square_002um")) && exists(d, &MATRICES).is_some())
}

pub fn positions(dir: &Path) -> Option<PathBuf> {
    exists(dir, &["spatial/tissue_positions.parquet", "tissue_positions.parquet"])
}

fn parse_barcode(b: &str) -> Option<(u32, u32)> {
    let mut parts = b.split('-').next()?.rsplit('_');
    let col = parts.next()?.parse().ok()?;
    let row = parts.next()?.parse().ok()?;
    (parts.next()? == "002um").then_some((row, col))
}

pub fn import(dir: &Path, out: &Path, sample: &str, progress: &Progress, report: &mut Report) -> Result<Option<Affine>> {
    let geometry = Geometry {
        unit_um: BIN_UM,
        origin_um: [0.0; 2],
        tile_size: 64,
        spot_shape: SpotShape::Square,
        spot_um: BIN_UM,
    };
    let matrix = exists(dir, &MATRICES).context("matrix")?;
    // 过滤后的矩阵只含组织内的方格，和原始矩阵不能混为一谈，所以要记下用的是哪个。
    report.input("expression", &matrix, None);
    let file = H5File::options().best_effort_locking().open(matrix)?;
    let mut b = Builder::new(out, "visium-hd", sample, geometry)?;
    let ids = file.dataset("matrix/features/id")?.read_strings()?;
    let names = file.dataset("matrix/features/name")?.read_strings()?;
    for (id, name) in ids.iter().zip(&names) {
        b.add_gene(id, name);
    }
    let barcodes = file.dataset("matrix/barcodes")?;
    let indptr = file.dataset("matrix/indptr")?;
    let indices = file.dataset("matrix/indices")?;
    let data = file.dataset("matrix/data")?;
    let n = barcodes.shape()?[0];
    ensure!(indptr.shape()?[0] == n + 1, "matrix/indptr");

    let step = 50_000;
    let mut at = 0;
    while at < n {
        let m = step.min(n - at);
        let codes = barcodes.read_strings_slice(&[at], &[m])?;
        let ptr = indptr.read_numeric_slice_as::<u64>(&[at], &[m + 1])?;
        let (p0, p1) = (ptr[0], ptr[m as usize]);
        if p1 > p0 {
            let genes = indices.read_numeric_slice_as::<u32>(&[p0], &[p1 - p0])?;
            let counts = data.read_numeric_slice_as::<u32>(&[p0], &[p1 - p0])?;
            for (code, r) in codes.iter().zip(ptr.windows(2)) {
                let (row, col) = parse_barcode(code)
                    .with_context(|| format!("{}: {code}", tr("不是 2 µm 方格的 barcode", "not a 2 µm barcode")))?;
                for i in (r[0] - p0) as usize..(r[1] - p0) as usize {
                    b.push(genes[i], col, row, counts[i])?;
                }
            }
        }
        at += m;
        progress.report(tr("读取表达", "Reading expression"), at as f32 / n as f32)?;
    }
    let positions = positions(dir);
    if let Some(p) = &positions {
        report.input("expression", p, None);
    }
    let transform = positions.map(|p| read_positions(&p, &mut b, progress)).transpose()?;
    b.finish(progress)?;
    Ok(transform)
}

/// 坐标表列出了芯片上的全部方格。登记为捕获点，
/// 并用行列号与图像像素坐标做最小二乘，得到像素到微米的仿射变换。
fn read_positions(path: &Path, b: &mut Builder, progress: &Progress) -> Result<Affine> {
    let h = table::header(path)?;
    let mut cols: Vec<Option<usize>> = ["array_row", "array_col", "pxl_row_in_fullres", "pxl_col_in_fullres"]
        .iter()
        .map(|c| Ok(Some(h.iter().position(|n| n == c).with_context(|| format!("{c} ({})", path.display()))?)))
        .collect::<Result<_>>()?;
    let has_tissue = h.iter().position(|n| n == "in_tissue");
    cols.extend(has_tissue.map(Some));
    // 先求 (col, row) -> 像素，这个方向的自变量没有误差，再求逆。
    let mut ata = [[0.0f64; 3]; 3];
    let mut atb = [[0.0f64; 2]; 3];
    table::rows(
        path,
        &cols,
        |c| {
            let (row, col, py, px) = (c[0].num()?, c[1].num()?, c[2].num()?, c[3].num()?);
            let state = match has_tissue {
                Some(_) if c[4].num()? != 0.0 => Capture::InTissue,
                Some(_) => Capture::OutsideTissue,
                None => Capture::TissueUnknown,
            };
            b.push_capture(col as u32, row as u32, state)?;
            let a = [(col + 0.5) * BIN_UM, (row + 0.5) * BIN_UM, 1.0];
            for i in 0..3 {
                for j in 0..3 {
                    ata[i][j] += a[i] * a[j];
                }
                atb[i][0] += a[i] * px;
                atb[i][1] += a[i] * py;
            }
            Ok(())
        },
        |f| progress.report(tr("计算图像配准", "Fitting image registration"), f),
    )?;
    let s = solve(ata, atb).context(tr("方格坐标无法确定配准", "positions do not determine a registration"))?;
    Affine([s[0][0], s[1][0], s[2][0], s[0][1], s[1][1], s[2][1]])
        .inverse()
        .context(tr("方格坐标无法确定配准", "positions do not determine a registration"))
}

fn solve(mut a: [[f64; 3]; 3], mut b: [[f64; 2]; 3]) -> Option<[[f64; 2]; 3]> {
    for i in 0..3 {
        let p = (i..3).max_by(|&x, &y| a[x][i].abs().total_cmp(&a[y][i].abs()))?;
        a.swap(i, p);
        b.swap(i, p);
        if a[i][i].abs() < 1e-9 {
            return None;
        }
        for r in 0..3 {
            if r != i {
                let k = a[r][i] / a[i][i];
                for c in 0..3 {
                    a[r][c] -= k * a[i][c];
                }
                for c in 0..2 {
                    b[r][c] -= k * b[i][c];
                }
            }
        }
    }
    for i in 0..3 {
        for c in 0..2 {
            b[i][c] /= a[i][i];
        }
    }
    Some(b)
}

#[cfg(test)]
mod tests {
    #[test]
    fn barcodes() {
        assert_eq!(super::parse_barcode("s_002um_00123_00456-1"), Some((123, 456)));
        assert_eq!(super::parse_barcode("s_008um_00123_00456-1"), None);
        assert_eq!(super::parse_barcode("AAACCTG-1"), None);
    }
}
