//! `matrix.mtx` + `barcodes` + `features` + 坐标表。百创 S1000/S3000 的 BSTMatrix 输出属于这一类。
//!
//! 坐标的单位因软件而异，因此用相邻捕获点的中心距来换算成微米。

use std::collections::HashMap;
use std::hash::{BuildHasher, RandomState};
use std::io::BufRead;
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, bail, ensure};
use rayon::prelude::*;
use isov_core::lang::tr;
use isov_core::{Affine, Builder, Capture, Geometry, Problem, Progress, SpotShape};

use crate::table::open_text;
use crate::{Report, exists};

const QUANTUM_UM: f64 = 0.1;

pub struct Files {
    matrix: PathBuf,
    barcodes: PathBuf,
    features: PathBuf,
    pub positions: PathBuf,
    pub visium: bool,
}

pub fn find(dir: &Path) -> Option<Files> {
    files(dir).or_else(|| {
        // Space Ranger 把坐标和矩阵放在同级目录。不要在任意父目录搜索，以免串样。
        ["filtered_feature_bc_matrix", "raw_feature_bc_matrix", "level_matrix/level_1"]
            .iter()
            .find_map(|name| files(&dir.join(name)))
    })
}

fn files(dir: &Path) -> Option<Files> {
    let matrix = exists(dir, &["matrix.mtx.gz", "matrix.mtx"])?;
    let sibling = matches!(dir.file_name().and_then(|s| s.to_str()), Some("filtered_feature_bc_matrix" | "raw_feature_bc_matrix"));
    let positions = exists(dir, &[
        "barcodes_pos.tsv.gz", "barcodes_pos.tsv", "cell_locations.tsv.gz", "cell_locations.tsv",
        "tissue_positions.csv", "tissue_positions_list.csv", "spatial/tissue_positions.csv", "spatial/tissue_positions_list.csv",
    ]).or_else(|| {
        if !sibling { return None; }
        exists(dir.parent()?, &["spatial/tissue_positions.csv", "spatial/tissue_positions_list.csv"])
    })?;
    Some(Files {
        matrix,
        barcodes: exists(dir, &["barcodes.tsv.gz", "barcodes.tsv", "barcode.tsv.gz"])?,
        features: exists(dir, &["features.tsv.gz", "features.tsv", "feature.tsv.gz", "genes.tsv.gz", "genes.tsv"])?,
        visium: sibling && positions.file_name()?.to_string_lossy().starts_with("tissue_positions"),
        positions,
    })
}

fn lines(path: &Path) -> Result<impl Iterator<Item = std::io::Result<String>>> {
    Ok(open_text(path)?.reader.lines())
}

/// 解析一行坐标：第一列是 barcode，最后两列是坐标。
/// 六列的 Visium 布局第二列是 in_tissue，最后两列是 (行, 列)，需要交换。
/// 三列的布局只说明这里有捕获点，没有说是否在组织内。
fn parse_position(line: &str) -> Option<(&str, [f64; 2], Capture)> {
    let cols: Vec<&str> = line.split(['\t', ',', ' ']).map(|c| c.trim_matches('"')).filter(|c| !c.is_empty()).collect();
    let n = cols.len();
    if n < 3 {
        return None;
    }
    let (a, b) = (cols[n - 2].parse().ok()?, cols[n - 1].parse().ok()?);
    let state = match cols[1] {
        "0" if n >= 6 => Capture::OutsideTissue,
        "1" if n >= 6 => Capture::InTissue,
        _ => Capture::TissueUnknown,
    };
    Some((cols[0], if n >= 6 { [b, a] } else { [a, b] }, state))
}

/// 抽样估计最近邻距离的中位数，即坐标单位下的捕获点间距。
fn pitch(points: &[[f64; 2]]) -> Option<f64> {
    let valid: Vec<[f64; 2]> = points.iter().copied().filter(|p| p[0].is_finite()).collect();
    let step = (valid.len() / 200).max(1);
    let mut near: Vec<f64> = valid
        .par_iter()
        .step_by(step)
        .filter_map(|a| {
            let d = valid
                .iter()
                .map(|b| (a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2))
                .filter(|&d| d > 0.0)
                .fold(f64::MAX, f64::min);
            (d < f64::MAX).then(|| d.sqrt())
        })
        .collect();
    if near.is_empty() {
        return None;
    }
    let mid = near.len() / 2;
    Some(*near.select_nth_unstable_by(mid, f64::total_cmp).1)
}

pub struct Layout {
    pub geometry: Geometry,
    pub grid: Vec<[u32; 2]>,
    pub states: Vec<Capture>,
    pub um: f64,
    pub n: u32,
}

impl Layout {
    pub fn add_spots(&self, b: &mut Builder) -> Result<()> {
        for (&[x, y], &state) in self.grid.iter().zip(&self.states) {
            if x != u32::MAX {
                b.push_capture(x, y, state)?;
            }
        }
        Ok(())
    }
}

pub fn layout(
    positions: &Path,
    barcodes: impl Iterator<Item = std::io::Result<String>>,
    visium: bool,
    pitch_um: f64,
    report: &mut Report,
) -> Result<Layout> {
    // barcode 可能有上千万个，只保存哈希。
    let hasher = RandomState::new();
    let mut order = HashMap::new();
    let mut n = 0u32;
    for line in barcodes {
        let line = line?;
        order.insert(hasher.hash_one(line.split('\t').next().unwrap_or_default().trim()), n);
        n += 1;
    }
    ensure!(order.len() == n as usize, "{}", tr("barcode 有重复", "duplicate barcodes"));
    // 前 n 个与矩阵的列对应，后面是坐标表里有、矩阵里没有的捕获点。
    let mut points = vec![[f64::NAN; 2]; n as usize];
    let mut states = vec![Capture::TissueUnknown; n as usize];
    let mut matched = 0usize;
    for (i, line) in lines(positions)?.enumerate() {
        let line = line?;
        match parse_position(&line) {
            Some((code, p, state)) => {
                if let Some(&k) = order.get(&hasher.hash_one(code)) {
                    (points[k as usize], states[k as usize]) = (p, state);
                    matched += 1;
                } else {
                    points.push(p);
                    states.push(state);
                }
            }
            // 允许一行表头。
            None if i == 0 || line.trim().is_empty() => {}
            None => bail!("{} {}: {line:?}", positions.display(), i + 1),
        }
    }
    drop(order);
    if matched == 0 {
        bail!(Problem::new(
            "barcodes_do_not_match",
            tr("坐标表里的 barcode 与矩阵对不上", "no barcode in the positions file matches the matrix"),
            tr("确认两个文件来自同一层级的输出", "make sure both files come from the same output level"),
        ));
    }
    if matched < n as usize {
        report.removed("no_position", "barcodes", n as u64 - matched as u64, None);
        report.push(format!("{} {}", tr("没有坐标的 barcode 已略去，数量", "barcodes without a position omitted:"), n as usize - matched));
    }

    let spacing = pitch(&points).context(tr("捕获点太少，无法确定间距", "too few spots to determine the spacing"))?;
    let um = pitch_um / spacing;
    report.push(format!(
        "{}: {pitch_um} µm = {spacing:.4} {} (1 {} = {um:.4} µm)",
        tr("捕获点间距", "spot spacing"),
        tr("坐标单位", "coordinate units"),
        tr("单位", "unit"),
    ));
    let finite = || points.iter().filter(|p| p[0].is_finite());
    let lo = [0, 1].map(|k| finite().map(|p| p[k]).fold(f64::MAX, f64::min));
    // 非负整数坐标原样保留，否则量化。
    let integral = lo.iter().all(|&v| v >= 0.0) && finite().all(|p| p[0].fract() == 0.0 && p[1].fract() == 0.0);
    let (unit, origin, tile_size) = if integral {
        // 坐标是捕获点中心，而格点坐标指左上角，所以原点移半格。
        (um, [-0.5 * um; 2], 256)
    } else {
        (QUANTUM_UM, lo.map(|v| if v < 0.0 { (v * um).floor() } else { 0.0 }), 1024)
    };
    let spot_um = if visium {
        pitch_um * 0.55
    } else if pitch_um == crate::BMK_S3000_PITCH_UM {
        2.5
    } else {
        pitch_um * 0.75
    };
    let geometry = Geometry { unit_um: unit, origin_um: origin, tile_size, spot_shape: SpotShape::Circle, spot_um };
    let grid: Vec<[u32; 2]> = points
        .par_iter()
        .map(|p| {
            if p[0].is_finite() {
                [0, 1].map(|k| if integral { p[k] as u32 } else { ((p[k] * um - origin[k]) / unit).floor() as u32 })
            } else {
                [u32::MAX; 2]
            }
        })
        .collect();
    Ok(Layout { geometry, grid, states, um, n })
}

pub fn import(
    dir: &Path,
    out: &Path,
    sample: &str,
    pitch_um: f64,
    progress: &Progress,
    report: &mut Report,
) -> Result<Option<Affine>> {
    let files = find(dir).context("matrix files")?;
    for p in [&files.matrix, &files.features, &files.barcodes, &files.positions] {
        report.input("expression", p, None);
    }
    progress.report(tr("读取捕获点坐标", "Reading spot positions"), 0.0)?;
    let layout = layout(&files.positions, lines(&files.barcodes)?, files.visium, pitch_um, report)?;
    let mut b = Builder::new(out, "spot-matrix", sample, layout.geometry)?;
    layout.add_spots(&mut b)?;
    let Layout { grid, n, um, .. } = layout;
    let mut n_genes = 0u32;
    for line in lines(&files.features)? {
        let line = line?;
        let mut c = line.split('\t');
        let id = c.next().unwrap_or_default();
        b.add_gene(id, c.next().unwrap_or(id));
        n_genes += 1;
    }

    let mut text = open_text(&files.matrix)?;
    let mut line = String::new();
    let mut size: Option<[u64; 3]> = None;
    let (mut read, mut unplaced) = (0u64, 0u64);
    while { line.clear(); text.reader.read_line(&mut line)? > 0 } {
        if line.starts_with('%') || line.trim().is_empty() {
            continue;
        }
        let mut c = line.split_ascii_whitespace();
        let mut next = || c.next().with_context(|| format!("matrix.mtx: {line:?}"));
        let (a, s, v) = (next()?, next()?, next()?);
        let Some(size) = size else {
            let dims = [a.parse()?, s.parse()?, v.parse()?];
            ensure!(
                dims[0] == n_genes as u64 && dims[1] == n as u64,
                "{}: {} × {} ≠ {n_genes} × {n}",
                tr("矩阵大小与 features / barcodes 不一致", "matrix size disagrees with features / barcodes"),
                dims[0],
                dims[1]
            );
            size = Some(dims);
            continue;
        };
        let (gene, spot): (u32, usize) = (a.parse()?, s.parse()?);
        ensure!(gene >= 1 && gene as u64 <= size[0] && spot >= 1 && spot as u64 <= size[1], "matrix.mtx: {line:?}");
        let count = match v.parse::<u32>() {
            Ok(v) => v,
            Err(_) => {
                let f: f64 = v.parse().with_context(|| format!("matrix.mtx: {line:?}"))?;
                ensure!(
                    f.fract() == 0.0 && f >= 0.0,
                    "{}: {v}",
                    tr("矩阵里不是原始计数", "the matrix does not hold raw counts")
                );
                f as u32
            }
        };
        let [x, y] = grid[spot - 1];
        if x != u32::MAX {
            b.push(gene - 1, x, y, count)?;
        } else {
            unplaced += count as u64;
        }
        read += 1;
        if read.is_multiple_of(1 << 20) {
            progress.report(tr("读取表达", "Reading expression"), text.fraction())?;
        }
    }
    report.removed("no_position", "umi", unplaced, None);
    let expected = size.map_or(0, |s| s[2]);
    ensure!(read == expected, "{} {read} / {expected}", tr("矩阵不完整，只读到", "the matrix is truncated:"));
    b.finish(progress)?;
    // 坐标与配套图像使用同一像素坐标系。
    Ok(Some(Affine::scale_offset(um, [0.0; 2])))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn positions() {
        assert_eq!(parse_position("AAC\t12\t30.5"), Some(("AAC", [12.0, 30.5], Capture::TissueUnknown)));
        assert_eq!(parse_position("AAC,1,3,4,200,100"), Some(("AAC", [100.0, 200.0], Capture::InTissue)));
        assert_eq!(parse_position("AAC,0,3,4,200,100"), Some(("AAC", [100.0, 200.0], Capture::OutsideTissue)));
        assert_eq!(parse_position("barcode\tx\ty"), None);
    }

    #[test]
    fn hexagonal_pitch() {
        let pts: Vec<[f64; 2]> = (0..40)
            .flat_map(|r| (0..40).map(move |c| [c as f64 * 14.0 + (r % 2) as f64 * 7.0, r as f64 * 14.0 * 0.75f64.sqrt()]))
            .collect();
        assert!((pitch(&pts).unwrap() - 14.0).abs() < 1e-9);
    }
}
