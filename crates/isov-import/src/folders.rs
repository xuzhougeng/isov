//! 只从同一样本目录选择配套文件。没有表达入口时才检查下一级样本。
use std::path::{Path, PathBuf};

use crate::{Detected, Platform, cosmx, detect, exists, lower_name, mtx, xenium_pixel_size};

pub fn companions(d: &mut Detected) {
    let Some(dir) = d.path.parent() else { return };
    match d.platform {
        Platform::StereoGef => d.images.extend(exists(dir, &["ssDNA_regist.tif", "ssDNA_regist.tiff"])),
        Platform::Transcripts => {
            let name = lower_name(&d.path);
            if name.starts_with("transcripts.") {
                if !d.cells.is_empty() {
                    d.metadata = exists(dir, &["cells.parquet", "cells.csv.gz"]);
                }
                d.cells.extend(exists(dir, &["nucleus_boundaries.parquet", "nucleus_boundaries.csv.gz"]));
                if xenium_pixel_size(dir).is_some() {
                    d.images.extend(exists(
                        dir,
                        &["morphology_focus/morphology_focus_0000.ome.tif", "morphology_focus.ome.tif"],
                    ));
                }
            } else if name.starts_with("detected_transcripts.") && !d.cells.is_empty() {
                d.metadata = exists(dir, &["cell_categories.csv", "cell_metadata.csv"]);
            } else if d.cosmx_unit_um.is_some() && !d.cells.is_empty() {
                d.metadata = cosmx::metadata(&d.path);
            }
        }
        Platform::VisiumHd | Platform::SpotMatrix => {
            let spatial = if d.platform == Platform::VisiumHd {
                d.path.join("spatial")
            } else if d.path.is_file() {
                dir.join("spatial")
            } else if let Some(files) = mtx::find(&d.path).filter(|f| f.visium) {
                let Some(parent) = files.positions.parent() else { return };
                parent.to_owned()
            } else {
                return;
            };
            for name in ["tissue_hires_image.png", "tissue_lowres_image.png"] {
                let p = spatial.join(name);
                if p.is_file() && visium_scale(&p).is_some() {
                    d.images.push(p);
                    break;
                }
            }
        }
        _ => {}
    }
}

pub fn visium_scale(path: &Path) -> Option<f64> {
    let key = match path.file_name()?.to_str()? {
        "tissue_hires_image.png" => "tissue_hires_scalef",
        "tissue_lowres_image.png" => "tissue_lowres_scalef",
        _ => return None,
    };
    let bytes = std::fs::read(path.with_file_name("scalefactors_json.json")).ok()?;
    let config: serde_json::Value = serde_json::from_slice(&bytes).ok()?;
    let scale = config[key].as_f64()?;
    (scale.is_finite() && scale > 0.).then_some(scale)
}

/// 多样本目录中只提供一个平台的候选项，最多穿过一层打包目录，不递归遍历整个数据盘。
pub fn sample_choices(folder: &Path) -> Vec<PathBuf> {
    fn children(dir: &Path) -> impl Iterator<Item = PathBuf> {
        std::fs::read_dir(dir)
            .into_iter()
            .flatten()
            .flatten()
            .filter(|e| e.file_type().is_ok_and(|t| t.is_dir()) && !e.file_name().to_string_lossy().starts_with('.'))
            .map(|e| e.path())
    }
    let mut hits = Vec::new();
    let mut platform = None;
    let mut pending: Vec<_> = children(folder).map(|p| (p, true)).collect();
    while let Some((dir, descend)) = pending.pop() {
        let Ok(d) = detect(&dir) else {
            if descend {
                pending.extend(children(&dir).map(|p| (p, false)));
            }
            continue;
        };
        let assay = d.assay.unwrap_or(d.platform.id());
        if platform.is_some_and(|p| p != assay) {
            return Vec::new();
        }
        platform = Some(assay);
        // 样本内的子目录可能是它自己的矩阵，不能再当作另一份样本。
        hits.push(dir);
    }
    hits.sort();
    hits
}
