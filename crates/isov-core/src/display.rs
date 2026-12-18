//! 图形界面和命令行渲染共用的显示规则，保证两边看到的是同一张图。

use crate::{Geometry, read::GeneIndex};

/// 基因图层的默认颜色，在深色和浅色（H&E）背景上都能分辨。
pub const PALETTE: [[u8; 3]; 8] = [
    [0x4A, 0xDE, 0x80],
    [0xF4, 0x72, 0xB6],
    [0xFB, 0xBF, 0x24],
    [0x38, 0xBD, 0xF8],
    [0xF8, 0x71, 0x71],
    [0xC0, 0x84, 0xFC],
    [0xFB, 0x92, 0x3C],
    [0xE5, 0xE7, 0xEB],
];

pub const BACKGROUND: [u8; 3] = [0x05, 0x0A, 0x12];

/// 一格至少占这么多像素才值得单独画出来。
const MIN_BIN_PX: f64 = 1.5;

/// 当前缩放下应读取的表达层级，0 是原始分辨率。
pub fn expression_level(geometry: &Geometry, px_per_um: f64, top_level: u32) -> u32 {
    let px = geometry.unit_um * px_per_um;
    ((MIN_BIN_PX / px).log2().ceil().max(0.0) as u32).min(top_level)
}

/// 栅格图层应读取的层级：选不低于屏幕分辨率的最粗一层。
pub fn raster_level(px_per_texel: f64, n_levels: u32) -> u32 {
    ((1.0 / px_per_texel).log2().floor().max(0.0) as u32).min(n_levels - 1)
}

/// 一格里有多少 UMI 时颜色达到最亮。由索引直接算出，缩放时亮度保持连贯。
pub fn full_scale(index: &GeneIndex, level: u32) -> f32 {
    (3.0 * index.dense_umi_per_unit * 4f64.powi(level as i32)).max(3.0) as f32
}

/// UMI 数到不透明度。低表达也要看得见，所以有下限。
pub fn intensity(count: u32, full: f32) -> f32 {
    0.45 + 0.55 * (count as f32 / full).min(1.0).sqrt()
}

/// 画出来的大小（微米）：不小于观测单元的真实尺寸；聚合后的格子更大时用格子尺寸。
pub fn mark_um(geometry: &Geometry, level: u32) -> f64 {
    let bin = if level == 0 { 0.0 } else { geometry.unit_um * (1u64 << level) as f64 };
    geometry.spot_um.max(bin)
}

/// 标记的最小半径。再小就看不清颜色了。
pub const MIN_MARK_PX: f64 = 2.0;

/// 细胞小于这个尺寸时轮廓会糊成一片，不画。
pub const MIN_CELL_PX: f64 = 8.0;

/// 比例尺长度：不超过 `max` 的 1、2、5 × 10ⁿ。
pub fn nice_length(max: f64) -> f64 {
    let base = 10f64.powf(max.log10().floor());
    [5.0, 2.0, 1.0].iter().map(|k| k * base).find(|v| *v <= max).unwrap_or(base)
}

/// 总表达图最细用到哪一层。像素再小就会落在捕获点之间的空隙里，只剩零星的点。
pub fn density_floor(geometry: &Geometry, texel_um: f64, n_levels: u32) -> u32 {
    let least = (1.5 * geometry.spot_um).max(1.0);
    ((least / texel_um).log2().ceil().max(0.0) as u32).min(n_levels - 1)
}
