//! 图形界面和命令行渲染共用的显示规则，保证两边看到的是同一张图。

use crate::{Geometry, read::GeneSet};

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

/// 调色板上另外给出的颜色：常用的纯色，以及黑白。
pub const PURE: [[u8; 3]; 8] = [
    [0xFF, 0x00, 0x00],
    [0x00, 0xFF, 0x00],
    [0x00, 0x00, 0xFF],
    [0xFF, 0xFF, 0x00],
    [0xFF, 0x00, 0xFF],
    [0x00, 0xFF, 0xFF],
    [0xFF, 0xFF, 0xFF],
    [0x00, 0x00, 0x00],
];

/// 颜色代码 `#RRGGBB` 或 `#RGB`，`#` 可以省略。
pub fn parse_color(text: &str) -> Option<[u8; 3]> {
    let text = text.trim();
    let code = text.strip_prefix('#').unwrap_or(text);
    if !code.bytes().all(|b| b.is_ascii_hexdigit()) {
        return None;
    }
    let v = u32::from_str_radix(code, 16).ok()?;
    match code.len() {
        6 => Some([v >> 16, v >> 8, v].map(|c| c as u8)),
        3 => Some([v >> 8, v >> 4, v].map(|c| (c & 0xF) as u8 * 0x11)),
        _ => None,
    }
}

pub fn color_code([r, g, b]: [u8; 3]) -> String {
    format!("#{r:02X}{g:02X}{b:02X}")
}

/// 没有指定颜色时细胞边界的颜色。`bright` 表示背景是浅色的彩色染色（H&E）。
pub fn cell_color(bright: bool) -> [u8; 3] {
    if bright { [0x14, 0x14, 0x1F] } else { [0xFF; 3] }
}

/// 染色图的默认不透明度。
pub const IMAGE_OPACITY: f32 = 0.8;

/// 背景是不是浅色的彩色染色（H&E）。画得很淡时仍算深色背景。
pub fn bright(channels: u32, opacity: f32) -> bool {
    channels == 3 && opacity > 0.4
}

/// 叠加的第二套轮廓没有指定颜色时用的颜色。
pub const OVERLAY: [u8; 3] = PALETTE[2];

/// 细胞轮廓和填充的默认不透明度。填充要透出下面的染色。
pub const CONTOUR_OPACITY: f32 = 0.85;
pub const MASK_OPACITY: f32 = 0.5;

/// 细胞边界的显示方式，返回是否画轮廓、是否填充。
pub fn cell_style(text: &str) -> Option<[bool; 2]> {
    Some(match text {
        "contour" => [true, false],
        "mask" => [false, true],
        "both" => [true, true],
        _ => return None,
    })
}

/// 细胞分类的颜色。比基因的颜色沉一些，基因的点画在上面仍然看得清。
const CATEGORIES: [[u8; 3]; 20] = [
    [0x1F, 0x77, 0xB4],
    [0xFF, 0x7F, 0x0E],
    [0x27, 0x9E, 0x68],
    [0xD6, 0x27, 0x28],
    [0xAA, 0x40, 0xFC],
    [0x8C, 0x56, 0x4B],
    [0xE3, 0x77, 0xC2],
    [0xB5, 0xBD, 0x61],
    [0x17, 0xBE, 0xCF],
    [0xAE, 0xC7, 0xE8],
    [0xFF, 0xBB, 0x78],
    [0x98, 0xDF, 0x8A],
    [0xFF, 0x98, 0x96],
    [0xC5, 0xB0, 0xD5],
    [0xC4, 0x9C, 0x94],
    [0xF7, 0xB6, 0xD2],
    [0xDB, 0xDB, 0x8D],
    [0x9E, 0xDA, 0xE5],
    [0xAD, 0x49, 0x4A],
    [0x8C, 0x6D, 0x31],
];

/// 第 `i` 类的颜色。超出色表后按黄金角取色相，相邻的类不会撞色。
pub fn category_color(i: usize) -> [u8; 3] {
    if let Some(c) = CATEGORIES.get(i) {
        return *c;
    }
    let h = (i as f64 * 0.618_033_988_75).fract() * 6.0;
    let v = [0.95, 0.75][i / 2 % 2];
    let c = v * [0.75, 0.45][i % 2];
    // 色相环上离该通道最亮处的距离。
    [0.0, 2.0, 4.0].map(|at: f64| {
        let d = (h - at + 9.0).rem_euclid(6.0) - 3.0;
        ((v - c + c * (2.0 - d.abs()).clamp(0.0, 1.0)) * 255.0) as u8
    })
}

/// 连续数值的颜色（viridis），`t` 从 0 到 1。
pub fn sequential_color(t: f32) -> [u8; 3] {
    const STOPS: [[u8; 3]; 9] = [
        [0x44, 0x01, 0x54],
        [0x47, 0x2D, 0x7B],
        [0x3B, 0x52, 0x8B],
        [0x2C, 0x72, 0x8E],
        [0x21, 0x91, 0x8C],
        [0x28, 0xAE, 0x80],
        [0x5E, 0xC9, 0x62],
        [0xAD, 0xDC, 0x30],
        [0xFD, 0xE7, 0x25],
    ];
    let at = t.clamp(0.0, 1.0) * (STOPS.len() - 1) as f32;
    let i = (at as usize).min(STOPS.len() - 2);
    [0, 1, 2].map(|k| (STOPS[i][k] as f32 + (STOPS[i + 1][k] as f32 - STOPS[i][k] as f32) * (at - i as f32)).round() as u8)
}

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
pub fn full_scale(set: &GeneSet, level: u32) -> f32 {
    (3.0 * set.dense_umi_per_unit() * 4f64.powi(level as i32)).max(3.0) as f32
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

/// 看全片时每个着色的细胞至少画这么大（半径）。
pub const MIN_CELL_DOT_PX: f64 = 0.8;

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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn color_codes() {
        assert_eq!(parse_color(" #1f77B4 "), Some([0x1F, 0x77, 0xB4]));
        assert_eq!((parse_color("F0a"), parse_color("000000")), (Some([0xFF, 0x00, 0xAA]), Some([0; 3])));
        assert!(["", "#", "#12", "#12345", "#1234567", "red", "+12345", "红"].iter().all(|t| parse_color(t).is_none()));
        assert!(PALETTE.iter().chain(&PURE).all(|c| parse_color(&color_code(*c)) == Some(*c)));
    }
}
