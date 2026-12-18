//! 把一块区域画成 PNG。显示规则与图形界面相同（见 `isov_core::display`）。

use std::path::PathBuf;

use anyhow::{Context, Result, bail};
use clap::Args;
use rayon::prelude::*;
use isov_core::markers::{split_genes, split_set};
use isov_core::{GeneSet, Problem, IsovFile, SpotShape, display};
use serde_json::{Value, json};

use crate::{Found, cells_in, center, check_box, extent, find_gene, find_layer, nodes, numbers, round};

const IMAGE_TILE: u32 = 512;

#[derive(Args)]
pub struct RenderArgs {
    file: PathBuf,
    /// Comma-separated gene names; each gets its own color, reported in the result
    #[arg(long, value_delimiter = ',')]
    genes: Vec<String>,
    /// Genes drawn together in one color, as NAME:GENE,GENE,...; repeatable
    #[arg(long, value_name = "NAME:GENES", value_parser = marker_set)]
    markers: Vec<(String, Vec<String>)>,
    /// Color codes such as '#FF0000', for --genes and then --markers in order; the rest use the palette
    #[arg(long, value_name = "COLOR,...", value_delimiter = ',', value_parser = color)]
    colors: Vec<[u8; 3]>,
    /// X0,Y0,X1,Y1 in micrometers; defaults to the whole slide
    #[arg(long, value_parser = numbers::<4>, conflicts_with_all = ["center", "size"], allow_hyphen_values = true)]
    bbox: Option<[f64; 4]>,
    /// X,Y in micrometers; use with --size
    #[arg(long, value_parser = numbers::<2>, requires = "size", allow_hyphen_values = true)]
    center: Option<[f64; 2]>,
    /// Side of the square region around --center, in micrometers
    #[arg(long, requires = "center")]
    size: Option<f64>,
    /// Longer side of the PNG in pixels
    #[arg(long, default_value_t = 1200, value_parser = clap::value_parser!(u32).range(64..=8192))]
    px: u32,
    /// Stain layer; defaults to the first one, `none` hides it
    #[arg(long)]
    image: Option<String>,
    #[arg(long, default_value_t = 0.8)]
    image_opacity: f32,
    /// Boundary layer; defaults to the first one, `none` hides it
    #[arg(long)]
    cells: Option<String>,
    /// Draw the cells as `contour`, `mask` (filled), or `both`
    #[arg(long, default_value = "contour", value_parser = style)]
    cells_style: Style,
    /// Color code of the cells; defaults to white, or black on a color stain
    #[arg(long, value_name = "COLOR", value_parser = color)]
    cells_color: Option<[u8; 3]>,
    #[arg(long, default_value_t = display::CONTOUR_OPACITY)]
    contour_opacity: f32,
    #[arg(long, default_value_t = display::MASK_OPACITY)]
    mask_opacity: f32,
    #[arg(short, long)]
    output: PathBuf,
}

fn marker_set(s: &str) -> Result<(String, Vec<String>), String> {
    let (name, genes) = split_set(s).ok_or("expected NAME:GENE,GENE,...")?;
    let genes: Vec<String> = split_genes(genes).map(str::to_owned).collect();
    if genes.is_empty() { Err(format!("marker set {name:?} has no genes")) } else { Ok((name.to_owned(), genes)) }
}

fn color(s: &str) -> Result<[u8; 3], String> {
    display::parse_color(s).ok_or("expected a color code such as #FF0000".into())
}

#[derive(Clone, Copy)]
struct Style {
    contour: bool,
    mask: bool,
}

fn style(s: &str) -> Result<Style, String> {
    display::cell_style(s).map(|[contour, mask]| Style { contour, mask }).ok_or("expected contour, mask or both".into())
}

struct Canvas {
    w: usize,
    h: usize,
    px: Vec<[f32; 3]>,
}

impl Canvas {
    fn blend(&mut self, x: i64, y: i64, c: [f32; 3], a: f32) {
        if a > 0.0 && (0..self.w as i64).contains(&x) && (0..self.h as i64).contains(&y) {
            let p = &mut self.px[y as usize * self.w + x as usize];
            for k in 0..3 {
                p[k] += (c[k] - p[k]) * a;
            }
        }
    }

    fn mark(&mut self, at: [f64; 2], radius: f64, round: bool, c: [f32; 3], a: f32) {
        let r = radius + 1.0;
        for y in (at[1] - r).floor() as i64..=(at[1] + r).ceil() as i64 {
            for x in (at[0] - r).floor() as i64..=(at[0] + r).ceil() as i64 {
                let (dx, dy) = (x as f64 + 0.5 - at[0], y as f64 + 0.5 - at[1]);
                let d = if round { dx.hypot(dy) } else { dx.abs().max(dy.abs()) };
                self.blend(x, y, c, (radius + 0.5 - d).clamp(0.0, 1.0) as f32 * a);
            }
        }
    }

    /// 填满多边形：像素中心在轮廓内的都算。
    fn fill(&mut self, pts: &[[f64; 2]], c: [f32; 3], a: f32) {
        let lo = pts.iter().map(|p| p[1]).fold(f64::MAX, f64::min).max(0.0) as i64;
        let hi = pts.iter().map(|p| p[1]).fold(f64::MIN, f64::max).min(self.h as f64) as i64;
        let mut cross = Vec::new();
        for y in lo..=hi {
            let at = y as f64 + 0.5;
            cross.clear();
            for (i, p) in pts.iter().enumerate() {
                let q = pts[(i + 1) % pts.len()];
                if (p[1] > at) != (q[1] > at) {
                    cross.push(p[0] + (q[0] - p[0]) * (at - p[1]) / (q[1] - p[1]));
                }
            }
            cross.sort_by(f64::total_cmp);
            for span in cross.as_chunks::<2>().0 {
                let [x0, x1] = span.map(|x| (x - 0.5).ceil().clamp(0.0, self.w as f64) as i64);
                (x0..x1).for_each(|x| self.blend(x, y, c, a));
            }
        }
    }

    fn line(&mut self, a: [f64; 2], b: [f64; 2], half: f64, c: [f32; 3], alpha: f32) {
        let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
        let len2 = (dx * dx + dy * dy).max(1e-9);
        let r = half + 1.0;
        for y in ((a[1].min(b[1]) - r).floor() as i64).max(0)..=((a[1].max(b[1]) + r).ceil() as i64).min(self.h as i64) {
            for x in ((a[0].min(b[0]) - r).floor() as i64).max(0)..=((a[0].max(b[0]) + r).ceil() as i64).min(self.w as i64) {
                let (px, py) = (x as f64 + 0.5 - a[0], y as f64 + 0.5 - a[1]);
                let t = ((px * dx + py * dy) / len2).clamp(0.0, 1.0);
                let d = (px - t * dx).hypot(py - t * dy);
                self.blend(x, y, c, (half + 0.5 - d).clamp(0.0, 1.0) as f32 * alpha);
            }
        }
    }
}

fn rgb(c: [u8; 3]) -> [f32; 3] {
    c.map(|v| v as f32 / 255.0)
}

pub fn run(a: &RenderArgs) -> Result<Value> {
    let f = IsovFile::open(&a.file)?;
    let b = match (a.bbox, a.center, a.size) {
        (Some(b), ..) => b,
        (_, Some([x, y]), Some(s)) => [x - s / 2.0, y - s / 2.0, x + s / 2.0, y + s / 2.0],
        _ => extent(&f),
    };
    let b = check_box(b)?;
    let (bw, bh) = (b[2] - b[0], b[3] - b[1]);
    let scale = a.px as f64 / bw.max(bh);
    let (w, h) = (((bw * scale).round() as usize).max(1), ((bh * scale).round() as usize).max(1));
    // 单个基因是没有名称的一组。
    let single = a.genes.iter().map(|g| (None, std::slice::from_ref(g)));
    let mut sets = Vec::new();
    for (name, genes) in single.chain(a.markers.iter().map(|(n, g)| (Some(n), &g[..]))) {
        let mut genes = genes.iter().map(|g| find_gene(&f, g)).collect::<Result<Vec<_>>>()?;
        genes.sort_unstable();
        genes.dedup();
        sets.push((name, genes));
    }
    if a.colors.len() > sets.len() {
        let message = format!("{} colors for {} genes and marker sets", a.colors.len(), sets.len());
        bail!(Problem::new("too_many_colors", message, "give at most one color per gene and marker set"));
    }
    let image_names: Vec<String> = f.images.iter().map(|i| i.name.clone()).collect();
    // 没有指定且文件里没有时，跳过该图层而不是报错。
    let pick = |names: &[String], wanted: &Option<String>, what: &str| match wanted.as_deref() {
        Some("none") => Ok(None),
        None if names.is_empty() => Ok(None),
        w => find_layer(names, w, what).cloned().map(Some),
    };
    let image = pick(&image_names, &a.image, "image")?;
    let cells = pick(&f.segmentations, &a.cells, "cells")?;

    let mut cv = Canvas { w, h, px: vec![rgb(display::BACKGROUND); w * h] };
    let mut bright = false;
    if let Some(name) = &image {
        bright = draw_image(&f, name, b, scale, a.image_opacity, &mut cv)?;
    }

    let cell_color = a.cells_color.unwrap_or_else(|| display::cell_color(bright));
    let to_px = |p: [f32; 2]| [(p[0] as f64 - b[0]) * scale, (p[1] as f64 - b[1]) * scale];
    let mut notes = Vec::new();
    let mut found: Option<Vec<Found>> = None;
    if let Some(name) = &cells {
        let size = f.segmentation(name)?.median_diameter_um * scale;
        if size >= display::MIN_CELL_PX {
            let list = cells_in(&f, name, b)?;
            for cell in list.iter().filter(|_| a.cells_style.mask) {
                let pts: Vec<_> = cell.points.iter().map(|p| to_px(*p)).collect();
                cv.fill(&pts, rgb(cell_color), a.mask_opacity);
            }
            found = Some(list);
        } else {
            if a.cells_style.contour {
                notes.push("cells are too small to outline at this scale; render a smaller region".to_owned());
            }
            if a.cells_style.mask {
                // 与界面一样，看不清形状时每个细胞画一个圆点。
                let radius = (size / 2.0).max(display::MIN_CELL_DOT_PX);
                for at in f.cell_centers(name)?.into_iter().map(to_px) {
                    cv.mark(at, radius, true, rgb(cell_color), a.mask_opacity);
                }
            }
        }
    }

    let level = display::expression_level(&f.geometry, scale, f.top_level());
    let radius = (display::mark_um(&f.geometry, level) * scale / 2.0).max(display::MIN_MARK_PX);
    let is_round = f.geometry.spot_shape != SpotShape::Square || radius <= display::MIN_MARK_PX;
    let mut legend = Vec::new();
    for (i, (name, genes)) in sets.iter().enumerate() {
        let index = GeneSet(genes.iter().map(|&g| Ok(f.gene_index(g)?.into())).collect::<Result<_>>()?);
        let full = display::full_scale(&index, level);
        let color = a.colors.get(i).copied().unwrap_or(display::PALETTE[i % display::PALETTE.len()]);
        let code = display::color_code(color).to_lowercase();
        let mut umi = 0u64;
        for node in nodes(&f, level, b) {
            for bin in f.set_bins(&index, level, node.0, node.1)? {
                let [x, y] = center(&f.geometry, level, node, (bin.x, bin.y));
                if x >= b[0] && x < b[2] && y >= b[1] && y < b[3] {
                    umi += bin.count as u64;
                    let at = [(x - b[0]) * scale, (y - b[1]) * scale];
                    cv.mark(at, radius, is_round, rgb(color), display::intensity(bin.count, full));
                }
            }
        }
        let mut names = genes.iter().map(|&g| f.genes[g as usize].name.as_str());
        legend.push(match name {
            None => json!({ "gene": names.next(), "color": code, "umi_in_view": umi }),
            Some(n) => json!({ "marker_set": n, "genes": names.collect::<Vec<_>>(), "color": code, "umi_in_view": umi }),
        });
    }

    for Found { points: pts, .. } in found.iter().flatten().filter(|_| a.cells_style.contour) {
        for i in 0..pts.len() {
            cv.line(to_px(pts[i]), to_px(pts[(i + 1) % pts.len()]), 0.6, rgb(cell_color), a.contour_opacity);
        }
    }

    let bar_um = display::nice_length(bw / 4.0);
    let (x1, y1) = (w as f64 - 16.0, h as f64 - 16.0);
    let bar = if bright { [0.0; 3] } else { [1.0; 3] };
    cv.line([x1 - bar_um * scale, y1], [x1, y1], 1.5, bar, 1.0);

    let bytes: Vec<u8> = cv.px.par_iter().flat_map_iter(|p| p.map(|v| (v * 255.0).round() as u8)).collect();
    let img = image::RgbImage::from_raw(w as u32, h as u32, bytes).context("image size")?;
    if a.output.extension().is_none_or(|e| !e.eq_ignore_ascii_case("png")) {
        bail!(Problem::new("invalid_output", "the output must be a .png file", "use -o NAME.png"));
    }
    img.save(&a.output).with_context(|| a.output.display().to_string())?;
    Ok(json!({
        "output": a.output,
        "size_px": [w, h],
        "bbox_um": b.map(round),
        "um_per_px": round(1.0 / scale),
        "scale_bar_um": bar_um,
        "expression_bin_um": f.geometry.unit_um * (1u64 << level) as f64,
        "native_resolution": level == 0,
        "genes": legend,
        "image": image,
        "cells": cells,
        "cells_color": cells.is_some().then(|| display::color_code(cell_color).to_lowercase()),
        "cells_in_view": found.map(|c| c.len()),
        "notes": notes,
    }))
}

/// 返回图像是否为浅色背景的彩色染色（H&E）。
fn draw_image(f: &IsovFile, name: &str, b: [f64; 4], scale: f64, opacity: f32, cv: &mut Canvas) -> Result<bool> {
    let info = f.images.iter().find(|i| i.name == name).context("image")?;
    let inv = info.transform.inverse().context("image transform")?;
    let texel_um = (info.transform.0[0] * info.transform.0[4] - info.transform.0[1] * info.transform.0[3]).abs().sqrt();
    let level = display::raster_level(texel_um * scale, info.n_levels);
    let k = (1u64 << level) as f64;
    let size = [info.width, info.height].map(|n| n.div_ceil(1 << level));
    // 盒子四角变换到图像像素，取外接矩形，读取覆盖的 tile。
    let corners = [(b[0], b[1]), (b[2], b[1]), (b[0], b[3]), (b[2], b[3])].map(|(x, y)| inv.apply(x, y).map(|v| v / k));
    let tiles = |d: usize| {
        let lo = corners.iter().map(|c| c[d]).fold(f64::MAX, f64::min);
        let hi = corners.iter().map(|c| c[d]).fold(f64::MIN, f64::max);
        let last = (size[d] - 1) / IMAGE_TILE;
        if hi < 0.0 || lo >= size[d] as f64 {
            return (0, 0);
        }
        ((lo.max(0.0) as u32) / IMAGE_TILE, (hi as u32 / IMAGE_TILE).min(last) + 1)
    };
    let ((x0, x1), (y0, y1)) = (tiles(0), tiles(1));
    let want: Vec<(u32, u32)> = (y0..y1).flat_map(|y| (x0..x1).map(move |x| (x, y))).collect();
    let got = want.par_iter().map(|&(x, y)| f.image_tile(info, level, x, y, IMAGE_TILE)).collect::<Result<Vec<_>>>()?;
    let ch = info.channels as usize;
    let (w, across) = (cv.w, (x1 - x0) as usize);
    cv.px.par_iter_mut().enumerate().for_each(|(i, p)| {
        let (x, y) = (b[0] + ((i % w) as f64 + 0.5) / scale, b[1] + ((i / w) as f64 + 0.5) / scale);
        let [u, v] = inv.apply(x, y).map(|v| v / k);
        if u < 0.0 || v < 0.0 || u >= size[0] as f64 || v >= size[1] as f64 {
            return;
        }
        let (u, v) = (u as u32, v as u32);
        let (tx, ty) = (u / IMAGE_TILE, v / IMAGE_TILE);
        if tx < x0 || tx >= x1 || ty < y0 || ty >= y1 {
            return;
        }
        let t = &got[(ty - y0) as usize * across + (tx - x0) as usize];
        let at = ((v % IMAGE_TILE * t.width + u % IMAGE_TILE) as usize) * ch;
        for c in 0..3 {
            let s = t.data[at + c.min(ch - 1)] as f32 / 255.0;
            p[c] += (s - p[c]) * opacity;
        }
    });
    Ok(ch == 3)
}
