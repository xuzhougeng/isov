//! 把一块区域画成 PNG。显示规则与图形界面相同（见 `isov_core::display`）。

use std::path::{Path, PathBuf};

use anyhow::{Context, Result, bail};
use clap::Args;
use rayon::prelude::*;
use isov_core::markers::{split_genes, split_set};
use isov_core::metadata::{Legend, MISSING};
use isov_core::view::{self, Color, ColorBy, View};
use isov_core::{GeneSet, Problem, IsovFile, SpotShape, display};
use serde_json::{Value, json};

use crate::{Found, cells_in, center, check_box, extent, find_gene, find_layer, nodes, numbers, round};

const IMAGE_TILE: u32 = 512;

#[derive(Args)]
pub struct RenderArgs {
    #[arg(required_unless_present = "view")]
    file: Option<PathBuf>,
    /// A view saved in the viewer (JSON): the same place, genes, colors and layers. Other options
    /// override it; --genes and --markers replace its genes. FILE is only needed if the data moved
    #[arg(long, value_name = "JSON")]
    view: Option<PathBuf>,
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
    /// Turn the slide clockwise around the center of the region, which keeps its width and height
    #[arg(long, value_name = "DEGREES", value_parser = degrees, allow_hyphen_values = true)]
    rotate: Option<f64>,
    /// Longer side of the PNG in pixels
    #[arg(long, default_value_t = 1200, value_parser = clap::value_parser!(u32).range(64..=8192))]
    px: u32,
    /// Stain layer; defaults to the first one, `none` hides it
    #[arg(long)]
    image: Option<String>,
    /// 0 to 1 [default: 0.8]
    #[arg(long, value_parser = opacity)]
    image_opacity: Option<f32>,
    /// Boundary layer; defaults to the first one, `none` hides it
    #[arg(long)]
    cells: Option<String>,
    /// Second boundary layer, drawn as an outline
    #[arg(long, value_name = "LAYER")]
    overlay: Option<String>,
    /// Draw the cells as `contour`, `mask` (filled), or `both` [default: contour]
    #[arg(long, value_parser = style)]
    cells_style: Option<Style>,
    /// Color code of the cells; defaults to white, or black on a color stain
    #[arg(long, value_name = "COLOR", value_parser = color)]
    cells_color: Option<[u8; 3]>,
    /// Fill the cells with the colors of this metadata column; the legend is in the result
    #[arg(long, value_name = "COLUMN")]
    color_by: Option<String>,
    /// 0 to 1 [default: 0.85]
    #[arg(long, value_parser = opacity)]
    contour_opacity: Option<f32>,
    /// 0 to 1 [default: 0.5]
    #[arg(long, value_parser = opacity)]
    mask_opacity: Option<f32>,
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

fn opacity(s: &str) -> Result<f32, String> {
    s.parse().ok().filter(|v| (0.0..=1.0).contains(v)).ok_or("expected a number from 0 to 1".into())
}

fn degrees(s: &str) -> Result<f64, String> {
    s.parse().ok().filter(|v: &f64| v.is_finite()).ok_or("expected an angle in degrees".into())
}

#[derive(Clone, Copy)]
struct Style {
    contour: bool,
    mask: bool,
}

fn style(s: &str) -> Result<Style, String> {
    display::cell_style(s).map(|[contour, mask]| Style { contour, mask }).ok_or("expected contour, mask or both".into())
}

/// 图上的位置与微米之间的换算，规则与界面的 `Camera` 相同。
#[derive(Clone, Copy)]
struct Frame {
    center: [f64; 2],
    /// 顺时针转过的角度的正弦和余弦。
    turn: [f64; 2],
    /// 每微米多少像素。
    scale: f64,
    px: [f64; 2],
    /// 要读取的范围（微米）：没有转过时就是这个区域，转过时是外接矩形。
    bounds: [f64; 4],
}

impl Frame {
    fn to_px(self, p: [f64; 2]) -> [f64; 2] {
        let ([s, c], [x, y]) = (self.turn, [0, 1].map(|k| (p[k] - self.center[k]) * self.scale));
        [c * x - s * y + self.px[0] / 2.0, s * x + c * y + self.px[1] / 2.0]
    }

    fn to_um(self, p: [f64; 2]) -> [f64; 2] {
        let ([s, c], [x, y]) = (self.turn, [0, 1].map(|k| (p[k] - self.px[k] / 2.0) / self.scale));
        [c * x + s * y + self.center[0], c * y - s * x + self.center[1]]
    }

    /// 外接矩形里的一点是否真的在图上。
    fn contains(self, p: [f64; 2]) -> bool {
        let (at, b) = (self.to_px(p), self.bounds);
        // 没有转过时直接比较坐标，数出来的 UMI 与 `isov query` 完全一致。
        (0..2).all(|k| p[k] >= b[k] && p[k] < b[k + 2])
            && (self.turn == [0.0, 1.0] || (0..2).all(|k| at[k] >= 0.0 && at[k] < self.px[k]))
    }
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

    /// `square` 给出方形标记转过的角度（正弦、余弦），没有就是圆形。
    fn mark(&mut self, at: [f64; 2], radius: f64, square: Option<[f64; 2]>, c: [f32; 3], a: f32) {
        let r = (radius + 1.0) * square.map_or(1.0, |[s, c]| s.abs() + c.abs());
        for y in (at[1] - r).floor() as i64..=(at[1] + r).ceil() as i64 {
            for x in (at[0] - r).floor() as i64..=(at[0] + r).ceil() as i64 {
                let (dx, dy) = (x as f64 + 0.5 - at[0], y as f64 + 0.5 - at[1]);
                let d = match square {
                    Some([s, c]) => (c * dx + s * dy).abs().max((c * dy - s * dx).abs()),
                    None => dx.hypot(dy),
                };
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

impl Canvas {
    fn outline(&mut self, cells: &[Found], to_px: impl Fn([f32; 2]) -> [f64; 2], c: [f32; 3], alpha: f32) {
        for Found { points: pts, .. } in cells {
            for i in 0..pts.len() {
                self.line(to_px(pts[i]), to_px(pts[(i + 1) % pts.len()]), 0.6, c, alpha);
            }
        }
    }
}

fn rgb(c: [u8; 3]) -> [f32; 3] {
    c.map(|v| v as f32 / 255.0)
}

/// 把参数和 `--view` 合成一个视野。位置留给 [`frame`]，因为默认的位置要看文件和旋转角度。
fn settings(a: &RenderArgs, base: View) -> Result<View> {
    let mut v = base;
    if !a.genes.is_empty() || !a.markers.is_empty() {
        // 单个基因是没有名称的一组。
        let set = |name, genes| view::Genes { name, genes, color: None, visible: true };
        let single = a.genes.iter().map(|g| set(None, vec![g.clone()]));
        v.genes = single.chain(a.markers.iter().map(|(n, g)| set(Some(n.clone()), g.clone()))).collect();
    }
    if a.colors.len() > v.genes.len() {
        let message = format!("{} colors for {} genes and marker sets", a.colors.len(), v.genes.len());
        bail!(Problem::new("too_many_colors", message, "give at most one color per gene and marker set"));
    }
    for (g, c) in v.genes.iter_mut().zip(&a.colors) {
        g.color = Some(Color(*c));
    }
    // `none` 是不显示。
    let pick = |s: &String| Some((s != "none").then(|| s.clone()));
    v.image = a.image.as_ref().map_or(v.image, pick);
    if let Some(cells) = a.cells.as_ref().map(pick)
        && cells != v.cells
    {
        // metadata 属于某一个边界图层，叠加的要与它不同。
        v.color_by = None;
        v.overlay = v.overlay.filter(|o| cells.as_ref().and_then(Option::as_ref) != Some(o));
        v.cells = cells;
    }
    v.overlay = a.overlay.clone().or(v.overlay);
    v.color_by = a.color_by.clone().map(ColorBy::new).or(v.color_by);
    if let Some(s) = a.cells_style {
        (v.contour, v.mask) = (s.contour, s.mask);
    }
    v.image_opacity = a.image_opacity.unwrap_or(v.image_opacity);
    v.contour_opacity = a.contour_opacity.unwrap_or(v.contour_opacity);
    v.mask_opacity = a.mask_opacity.unwrap_or(v.mask_opacity);
    v.rotate_degrees = a.rotate.unwrap_or(v.rotate_degrees);
    Ok(v)
}

/// 画哪里、画多大。
fn frame(a: &RenderArgs, v: &View, f: &IsovFile) -> Result<Frame> {
    let turn = <[f64; 2]>::from(v.rotate_degrees.to_radians().sin_cos());
    let enclosing = |[w, h]: [f64; 2]| {
        let [s, c] = turn.map(f64::abs);
        [c * w + s * h, s * w + c * h]
    };
    let (center, size) = match (a.bbox, a.center, a.size) {
        (Some(b), ..) => {
            let b = check_box(b)?;
            ([0, 1].map(|k| (b[k] + b[k + 2]) / 2.0), [b[2] - b[0], b[3] - b[1]])
        }
        (_, Some(c), Some(s)) => (c, [s, s]),
        _ if a.view.is_some() => (v.center_um, [v.width_um.unwrap_or(v.size_um), v.size_um]),
        _ => {
            // 全片：转过以后仍然完整。
            let b = extent(f);
            ([0, 1].map(|k| (b[k] + b[k + 2]) / 2.0), enclosing([b[2] - b[0], b[3] - b[1]]))
        }
    };
    let around = |[w, h]: [f64; 2]| {
        [center[0] - w / 2.0, center[1] - h / 2.0, center[0] + w / 2.0, center[1] + h / 2.0]
    };
    check_box(around(size))?;
    let bounds = match a.bbox {
        Some(b) if turn == [0.0, 1.0] => b,
        _ => around(enclosing(size)),
    };
    let scale = a.px as f64 / size[0].max(size[1]);
    Ok(Frame { center, turn, scale, px: size.map(|v| (v * scale).round().max(1.0)), bounds })
}

fn read_view(path: &Path) -> Result<View> {
    match View::read(path)? {
        Some(v) => Ok(v),
        None => bail!(Problem::new(
            "invalid_view",
            format!("{} is not a saved view", path.display()),
            "save one with `Save view…` in isov-viewer; the fields are described in docs/FORMAT.md",
        )),
    }
}

pub fn run(a: &RenderArgs) -> Result<Value> {
    let base = a.view.as_deref().map(read_view).transpose()?.unwrap_or_default();
    let data = match (&a.file, &a.view) {
        (Some(f), _) => f.clone(),
        (None, Some(p)) => base.locate(p).ok_or_else(|| {
            let message = format!("the data file of this view is missing: {}", base.file.display());
            Problem::new("file_not_found", message, "put it next to the view, or run `isov render FILE --view JSON`")
        })?,
        (None, None) => unreachable!("clap requires one of them"),
    };
    let f = IsovFile::open(&data)?;
    let v = settings(a, base)?;
    let fr = frame(a, &v, &f)?;
    let (b, scale) = (fr.bounds, fr.scale);
    let [w, h] = fr.px.map(|v| v as usize);
    let square = Some(fr.turn);
    let mut sets = Vec::new();
    for (i, set) in v.genes.iter().enumerate().filter(|(_, s)| s.visible) {
        let mut genes = set.genes.iter().map(|g| find_gene(&f, g)).collect::<Result<Vec<_>>>()?;
        genes.sort_unstable();
        genes.dedup();
        let color = set.color.map_or(display::PALETTE[i % display::PALETTE.len()], |c| c.0);
        sets.push((set.name.as_ref(), genes, color));
    }
    let image_names: Vec<String> = f.images.iter().map(|i| i.name.clone()).collect();
    // 没有指定且文件里没有时，跳过该图层而不是报错。
    let pick = |names: &[String], wanted: &Option<Option<String>>, what: &str| match wanted {
        Some(None) => Ok(None),
        None if names.is_empty() => Ok(None),
        w => find_layer(names, w.as_ref().and_then(Option::as_deref), what).cloned().map(Some),
    };
    let image = pick(&image_names, &v.image, "image")?;
    let cells = pick(&f.segmentations, &v.cells, "cells")?;
    let overlay = v.overlay.as_deref().map(|o| find_layer(&f.segmentations, Some(o), "cells")).transpose()?;
    if overlay.is_some() && overlay == cells.as_ref() {
        let hint = format!("choose another layer: {}", f.segmentations.join(", "));
        bail!(Problem::new("duplicate_layer", "--overlay is the layer that is already shown", hint));
    }
    // 每个细胞在色表里的位置，以及色表。
    let coloring = v.color_by.as_ref().map(|c| cell_colors(&f, cells.as_deref(), c)).transpose()?;

    let mut cv = Canvas { w, h, px: vec![rgb(display::BACKGROUND); w * h] };
    let mut bright = false;
    if let Some(name) = &image {
        let channels = draw_image(&f, name, fr, v.image_opacity, v.image_gain, &mut cv)?;
        bright = display::bright(channels, v.image_opacity);
    }

    let color_of = |layer: &str| v.cells_colors.get(layer).map(|c| c.0);
    let cell_color = a.cells_color.or_else(|| color_of(cells.as_deref()?)).unwrap_or_else(|| display::cell_color(bright));
    let to_px = |p: [f32; 2]| fr.to_px(p.map(f64::from));
    let mut notes = Vec::new();
    let mut found: Option<Vec<Found>> = None;
    // 自下而上与界面相同：染色、细胞填充、细胞轮廓、叠加的轮廓、基因。
    if let Some(name) = &cells {
        let filled = v.color_by.as_ref().map_or(v.mask, |c| c.visible);
        let fill = |cell: usize| match &coloring {
            Some(c) => c.of(cell),
            None => Some(cell_color),
        };
        let size = f.segmentation(name)?.median_diameter_um * scale;
        if size >= display::MIN_CELL_PX {
            let mut list = cells_in(&f, name, b)?;
            if v.rotate_degrees != 0.0 {
                // 外接矩形的四角在图外。
                list.retain(|cell| {
                    let pts: Vec<_> = cell.points.iter().map(|p| to_px(*p)).collect();
                    (0..2).all(|k| pts.iter().any(|p| p[k] >= 0.0) && pts.iter().any(|p| p[k] <= fr.px[k]))
                });
            }
            for cell in list.iter().filter(|_| filled) {
                if let Some(c) = fill(cell.index as usize) {
                    let pts: Vec<_> = cell.points.iter().map(|p| to_px(*p)).collect();
                    cv.fill(&pts, rgb(c), v.mask_opacity);
                }
            }
            if v.contour {
                cv.outline(&list, to_px, rgb(cell_color), v.contour_opacity);
            }
            found = Some(list);
        } else {
            if v.contour {
                notes.push("cells are too small to outline at this scale; render a smaller region".to_owned());
            }
            if filled {
                // 与界面一样，看不清形状时每个细胞画一个圆点。
                let radius = (size / 2.0).max(display::MIN_CELL_DOT_PX);
                for (i, at) in f.cell_centers(name)?.into_iter().map(to_px).enumerate() {
                    if let Some(c) = fill(i) {
                        cv.mark(at, radius, None, rgb(c), v.mask_opacity);
                    }
                }
            }
        }
    }
    let overlay_color = overlay.map(|name| color_of(name).unwrap_or(display::OVERLAY));
    if let (Some(name), Some(c), true) = (overlay, overlay_color, v.contour) {
        if f.segmentation(name)?.median_diameter_um * scale >= display::MIN_CELL_PX {
            cv.outline(&cells_in(&f, name, b)?, to_px, rgb(c), v.contour_opacity);
        } else {
            notes.push("overlay cells are too small to outline at this scale; render a smaller region".to_owned());
        }
    }
    if v.density == Some(true) {
        notes.push("the view shows the total expression of all genes, which render does not draw".to_owned());
    }
    if v.transcript_color.is_some() {
        notes.push("the view colors single transcripts, which render does not draw".to_owned());
    }

    let level = display::expression_level(&f.geometry, scale, f.top_level());
    let radius = (display::mark_um(&f.geometry, level) * scale / 2.0).max(display::MIN_MARK_PX);
    let is_round = f.geometry.spot_shape != SpotShape::Square || radius <= display::MIN_MARK_PX;
    let radius = radius * v.dot_size as f64;
    let mut legend = Vec::new();
    for (name, genes, color) in sets {
        let index = GeneSet(genes.iter().map(|&g| Ok(f.gene_index(g)?.into())).collect::<Result<_>>()?);
        let full = display::full_scale(&index, level);
        let code = display::color_code(color).to_lowercase();
        let mut umi = 0u64;
        for node in nodes(&f, level, b) {
            for bin in f.set_bins(&index, level, node.0, node.1)? {
                let [x, y] = center(&f.geometry, level, node, (bin.x, bin.y));
                if fr.contains([x, y]) {
                    umi += bin.count as u64;
                    let shape = square.filter(|_| !is_round);
                    cv.mark(fr.to_px([x, y]), radius, shape, rgb(color), display::intensity(bin.count, full));
                }
            }
        }
        let mut names = genes.iter().map(|&g| f.genes[g as usize].name.as_str());
        legend.push(match name {
            None => json!({ "gene": names.next(), "color": code, "umi_in_view": umi }),
            Some(n) => json!({ "marker_set": n, "genes": names.collect::<Vec<_>>(), "color": code, "umi_in_view": umi }),
        });
    }

    let bar_um = display::nice_length(fr.px[0] / scale / 4.0);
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
        "rotate_degrees": v.rotate_degrees,
        "um_per_px": round(1.0 / scale),
        "scale_bar_um": bar_um,
        "expression_bin_um": f.geometry.unit_um * (1u64 << level) as f64,
        "native_resolution": level == 0,
        "genes": legend,
        "image": image,
        "cells": cells,
        "cells_color": cells.is_some().then(|| display::color_code(cell_color).to_lowercase()),
        "cells_in_view": found.map(|c| c.len()),
        "color_by": coloring.map(|c| c.legend),
        "overlay": overlay,
        "overlay_color": overlay_color.map(|c| display::color_code(c).to_lowercase()),
        "notes": notes,
    }))
}

struct CellColors {
    slots: Vec<u16>,
    /// 隐藏的分类没有颜色。
    lut: Vec<Option<[u8; 3]>>,
    legend: Value,
}

impl CellColors {
    fn of(&self, cell: usize) -> Option<[u8; 3]> {
        let slot = self.slots.get(cell).filter(|s| **s != MISSING)?;
        *self.lut.get(*slot as usize)?
    }
}

fn cell_colors(f: &IsovFile, layer: Option<&str>, by: &ColorBy) -> Result<CellColors> {
    let Some(layer) = layer else {
        bail!(Problem::new("layer_not_found", "coloring by metadata needs a boundary layer", "choose one with --cells"));
    };
    let names = f.metadata_names(layer)?;
    let Some(name) = names.iter().find(|n| n.eq_ignore_ascii_case(&by.column)) else {
        let hint = match names.is_empty() {
            true => "add metadata with `isov add FILE --metadata PATH`".to_owned(),
            false => format!("available: {}", names.join(", ")),
        };
        bail!(Problem::new("column_not_found", format!("no metadata column {:?} on layer {layer:?}", by.column), hint));
    };
    let (coloring, hidden) = by.apply(f.metadata(layer, name)?);
    let code = |c| display::color_code(c).to_lowercase();
    let (lut, legend): (Vec<_>, _) = match &coloring.legend {
        Legend::Range(range) => {
            let ends = [0.0, 1.0].map(|t| code(display::sequential_color(t)));
            let lut = (0..=255).map(|i| Some(display::sequential_color(i as f32 / 255.0))).collect();
            (lut, json!({ "column": name, "kind": "continuous", "p2_p98": range, "colors": ends }))
        }
        Legend::Labels(labels) => {
            let lut: Vec<_> = (0..labels.len()).map(|i| (!hidden.contains(&i)).then(|| display::category_color(i))).collect();
            // 隐藏的分类颜色为 null。
            let rows: Vec<Value> = labels.iter().zip(&lut).map(|((l, _), c)| json!([l, c.map(code)])).collect();
            (lut, json!({ "column": name, "kind": "category", "categories": rows }))
        }
    };
    Ok(CellColors { slots: coloring.slots, lut, legend })
}

/// 返回图像的通道数。
fn draw_image(f: &IsovFile, name: &str, fr: Frame, opacity: f32, gain: f32, cv: &mut Canvas) -> Result<u32> {
    let (b, scale) = (fr.bounds, fr.scale);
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
        let [x, y] = fr.to_um([(i % w) as f64 + 0.5, (i / w) as f64 + 0.5]);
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
            let s = (t.data[at + c.min(ch - 1)] as f32 / 255.0 * gain).min(1.0);
            p[c] += (s - p[c]) * opacity;
        }
    });
    Ok(info.channels)
}
