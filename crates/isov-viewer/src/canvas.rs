//! 视野、图层绘制和细胞拾取。

use eframe::egui::{Pos2, Rect, Vec2};
use isov_core::{Affine, SpotShape, display};

use crate::gpu::{Command, Uniform};
use crate::tiles::{DENSITY_TILE, IMAGE_TILE, Key, Source, Tiles};

/// 视野：画布中心对应的位置和缩放。
#[derive(Clone, Copy, Debug)]
pub struct Camera {
    pub center: [f64; 2],
    /// 每微米多少逻辑像素。
    pub scale: f64,
}

impl Camera {
    pub fn fit(origin: [f64; 2], size: [f64; 2], canvas: Vec2) -> Self {
        let scale = (canvas.x as f64 / size[0]).min(canvas.y as f64 / size[1]) * 0.95;
        Self { center: [0, 1].map(|k| origin[k] + size[k] / 2.0), scale: if scale > 0.0 { scale } else { 1.0 } }
    }

    pub fn to_um(self, rect: Rect, p: Pos2) -> [f64; 2] {
        let d = p - rect.center();
        [self.center[0] + d.x as f64 / self.scale, self.center[1] + d.y as f64 / self.scale]
    }

    pub fn to_screen(self, rect: Rect, um: [f64; 2]) -> Pos2 {
        let d = [0, 1].map(|k| ((um[k] - self.center[k]) * self.scale) as f32);
        rect.center() + Vec2::new(d[0], d[1])
    }

    pub fn pan(&mut self, d: Vec2) {
        self.center[0] -= d.x as f64 / self.scale;
        self.center[1] -= d.y as f64 / self.scale;
    }

    /// 以 `at` 为不动点缩放。
    pub fn zoom(&mut self, rect: Rect, at: Pos2, factor: f64, range: [f64; 2]) {
        let before = self.to_um(rect, at);
        self.scale = (self.scale * factor).clamp(range[0], range[1]);
        let after = self.to_um(rect, at);
        for k in 0..2 {
            self.center[k] += before[k] - after[k];
        }
    }
}

pub struct GeneLayer {
    pub gene: u32,
    pub color: usize,
    pub visible: bool,
}

pub struct Layers {
    pub genes: Vec<GeneLayer>,
    pub mark_scale: f32,
    pub density: bool,
    pub image: Option<u32>,
    pub image_opacity: f32,
    pub image_gain: f32,
    pub cells: Option<u32>,
}

/// 画出来之后才知道的信息，供状态栏使用。
#[derive(Default)]
pub struct Shown {
    pub level: u32,
    pub cells_too_small: bool,
    cell_tiles: Vec<Key>,
}

struct Painter<'a> {
    camera: Camera,
    /// 画布大小，物理像素。
    canvas: [f64; 2],
    /// 每微米多少物理像素。
    scale: f64,
    tiles: &'a mut Tiles,
    out: Vec<Command>,
}

impl Painter<'_> {
    fn px(&self, um: [f64; 2]) -> [f64; 2] {
        [0, 1].map(|k| (um[k] - self.camera.center[k]) * self.scale + self.canvas[k] / 2.0)
    }

    /// 可见范围（微米）：左、上、右、下。
    fn view(&self) -> [f64; 4] {
        let h = [0, 1].map(|k| self.canvas[k] / 2.0 / self.scale);
        let c = self.camera.center;
        [c[0] - h[0], c[1] - h[1], c[0] + h[0], c[1] + h[1]]
    }

    fn uniform(&self, origin: [f64; 2], bx: [f64; 2], by: [f64; 2], color: [f32; 4], params: [f32; 4]) -> Uniform {
        Uniform {
            origin: origin.map(|v| v as f32),
            basis_x: bx.map(|v| v as f32),
            basis_y: by.map(|v| v as f32),
            canvas: self.canvas.map(|v| v as f32),
            color,
            uv: [0.0, 0.0, 1.0, 1.0],
            params,
        }
    }

    /// 栅格图层（图像、总表达）。`to_um` 把第 0 层的像素映射到微米。
    fn raster(&mut self, source: Source, to_um: Affine, size: [u32; 2], levels: std::ops::Range<u32>, side: u32, color: [f32; 4], params: [f32; 4]) {
        let Some(inv) = to_um.inverse() else { return };
        let m = to_um.0;
        let texel = (m[0] * m[4] - m[1] * m[3]).abs().sqrt() * self.scale;
        let n_levels = levels.end;
        let want = display::raster_level(texel, n_levels).max(levels.start);
        let v = self.view();
        let corners = [(v[0], v[1]), (v[2], v[1]), (v[0], v[3]), (v[2], v[3])].map(|(x, y)| inv.apply(x, y));
        let step = side as f64 * (1u64 << want) as f64;
        let Some([x0, y0, x1, y1]) = cover(&corners, step, size) else { return };
        for (x, y) in near_first(x0, y0, x1, y1) {
            let key = Key { source, level: want, x, y };
            // 还没读到时，用更粗一层里对应的那一小块顶上，画面不会出现空洞。
            let found = match self.tiles.get(key) {
                Some(t) => Some((t, 0)),
                None => (1..n_levels - want).find_map(|up| {
                    let k = Key { source, level: want + up, x: x >> up, y: y >> up };
                    self.tiles.peek(k).map(|t| (t, up))
                }),
            };
            let Some((tile, up)) = found else { continue };
            let Some(shape) = tile.shape.clone() else { continue };
            let unit = (1u64 << want) as f64;
            let dims = size.map(|n| n.div_ceil(1 << want));
            let w = side.min(dims[0] - x * side) as f64;
            let h = side.min(dims[1] - y * side) as f64;
            let (ox, oy) = ((x * side) as f64 * unit, (y * side) as f64 * unit);
            let at = |dx: f64, dy: f64| self.px(to_um.apply(ox + dx * unit, oy + dy * unit));
            let (o, ex, ey) = (at(0.0, 0.0), at(w, 0.0), at(0.0, h));
            let mut u = self.uniform(o, [ex[0] - o[0], ex[1] - o[1]], [ey[0] - o[0], ey[1] - o[1]], color, params);
            let f = (1u64 << up) as f64;
            let part = |i: u32, len: f64, total: u32| {
                let a = ((i % (1 << up)) * side) as f64 / f;
                [(a / total as f64) as f32, ((a + len / f) / total as f64) as f32]
            };
            let (us, vs) = (part(x, w, tile.size[0]), part(y, h, tile.size[1]));
            u.uv = [us[0], vs[0], us[1], vs[1]];
            self.out.push(Command { shape, uniform: u, clip: None });
        }
    }

    fn gene(&mut self, gene: u32, color: usize, level: u32, mark_scale: f32) {
        let Some(index) = self.tiles.index(gene) else { return };
        let (g, size) = (self.tiles.file().geometry, [self.tiles.file().width, self.tiles.file().height]);
        let top = self.tiles.file().top_level();
        let node_units = |l: u32| g.tile_size as f64 * (1u64 << l) as f64;
        let v = self.view();
        // 标记可能伸出所在的格子，向外多取一点。
        let pad = display::mark_um(&g, level);
        let corners = [[v[0] - pad, v[1] - pad], [v[2] + pad, v[3] + pad]]
            .map(|p| [0, 1].map(|k| (p[k] - g.origin_um[k]) / g.unit_um));
        let Some([x0, y0, x1, y1]) = cover(&corners, node_units(level), size) else { return };
        let [r, gr, b] = display::PALETTE[color % display::PALETTE.len()].map(|c| c as f32 / 255.0);
        for (x, y) in near_first(x0, y0, x1, y1) {
            if index.records_in(level, x, y) == 0 {
                continue;
            }
            let source = Source::Gene(gene);
            let found = match self.tiles.get(Key { source, level, x, y }) {
                Some(t) => Some((t, level)),
                None => (level + 1..=top).find_map(|l| {
                    let up = l - level;
                    self.tiles.peek(Key { source, level: l, x: x >> up, y: y >> up }).map(|t| (t, l))
                }),
            };
            let Some((tile, l)) = found else { continue };
            let Some(shape) = tile.shape.clone() else { continue };
            let node = |l: u32, x: u32, y: u32| {
                let s = node_units(l) * g.unit_um;
                self.px([g.origin_um[0] + x as f64 * s, g.origin_um[1] + y as f64 * s])
            };
            let up = l - level;
            let o = node(l, x >> up, y >> up);
            let bin = g.unit_um * (1u64 << l) as f64 * self.scale;
            let ppp = self.scale / self.camera.scale;
            let least = display::MIN_MARK_PX * ppp;
            let radius = (display::mark_um(&g, l) * self.scale / 2.0).max(least) * mark_scale as f64;
            let round = g.spot_shape != SpotShape::Square || radius <= least * 1.01;
            let params = [radius as f32, display::full_scale(&index, l), round as u32 as f32, 0.0];
            let u = self.uniform(o, [bin, 0.0], [0.0, bin], [r, gr, b, 1.0], params);
            // 用粗一层代替时只画这个节点的范围，不与旁边已经读好的重叠。
            let clip = (up > 0).then(|| {
                let (a, b) = (node(level, x, y), node(level, x + 1, y + 1));
                [a[0], a[1], b[0], b[1]].map(|v| v as f32)
            });
            self.out.push(Command { shape, uniform: u, clip });
        }
    }

    fn cells(&mut self, layer: u32, dark_lines: bool, shown: &mut Shown) {
        let Some(seg) = self.tiles.segmentation(layer) else { return };
        if seg.median_diameter_um * self.camera.scale < display::MIN_CELL_PX {
            shown.cells_too_small = true;
            return;
        }
        // 选一个让节点在屏幕上大小适中的层级，瓦片数和每块的细胞数都不会太多。
        let level = ((400.0 / (seg.tile_um * self.camera.scale)).log2().round().max(0.0) as u32).min(16);
        let side = seg.tile_um * (1u64 << level) as f64;
        let (v, r) = (self.view(), seg.max_radius_um);
        let range = |lo: f64, hi: f64| {
            let max = (65_536u32 >> level).max(1) - 1;
            let at = |v: f64| ((v / side).floor().max(0.0) as u32).min(max);
            at(lo - r)..=at(hi + r)
        };
        let color = if dark_lines { [0.08, 0.08, 0.12, 0.9] } else { [1.0, 1.0, 1.0, 0.85] };
        let half = (0.6 * self.scale / self.camera.scale) as f32;
        for y in range(v[1], v[3]) {
            for x in range(v[0], v[2]) {
                let key = Key { source: Source::Cells(layer), level, x, y };
                let Some(tile) = self.tiles.get(key) else { continue };
                let Some(shape) = tile.shape.clone() else { continue };
                let o = self.px([x as f64 * side, y as f64 * side]);
                let u = self.uniform(o, [self.scale, 0.0], [0.0, self.scale], color, [half, 0.0, 0.0, 0.0]);
                self.out.push(Command { shape, uniform: u, clip: None });
                shown.cell_tiles.push(key);
            }
        }
    }
}

/// 与视野相交的瓦片范围 `[x0, y0, x1, y1)`。
fn cover(corners: &[[f64; 2]], step: f64, size: [u32; 2]) -> Option<[u32; 4]> {
    let axis = |k: usize| {
        let lo = corners.iter().map(|c| c[k]).fold(f64::MAX, f64::min);
        let hi = corners.iter().map(|c| c[k]).fold(f64::MIN, f64::max);
        if hi <= 0.0 || lo >= size[k] as f64 {
            return None;
        }
        let end = (size[k] as f64 / step).ceil();
        Some(((lo.max(0.0) / step) as u32, (hi / step).ceil().min(end) as u32))
    };
    let ((x0, x1), (y0, y1)) = (axis(0)?, axis(1)?);
    Some([x0, y0, x1, y1])
}

/// 从中心向外排列，先读用户正在看的地方。
fn near_first(x0: u32, y0: u32, x1: u32, y1: u32) -> Vec<(u32, u32)> {
    let mut v: Vec<_> = (y0..y1).flat_map(|y| (x0..x1).map(move |x| (x, y))).collect();
    let (cx, cy) = ((x0 + x1) as i64 - 1, (y0 + y1) as i64 - 1);
    v.sort_by_key(|&(x, y)| (2 * x as i64 - cx).pow(2) + (2 * y as i64 - cy).pow(2));
    v
}

/// 生成一帧的绘制命令。自下而上：染色、总表达、细胞边界、基因。
pub fn paint(camera: Camera, rect: Rect, ppp: f32, layers: &Layers, show_cells: bool, tiles: &mut Tiles) -> (Vec<Command>, Shown) {
    let ppp = ppp as f64;
    let mut shown = Shown::default();
    let mut p = Painter {
        camera,
        canvas: [rect.width() as f64 * ppp, rect.height() as f64 * ppp],
        scale: camera.scale * ppp,
        tiles,
        out: Vec::new(),
    };
    let image = layers.image.map(|i| (i, p.tiles.file().images[i as usize].clone()));
    if let Some((i, info)) = &image {
        let rgb = info.channels == 3;
        p.raster(
            Source::Image(*i),
            info.transform,
            [info.width, info.height],
            0..info.n_levels,
            IMAGE_TILE,
            [1.0, 1.0, 1.0, layers.image_opacity],
            [rgb as u32 as f32, layers.image_gain, 0.0, 0.0],
        );
    }
    let bright = image.is_some_and(|(_, i)| i.channels == 3) && layers.image_opacity > 0.4;
    let file = p.tiles.file();
    let g = file.geometry;
    if layers.density {
        let base = file.density_base;
        let size = [file.width.div_ceil(1 << base), file.height.div_ceil(1 << base)];
        let n = file.density_levels;
        let to_um = Affine::scale_offset(g.unit_um * (1u64 << base) as f64, g.origin_um);
        let finest = display::density_floor(&g, to_um.0[0], n);
        let color = if bright { [0.1, 0.2, 0.6, 0.6] } else { [0.45, 0.6, 0.9, 0.7] };
        p.raster(Source::Density, to_um, size, finest..n, DENSITY_TILE, color, [2.0, 1.0, 0.0, 0.0]);
    }
    shown.level = display::expression_level(&g, camera.scale, p.tiles.file().top_level());
    if let Some(layer) = layers.cells.filter(|_| show_cells) {
        p.cells(layer, bright, &mut shown);
    }
    for l in layers.genes.iter().filter(|l| l.visible) {
        p.gene(l.gene, l.color, shown.level, layers.mark_scale);
    }
    (p.out, shown)
}

/// 指针下的细胞。重叠时取最小的一个。
pub struct Hover {
    pub cell: u64,
    pub outline: Vec<[f32; 2]>,
}

pub fn pick(tiles: &mut Tiles, shown: &Shown, um: [f64; 2]) -> Option<Hover> {
    let p = um.map(|v| v as f32);
    let mut best: Option<(f32, Hover)> = None;
    for &key in &shown.cell_tiles {
        let Some(tile) = tiles.peek(key) else { continue };
        let Some(batch) = &tile.cells else { continue };
        for (i, w) in batch.start.windows(2).enumerate() {
            let pts = &batch.vertices[w[0] as usize..w[1] as usize];
            if let Some(area) = contains(pts, p)
                && best.as_ref().is_none_or(|b| area < b.0)
            {
                best = Some((area, Hover { cell: batch.first_cell + i as u64, outline: pts.to_vec() }));
            }
        }
    }
    best.map(|b| b.1)
}

/// 点在多边形内时返回面积。
fn contains(pts: &[[f32; 2]], p: [f32; 2]) -> Option<f32> {
    let (mut inside, mut area) = (false, 0.0);
    let mut a = *pts.last()?;
    for &b in pts {
        if (a[1] > p[1]) != (b[1] > p[1]) && p[0] < (b[0] - a[0]) * (p[1] - a[1]) / (b[1] - a[1]) + a[0] {
            inside = !inside;
        }
        area += (a[0] - p[0]) * (b[1] - p[1]) - (b[0] - p[0]) * (a[1] - p[1]);
        a = b;
    }
    inside.then_some(area.abs() / 2.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn zoom_keeps_the_point_under_the_cursor() {
        let rect = Rect::from_min_size(Pos2::new(200.0, 0.0), Vec2::new(800.0, 600.0));
        let mut c = Camera { center: [5000.0, 3000.0], scale: 2.0 };
        let at = Pos2::new(333.0, 77.0);
        let before = c.to_um(rect, at);
        c.zoom(rect, at, 3.7, [0.001, 1000.0]);
        let after = c.to_um(rect, at);
        assert!((before[0] - after[0]).abs() < 1e-9 && (before[1] - after[1]).abs() < 1e-9);
        let back = c.to_screen(rect, after);
        assert!((back - at).length() < 1e-2);
    }

    #[test]
    fn cover_is_clamped_to_the_raster() {
        assert_eq!(cover(&[[-50.0, 10.0], [1300.0, 600.0]], 512.0, [1200, 1200]), Some([0, 0, 3, 2]));
        assert_eq!(cover(&[[-50.0, 10.0], [-1.0, 600.0]], 512.0, [1200, 1200]), None);
    }

    #[test]
    fn contains_concave() {
        let u = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [6.0, 10.0], [6.0, 4.0], [4.0, 4.0], [4.0, 10.0], [0.0, 10.0]];
        assert!(contains(&u, [2.0, 8.0]).is_some_and(|a| (a - 88.0).abs() < 1e-3));
        assert!(contains(&u, [5.0, 8.0]).is_none());
    }
}
