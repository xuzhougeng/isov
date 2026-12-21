//! 视野、图层绘制和细胞拾取。

use std::collections::HashSet;

use eframe::egui::{Pos2, Rect, Vec2};
use eframe::wgpu;
use isov_core::{Affine, IsovFile, Segmentation, SpotShape, display};

use crate::gpu::{Command, Uniform};
use crate::tiles::{Column, DENSITY_TILE, IMAGE_TILE, Key, Paint, Source, Tiles};

/// 视野：画布中心对应的位置和缩放。
#[derive(Clone, Copy, Debug)]
pub struct Camera {
    pub center: [f64; 2],
    /// 每微米多少逻辑像素。
    pub scale: f64,
    /// 切片在屏幕上顺时针转过的角度，弧度。只影响显示，坐标始终是文件里的微米。
    pub angle: f64,
}

impl Camera {
    pub fn fit(origin: [f64; 2], size: [f64; 2], canvas: Vec2, angle: f64) -> Self {
        // 转过以后的外接矩形。
        let (s, c) = (angle.sin().abs(), angle.cos().abs());
        let [w, h] = [c * size[0] + s * size[1], s * size[0] + c * size[1]];
        let scale = (canvas.x as f64 / w).min(canvas.y as f64 / h) * 0.95;
        Self {
            center: [0, 1].map(|k| origin[k] + size[k] / 2.0),
            scale: if scale > 0.0 { scale } else { 1.0 },
            angle,
        }
    }

    /// 微米坐标系里的方向在屏幕上的方向，长度不变。
    fn turn(self, v: [f64; 2]) -> [f64; 2] {
        let (s, c) = self.angle.sin_cos();
        [c * v[0] - s * v[1], s * v[0] + c * v[1]]
    }

    fn turn_back(self, v: [f64; 2]) -> [f64; 2] {
        Self {
            angle: -self.angle,
            ..self
        }
        .turn(v)
    }

    pub fn to_um(self, rect: Rect, p: Pos2) -> [f64; 2] {
        let d = p - rect.center();
        let v = self.turn_back([d.x as f64 / self.scale, d.y as f64 / self.scale]);
        [self.center[0] + v[0], self.center[1] + v[1]]
    }

    pub fn to_screen(self, rect: Rect, um: [f64; 2]) -> Pos2 {
        let d = self.turn([0, 1].map(|k| (um[k] - self.center[k]) * self.scale));
        rect.center() + Vec2::new(d[0] as f32, d[1] as f32)
    }

    pub fn pan(&mut self, d: Vec2) {
        let v = self.turn_back([d.x as f64 / self.scale, d.y as f64 / self.scale]);
        self.center[0] -= v[0];
        self.center[1] -= v[1];
    }

    /// 以 `at` 为不动点缩放。
    pub fn zoom(&mut self, rect: Rect, at: Pos2, factor: f64, range: [f64; 2]) {
        self.around(rect, at, |c| c.scale = (c.scale * factor).clamp(range[0], range[1]));
    }

    /// 以 `at` 为不动点旋转，正值为顺时针。
    pub fn rotate(&mut self, rect: Rect, at: Pos2, by: f64) {
        self.around(rect, at, |c| c.angle += by);
    }

    fn around(&mut self, rect: Rect, at: Pos2, change: impl FnOnce(&mut Self)) {
        let before = self.to_um(rect, at);
        change(self);
        let after = self.to_um(rect, at);
        for k in 0..2 {
            self.center[k] += before[k] - after[k];
        }
    }
}

/// 一个颜色的基因图层：单个基因，或一组 marker。
pub struct GeneLayer {
    /// 标记组的名称；单个基因没有。
    pub name: Option<String>,
    /// 按用户写的顺序，不重复。
    pub genes: Vec<u32>,
    pub color: [u8; 3],
    pub visible: bool,
}

/// 按 metadata 给细胞着色。
pub struct CellColors {
    pub column: Column,
    pub visible: bool,
    /// 隐藏的分类。
    pub hidden: HashSet<usize>,
    /// 色表。读到数据后生成，隐藏的分类变化时清空重建。
    pub lut: Option<wgpu::BindGroup>,
}

pub struct Layers {
    pub genes: Vec<GeneLayer>,
    pub mark_scale: f32,
    pub density: bool,
    pub image: Option<u32>,
    pub image_opacity: f32,
    pub image_gain: f32,
    /// 叠加的第二套只画轮廓。填色与拾取始终使用主图层。
    pub overlay: Option<u32>,
    pub review: Option<crate::review::Review>,
    pub cells: Option<u32>,
    /// 每套边界各自的颜色；`None` 按背景明暗自动选黑或白。
    pub cell_colors: Vec<Option<[u8; 3]>>,
    pub contour: bool,
    pub contour_opacity: f32,
    /// 没有选 metadata 时，是否把细胞填成单色。
    pub mask: bool,
    /// 单色填充和 metadata 着色共用。
    pub mask_opacity: f32,
    /// 用 metadata 的颜色填充，代替单色。
    pub colors: Option<CellColors>,
}

impl Layers {
    /// 背景是不是浅色的彩色染色（H&E）。
    fn bright(&self, file: &IsovFile) -> bool {
        self.image.is_some_and(|i| display::bright(file.images[i as usize].channels, self.image_opacity))
    }

    /// “填充”的开关。选了 metadata 时管的是它的颜色，取消后单色填充仍是原来的状态。
    pub fn filled(&mut self) -> &mut bool {
        self.colors.as_mut().map_or(&mut self.mask, |c| &mut c.visible)
    }

    /// 一套细胞边界实际画成的颜色。
    pub fn cell_color(&self, layer: u32, file: &IsovFile) -> [u8; 3] {
        self.cell_colors[layer as usize].unwrap_or_else(|| {
            if self.overlay == Some(layer) {
                display::OVERLAY
            } else {
                display::cell_color(self.bright(file))
            }
        })
    }
}

fn rgba([r, g, b]: [u8; 3], opacity: f32) -> [f32; 4] {
    let [r, g, b] = [r, g, b].map(|c| c as f32 / 255.0);
    [r, g, b, opacity]
}

/// 画出来之后才知道的信息，供状态栏使用。
#[derive(Default)]
pub struct Shown {
    pub level: u32,
    pub cells_too_small: bool,
    cell_tiles: Vec<Key>,
    molecule_tiles: Vec<Key>,
    pub molecules_too_small: bool,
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
        let d = self.turn([0, 1].map(|k| um[k] - self.camera.center[k]));
        [0, 1].map(|k| d[k] + self.canvas[k] / 2.0)
    }

    /// 微米坐标系里的一段位移，换算成物理像素。
    fn turn(&self, um: [f64; 2]) -> [f64; 2] {
        self.camera.turn(um).map(|v| v * self.scale)
    }

    /// 可见范围（微米）：左、上、右、下。切片转过时是外接矩形。
    fn view(&self) -> [f64; 4] {
        let [w, h] = self.canvas.map(|v| v / 2.0 / self.scale);
        let (s, c) = (self.camera.angle.sin().abs(), self.camera.angle.cos().abs());
        let h = [c * w + s * h, s * w + c * h];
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
    fn raster(
        &mut self,
        source: Source,
        to_um: Affine,
        size: [u32; 2],
        levels: std::ops::Range<u32>,
        side: u32,
        color: [f32; 4],
        params: [f32; 4],
    ) {
        let Some(inv) = to_um.inverse() else { return };
        let m = to_um.0;
        let texel = (m[0] * m[4] - m[1] * m[3]).abs().sqrt() * self.scale;
        let n_levels = levels.end;
        let want = display::raster_level(texel, n_levels).max(levels.start);
        let v = self.view();
        let corners = [(v[0], v[1]), (v[2], v[1]), (v[0], v[3]), (v[2], v[3])].map(|(x, y)| inv.apply(x, y));
        let step = side as f64 * (1u64 << want) as f64;
        let Some([x0, y0, x1, y1]) = cover(&corners, step, size) else {
            return;
        };
        for (x, y) in near_first(x0, y0, x1, y1) {
            let key = Key {
                source,
                level: want,
                x,
                y,
            };
            // 还没读到时，用更粗一层里对应的那一小块顶上，画面不会出现空洞。
            let found = match self.tiles.get(key) {
                Some(t) => Some((t, 0)),
                None => (1..n_levels - want).find_map(|up| {
                    let k = Key {
                        source,
                        level: want + up,
                        x: x >> up,
                        y: y >> up,
                    };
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
            let mut u = self.uniform(
                o,
                [ex[0] - o[0], ex[1] - o[1]],
                [ey[0] - o[0], ey[1] - o[1]],
                color,
                params,
            );
            let f = (1u64 << up) as f64;
            let part = |i: u32, len: f64, total: u32| {
                let a = ((i % (1 << up)) * side) as f64 / f;
                [(a / total as f64) as f32, ((a + len / f) / total as f64) as f32]
            };
            let (us, vs) = (part(x, w, tile.size[0]), part(y, h, tile.size[1]));
            u.uv = [us[0], vs[0], us[1], vs[1]];
            self.out.push(Command {
                shape,
                uniform: u,
                lut: None,
            });
        }
    }

    fn genes(&mut self, genes: &[u32], color: [u8; 3], level: u32, mark_scale: f32) {
        let Some((id, set)) = self.tiles.genes(genes) else {
            return;
        };
        let (g, size) = (
            self.tiles.file().geometry,
            [self.tiles.file().width, self.tiles.file().height],
        );
        let top = self.tiles.file().top_level();
        let node_units = |l: u32| g.tile_size as f64 * (1u64 << l) as f64;
        let v = self.view();
        // 标记可能伸出所在的格子，向外多取一点。
        let pad = display::mark_um(&g, level);
        let corners = [[v[0] - pad, v[1] - pad], [v[2] + pad, v[3] + pad]]
            .map(|p| [0, 1].map(|k| (p[k] - g.origin_um[k]) / g.unit_um));
        let Some([x0, y0, x1, y1]) = cover(&corners, node_units(level), size) else {
            return;
        };
        for (x, y) in near_first(x0, y0, x1, y1) {
            if set.records_in(level, x, y) == 0 {
                continue;
            }
            let source = Source::Genes(id);
            let found = match self.tiles.get(Key { source, level, x, y }) {
                Some(t) => Some((t, level)),
                None => (level + 1..=top).find_map(|l| {
                    let up = l - level;
                    self.tiles
                        .peek(Key {
                            source,
                            level: l,
                            x: x >> up,
                            y: y >> up,
                        })
                        .map(|t| (t, l))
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
            let bin = g.unit_um * (1u64 << l) as f64;
            let ppp = self.scale / self.camera.scale;
            let least = display::MIN_MARK_PX * ppp;
            let radius = (display::mark_um(&g, l) * self.scale / 2.0).max(least) * mark_scale as f64;
            let round = g.spot_shape != SpotShape::Square || radius <= least * 1.01;
            let params = [radius as f32, display::full_scale(&set, l), round as u32 as f32, 0.0];
            let mut u = self.uniform(
                o,
                self.turn([bin, 0.0]),
                self.turn([0.0, bin]),
                rgba(color, 1.0),
                params,
            );
            // 用粗一层代替时只画这个节点范围内的格子，不与旁边已经读好的重叠。
            let side = g.tile_size as f32 / (1u64 << up) as f32;
            let [cx, cy] = [x, y].map(|v| (v % (1 << up)) as f32 * side);
            u.uv = [cx, cy, cx + side, cy + side];
            self.out.push(Command {
                shape,
                uniform: u,
                lut: None,
            });
        }
    }

    fn molecules(&mut self, mode: crate::review::Review, mark_scale: f32, shown: &mut Shown) {
        let file = self.tiles.file();
        let Some(index) = &file.transcripts else { return };
        let g = file.geometry;
        let v = self.view();
        let side = g.tile_size as f64 * g.unit_um;
        let radius = 1.45 * mark_scale as f64;
        let pad = radius / self.camera.scale;
        let corners = [[v[0] - pad, v[1] - pad], [v[2] + pad, v[3] + pad]]
            .map(|p| [0, 1].map(|k| (p[k] - g.origin_um[k]) / g.unit_um));
        let Some([x0, y0, x1, y1]) = cover(&corners, g.tile_size as f64, [file.width, file.height]) else {
            return;
        };
        // Never upload an entire slide of individual molecules.
        if self.camera.scale < 4.0 || (x1 - x0) as u64 * (y1 - y0) as u64 > 128 {
            shown.molecules_too_small = true;
            return;
        }
        let quality = index.columns[mode.column].eq_ignore_ascii_case("qv");
        let lut = self.tiles.gpu().review_lut(quality).clone();
        for (x, y) in near_first(x0, y0, x1, y1) {
            let key = Key {
                source: Source::Transcripts(mode),
                level: 0,
                x,
                y,
            };
            let Some(tile) = self.tiles.get(key) else { continue };
            let Some(shape) = tile.shape.clone() else { continue };
            shown.molecule_tiles.push(key);
            let origin = [0, 1].map(|i| g.origin_um[i] + [x, y][i] as f64 * side);
            let params = [(radius * self.scale / self.camera.scale) as f32, 0.0, 0.0, 0.0];
            let uniform = self.uniform(
                self.px(origin),
                self.turn([1., 0.]),
                self.turn([0., 1.]),
                [1.; 4],
                params,
            );
            self.out.push(Command {
                shape,
                uniform,
                lut: Some(lut.clone()),
            });
        }
    }

    /// 视野里的细胞瓦片：层级、坐标、左上角（微米）。
    fn cell_tiles(&self, seg: &Segmentation) -> Vec<(u32, u32, u32, [f64; 2])> {
        // 选一个让节点在屏幕上大小适中的层级，瓦片数和每块的细胞数都不会太多。
        let level = ((400.0 / (seg.tile_um * self.camera.scale)).log2().round().max(0.0) as u32).min(16);
        let v = self.view();
        seg.tile_range(level, 1, v[1], v[3])
            .flat_map(|y| {
                seg.tile_range(level, 0, v[0], v[2])
                    .map(move |x| (level, x, y, seg.tile_corner(level, x, y)))
            })
            .collect()
    }

    /// 细胞轮廓。只填充时不画线，但仍要读取边界，指针才能指到细胞。
    fn cells(&mut self, layer: u32, line: Option<[f32; 4]>, shown: &mut Shown) {
        let Some(seg) = self.tiles.segmentation(layer) else {
            return;
        };
        if seg.median_diameter_um * self.camera.scale < display::MIN_CELL_PX {
            shown.cells_too_small |= line.is_some();
            return;
        }
        let half = (0.6 * self.scale / self.camera.scale) as f32;
        for (level, x, y, corner) in self.cell_tiles(&seg) {
            let key = Key {
                source: Source::Cells(layer),
                level,
                x,
                y,
            };
            let Some(tile) = self.tiles.get(key) else { continue };
            let Some(shape) = tile.shape.clone() else { continue };
            shown.cell_tiles.push(key);
            let Some(color) = line else { continue };
            let u = self.uniform(
                self.px(corner),
                self.turn([1.0, 0.0]),
                self.turn([0.0, 1.0]),
                color,
                [half, 0.0, 0.0, 0.0],
            );
            self.out.push(Command {
                shape,
                uniform: u,
                lut: None,
            });
        }
    }

    /// 填满细胞内部。细胞太小时每个画成一个圆点，看全片也能看到分布。
    fn fill(&mut self, paint: Paint, lut: &wgpu::BindGroup, color: [f32; 4]) {
        let Some(seg) = self.tiles.segmentation(paint.layer()) else {
            return;
        };
        let size = seg.median_diameter_um * self.camera.scale;
        let ppp = self.scale / self.camera.scale;
        let (tiles, radius) = if size < display::MIN_CELL_PX {
            (
                vec![(Source::Dots(paint), 0, 0, 0, [0.0; 2])],
                (size / 2.0).max(display::MIN_CELL_DOT_PX) * ppp,
            )
        } else {
            (
                self.cell_tiles(&seg)
                    .into_iter()
                    .map(|(l, x, y, o)| (Source::Fill(paint), l, x, y, o))
                    .collect(),
                0.0,
            )
        };
        for (source, level, x, y, corner) in tiles {
            let Some(tile) = self.tiles.get(Key { source, level, x, y }) else {
                continue;
            };
            let Some(shape) = tile.shape.clone() else { continue };
            let u = self.uniform(
                self.px(corner),
                self.turn([1.0, 0.0]),
                self.turn([0.0, 1.0]),
                color,
                [radius as f32, 0.0, 0.0, 0.0],
            );
            self.out.push(Command {
                shape,
                uniform: u,
                lut: Some(lut.clone()),
            });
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

/// 生成一帧的绘制命令。自下而上：染色、总表达、细胞填充、细胞轮廓、基因。
pub fn paint(
    camera: Camera,
    rect: Rect,
    ppp: f32,
    layers: &Layers,
    show_cells: bool,
    tiles: &mut Tiles,
) -> (Vec<Command>, Shown) {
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
    let file = p.tiles.file();
    let bright = layers.bright(file);
    let g = file.geometry;
    if layers.density {
        let base = file.density_base;
        let size = [file.width.div_ceil(1 << base), file.height.div_ceil(1 << base)];
        let n = file.density_levels;
        let to_um = Affine::scale_offset(g.unit_um * (1u64 << base) as f64, g.origin_um);
        let finest = display::density_floor(&g, to_um.0[0], n);
        let color = if bright {
            [0.1, 0.2, 0.6, 0.6]
        } else {
            [0.45, 0.6, 0.9, 0.7]
        };
        p.raster(
            Source::Density,
            to_um,
            size,
            finest..n,
            DENSITY_TILE,
            color,
            [2.0, 1.0, 0.0, 0.0],
        );
    }
    shown.level = display::expression_level(&g, camera.scale, p.tiles.file().top_level());
    if let Some(layer) = layers.cells.filter(|_| show_cells) {
        let color = layers.cell_color(layer, p.tiles.file());
        let filled = layers.colors.as_ref().map_or(layers.mask, |c| c.visible);
        match &layers.colors {
            _ if !filled => {}
            Some(c) => {
                if p.tiles.coloring(c.column).is_some()
                    && let Some(lut) = &c.lut
                {
                    p.fill(Paint::By(c.column), lut, rgba([255; 3], layers.mask_opacity));
                }
            }
            None => {
                let white = p.tiles.gpu().white();
                p.fill(Paint::Solid(layer), &white, rgba(color, layers.mask_opacity));
            }
        }
        if layers.contour || filled {
            p.cells(
                layer,
                layers.contour.then(|| rgba(color, layers.contour_opacity)),
                &mut shown,
            );
        }
    }
    if let Some(layer) = layers.overlay.filter(|_| show_cells && layers.contour) {
        let color = layers.cell_color(layer, p.tiles.file());
        let mut outline = Shown::default();
        p.cells(layer, Some(rgba(color, layers.contour_opacity)), &mut outline);
        shown.cells_too_small |= outline.cells_too_small;
    }
    if let Some(mode) = layers.review {
        p.molecules(mode, layers.mark_scale, &mut shown);
    }
    for l in layers.genes.iter().filter(|l| l.visible) {
        p.genes(&l.genes, l.color, shown.level, layers.mark_scale);
    }
    (p.out, shown)
}

/// Report the nearest original molecule, independently of polygon membership.
pub fn molecule_at(tiles: &mut Tiles, shown: &Shown, um: [f64; 2], radius: f64) -> Option<String> {
    let mut best = radius * radius;
    let mut hit = None;
    let (file_origin, side) = {
        let file = tiles.file();
        (file.geometry.origin_um, file.geometry.tile_size as f64 * file.geometry.unit_um)
    };
    for &key in &shown.molecule_tiles {
        let Some(tile) = tiles.peek(key) else { continue };
        let Some(t) = &tile.molecules else { continue };
        let origin = [
            file_origin[0] + key.x as f64 * side,
            file_origin[1] + key.y as f64 * side,
        ];
        t.for_each_nearby(origin, side, um, radius, |i| {
            let d = (t.x[i] - um[0]).powi(2) + (t.y[i] - um[1]).powi(2);
            if d <= best {
                best = d;
                hit = Some((tile.clone(), i));
            }
        });
    }
    let (tile, i) = hit?;
    let t = tile.molecules.as_ref()?;
    let file = tiles.file();
    let mut lines = vec![file.genes[t.genes[i] as usize].name.clone()];
    for (j, name) in file.transcripts.as_ref()?.columns.iter().enumerate() {
        let value = t.field(i, j);
        lines.push(format!("{name}   {}", if value.is_empty() { "—" } else { value }));
    }
    Some(lines.join("\n"))
}

/// 指针下的细胞。重叠时取最小的一个。
pub struct Hover {
    pub layer: u32,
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
                let Source::Cells(layer) = key.source else { continue };
                best = Some((
                    area,
                    Hover {
                        layer,
                        cell: batch.first_cell + i as u64,
                        outline: pts.to_vec(),
                    },
                ));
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
        let mut c = Camera {
            center: [5000.0, 3000.0],
            scale: 2.0,
            angle: 0.7,
        };
        let at = Pos2::new(333.0, 77.0);
        let before = c.to_um(rect, at);
        c.zoom(rect, at, 3.7, [0.001, 1000.0]);
        let after = c.to_um(rect, at);
        assert!((before[0] - after[0]).abs() < 1e-9 && (before[1] - after[1]).abs() < 1e-9);
        let back = c.to_screen(rect, after);
        assert!((back - at).length() < 1e-2);
    }

    #[test]
    fn rotation_is_clockwise_around_the_cursor() {
        let rect = Rect::from_min_size(Pos2::new(200.0, 0.0), Vec2::new(800.0, 600.0));
        let mut c = Camera {
            center: [50.0, 30.0],
            scale: 2.0,
            angle: 0.0,
        };
        let quarter = std::f64::consts::FRAC_PI_2;
        // 右边的点顺时针转 90° 后到下面。
        let p = Camera { angle: quarter, ..c }.to_screen(rect, [60.0, 30.0]);
        assert!((p - (rect.center() + Vec2::new(0.0, 20.0))).length() < 1e-3);
        let at = Pos2::new(333.0, 77.0);
        let before = c.to_um(rect, at);
        c.rotate(rect, at, 1.1);
        assert!((c.to_screen(rect, before) - at).length() < 1e-2);
        // 拖动时内容跟着指针走，与角度无关。
        c.pan(Vec2::new(40.0, -25.0));
        assert!((c.to_screen(rect, before) - (at + Vec2::new(40.0, -25.0))).length() < 1e-2);
        // 转过 90° 后宽高互换，全片仍然放得下。
        let fit = Camera::fit([0.0; 2], [400.0, 100.0], Vec2::new(800.0, 600.0), quarter);
        assert!((fit.scale - 600.0 / 400.0 * 0.95).abs() < 1e-9);
    }

    #[test]
    fn cover_is_clamped_to_the_raster() {
        assert_eq!(
            cover(&[[-50.0, 10.0], [1300.0, 600.0]], 512.0, [1200, 1200]),
            Some([0, 0, 3, 2])
        );
        assert_eq!(cover(&[[-50.0, 10.0], [-1.0, 600.0]], 512.0, [1200, 1200]), None);
    }

    #[test]
    fn contains_concave() {
        let u = [
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 10.0],
            [6.0, 10.0],
            [6.0, 4.0],
            [4.0, 4.0],
            [4.0, 10.0],
            [0.0, 10.0],
        ];
        assert!(contains(&u, [2.0, 8.0]).is_some_and(|a| (a - 88.0).abs() < 1e-3));
        assert!(contains(&u, [5.0, 8.0]).is_none());
    }
}
