//! 主界面：左侧图层面板，右侧画布。

use std::path::{Path, PathBuf};
use std::sync::Arc;

use anyhow::{Context, Result};
use eframe::egui::{self, Color32, CornerRadius, FontId, Key, Pos2, Rect, RichText, Sense, Stroke, Vec2};
use eframe::egui_wgpu;
use isov_core::lang::tr;
use isov_core::markers::{split_genes, split_set};
use isov_core::metadata::Legend;
use isov_core::view::{self, View};
use isov_core::{Capture, IsovFile, Problem, SpotShape, display};

use crate::Start;
use crate::canvas::{self, Camera, CellColors, GeneLayer, Hover, Layers, Shown};
use crate::gpu::Gpu;
use crate::import::{Dialog, Outcome, primary};
use crate::language;
use crate::tiles::{Column, Tiles};

pub const ACCENT: Color32 = Color32::from_rgb(0x1F, 0x5F, 0xBF);
const BACKGROUND: Color32 = Color32::from_rgb(display::BACKGROUND[0], display::BACKGROUND[1], display::BACKGROUND[2]);

struct Session {
    tiles: Tiles,
    layers: Layers,
    camera: Option<Camera>,
    /// 切片转过的角度，度，顺时针，-180 到 180。
    angle: f64,
    editor: Option<Editor>,
    query: String,
    unknown: Vec<String>,
    next_color: usize,
    hover: Option<(Hover, String)>,
    /// 打开后要去的位置和视野高度。
    goto: Option<([f64; 2], f64)>,
    /// 上一帧画布的宽和高，微米，保存视野时用。
    view_size_um: [f64; 2],
    /// 上次保存视野的结果：文件名，或出错的原因。
    view_saved: Option<Result<String, String>>,
}

/// 正在新建或修改的标记组。
struct Editor {
    /// 修改已有的图层；`None` 是新建。
    layer: Option<usize>,
    name: String,
    genes: String,
    error: Option<String>,
}

/// 左侧面板的宽度。
const PANEL: f32 = 272.0;

pub struct App {
    gpu: Arc<Gpu>,
    session: Option<Session>,
    dialog: Option<Dialog>,
    /// 标题、说明。
    message: Option<(String, String)>,
    screenshot: Option<Screenshot>,
    bench: Option<Bench>,
}

/// 自动化测试用：画面稳定后保存截图并退出，同时报告耗时。
struct Screenshot {
    path: PathBuf,
    started: std::time::Instant,
    quiet_frames: u32,
    requested: bool,
}

/// 性能测量用：画面稳定后自动平移、缩放，记录每一帧的间隔，打印 JSON 后退出。
/// 走过的区域都是第一次看，所以包含读盘、解压和上传显存。
struct Bench {
    script: std::collections::VecDeque<(&'static str, Camera)>,
    /// 当前阶段的起点。
    started: Option<std::time::Instant>,
    last: std::time::Instant,
    /// 每帧的间隔（毫秒），以及当时是否还有没读完的瓦片。
    frames: Vec<(f64, bool)>,
    whole: Option<Camera>,
    /// 画布大小，物理像素。
    canvas: [u32; 2],
}

impl Bench {
    const SECONDS: f64 = 6.0;

    fn new() -> Self {
        Self {
            script: Default::default(),
            started: None,
            last: std::time::Instant::now(),
            frames: Vec::new(),
            whole: None,
            canvas: [0; 2],
        }
    }

    /// 绘制前调用，移动视野。返回是否已经全部测完。
    fn step(&mut self, s: &mut Session) -> bool {
        let Some(now) = s.camera else { return false };
        if self.whole.is_none() {
            if !s.tiles.idle() {
                return false;
            }
            self.whole = Some(now);
            let at = |um_per_px: f64| Camera {
                scale: 1.0 / um_per_px,
                ..now
            };
            self.script = [
                ("pan_whole", now),
                ("pan_1um_per_px", at(1.0)),
                ("pan_0.1um_per_px", at(0.1)),
                ("zoom", now),
            ]
            .into();
        }
        let Some(&(name, from)) = self.script.front() else {
            return true;
        };
        let time = std::time::Instant::now();
        let Some(started) = self.started else {
            // 先跳到起点，读完那里的数据再开始计时。
            s.camera = Some(from);
            if self.frames.len() > 3 && s.tiles.idle() {
                (self.started, self.last) = (Some(time), time);
                self.frames.clear();
            } else {
                self.frames.push((0.0, false));
            }
            return false;
        };
        self.frames
            .push(((time - self.last).as_secs_f64() * 1000.0, !s.tiles.idle()));
        self.last = time;
        let t = (time - started).as_secs_f64();
        if t >= Self::SECONDS {
            self.report(name);
            self.frames.clear();
            self.started = None;
            self.script.pop_front();
            return self.script.is_empty();
        }
        s.camera = Some(if name == "zoom" {
            // 全片与 0.1 µm/像素之间往返一次。
            let k = (1.0 - (t / Self::SECONDS * std::f64::consts::TAU).cos()) / 2.0;
            Camera {
                scale: from.scale * (10.0 / from.scale).powf(k),
                ..from
            }
        } else {
            // 每秒移动 800 个逻辑像素，走圆弧，始终留在组织内。
            let r = 1200.0 / from.scale;
            let a = t * 800.0 / 1200.0;
            Camera {
                center: [from.center[0] + r * a.sin(), from.center[1] + r * (1.0 - a.cos())],
                ..from
            }
        });
        false
    }

    fn report(&self, name: &str) {
        let mut ms: Vec<f64> = self.frames.iter().map(|f| f.0).collect();
        let total: f64 = ms.iter().sum();
        ms.sort_by(f64::total_cmp);
        let q = |p: f64| ms[((ms.len() - 1) as f64 * p) as usize];
        let waiting = self.frames.iter().filter(|f| f.1).count();
        println!(
            "{{\"phase\":\"{name}\",\"canvas_px\":[{},{}],\"frames\":{},\"fps\":{:.1},\"median_ms\":{:.2},\"p99_ms\":{:.2},\"max_ms\":{:.2},\"dropped\":{},\"loading_fraction\":{:.3}}}",
            self.canvas[0],
            self.canvas[1],
            ms.len(),
            ms.len() as f64 * 1000.0 / total,
            q(0.5),
            q(0.99),
            q(1.0),
            // 60 Hz 下错过一次刷新。
            ms.iter().filter(|m| **m > 25.0).count(),
            waiting as f64 / ms.len() as f64,
        );
    }
}

fn fonts(ctx: &egui::Context) {
    let candidates = [
        "/System/Library/Fonts/Hiragino Sans GB.ttc",
        "/System/Library/Fonts/STHeiti Light.ttc",
        "C:/Windows/Fonts/msyh.ttc",
        "C:/Windows/Fonts/simhei.ttf",
        "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc",
        "/usr/share/fonts/noto-cjk/NotoSansCJK-Regular.ttc",
    ];
    let Some(bytes) = candidates.iter().find_map(|p| std::fs::read(p).ok()) else {
        return;
    };
    let mut fonts = egui::FontDefinitions::default();
    fonts
        .font_data
        .insert("cjk".into(), Arc::new(egui::FontData::from_owned(bytes)));
    // 中英文用同一个字体，基线才对得齐。这些字体没有 U+00B5，界面里的微米写作希腊字母 μ。
    for family in [egui::FontFamily::Proportional, egui::FontFamily::Monospace] {
        fonts.families.entry(family).or_default().insert(0, "cjk".into());
    }
    ctx.set_fonts(fonts);
}

fn style(ctx: &egui::Context) {
    ctx.set_theme(egui::Theme::Light);
    ctx.all_styles_mut(|s| {
        s.spacing.item_spacing = Vec2::new(8.0, 7.0);
        s.spacing.button_padding = Vec2::new(10.0, 4.0);
        s.spacing.slider_width = 130.0;
        s.visuals.panel_fill = Color32::from_rgb(0xF7, 0xF8, 0xFA);
        s.visuals.window_fill = Color32::WHITE;
        s.visuals.selection.bg_fill = ACCENT.gamma_multiply(0.25);
        s.visuals.selection.stroke = Stroke::new(1.0, ACCENT);
        s.visuals.slider_trailing_fill = true;
        s.visuals.text_edit_bg_color = Some(Color32::WHITE);
        s.visuals.widgets.inactive.bg_stroke = Stroke::new(1.0, Color32::from_rgb(0xC9, 0xD0, 0xD9));
        s.visuals.widgets.inactive.weak_bg_fill = Color32::WHITE;
        s.visuals.widgets.noninteractive.fg_stroke.color = Color32::from_rgb(0x24, 0x2A, 0x33);
        s.visuals.weak_text_color = Some(Color32::from_rgb(0x5B, 0x65, 0x73));
        s.visuals.error_fg_color = Color32::from_rgb(0xB4, 0x23, 0x18);
        for w in [
            &mut s.visuals.widgets.inactive,
            &mut s.visuals.widgets.hovered,
            &mut s.visuals.widgets.active,
        ] {
            w.corner_radius = CornerRadius::same(5);
        }
    });
}

impl App {
    pub fn new(cc: &eframe::CreationContext, start: Start) -> Result<Self> {
        fonts(&cc.egui_ctx);
        style(&cc.egui_ctx);
        let state = cc.wgpu_render_state.as_ref().context("wgpu")?;
        let mut app = Self {
            gpu: Arc::new(Gpu::new(state)),
            session: None,
            dialog: None,
            message: None,
            screenshot: std::env::var_os("ISOV_SCREENSHOT").map(|p| Screenshot {
                path: p.into(),
                started: std::time::Instant::now(),
                quiet_frames: 0,
                requested: false,
            }),
            bench: std::env::var_os("ISOV_FPS").map(|_| Bench::new()),
        };
        if let Some(path) = &start.file {
            app.open(path, &cc.egui_ctx);
            if let Some(s) = &mut app.session {
                let mut unknown = Vec::new();
                for (i, text) in start.genes.iter().chain(&start.markers).enumerate() {
                    let layer = s.add_genes(text);
                    if let (Some(l), Some(c)) = (layer, start.colors.get(i)) {
                        s.layers.genes[l].color = *c;
                    }
                    unknown.append(&mut s.unknown);
                }
                s.unknown = unknown;
                if let Some(d) = start.rotate {
                    s.angle = wrap_degrees(d);
                }
                if let Some(name) = &start.cells {
                    let names = &s.tiles.file().segmentations;
                    match names.iter().position(|n| n == name) {
                        Some(i) => s.show_cells(Some(i as u32)),
                        None => {
                            let title = tr("没有这套细胞边界", "No such cell boundaries");
                            app.message = Some((format!("{title}: {name}"), names.join(", ")));
                        }
                    }
                }
                if let Some(name) = &start.overlay {
                    let names = &s.tiles.file().segmentations;
                    s.layers.overlay = names
                        .iter()
                        .position(|n| n == name)
                        .map(|i| i as u32)
                        .filter(|&i| Some(i) != s.layers.cells);
                    if s.layers.overlay.is_none() {
                        app.message = Some((
                            tr("请选择另一套边界", "Choose a different overlay").into(),
                            names.join(", "),
                        ));
                    }
                }
                if let Some(name) = &start.transcript_color {
                    let cols = s
                        .tiles
                        .file()
                        .transcripts
                        .as_ref()
                        .map_or(&[][..], |t| t.columns.as_slice());
                    s.layers.review = crate::review::Review::resolve(
                        cols,
                        name,
                        start.compare_assignment.as_deref(),
                        start.shared_cell_ids,
                    );
                    if s.layers.review.is_none() {
                        app.message = Some((
                            tr(
                                "转录本列不可用或无法比较",
                                "Unavailable or incompatible transcript columns",
                            )
                            .into(),
                            cols.iter().skip(1).cloned().collect::<Vec<_>>().join(", "),
                        ));
                    }
                }
                if let Some([contour, mask]) = start.cells_style {
                    (s.layers.contour, s.layers.mask) = (contour, mask);
                }
                if let (Some(layer), Some(c)) = (s.layers.cells, start.cells_color) {
                    s.layers.cell_colors[layer as usize] = Some(c);
                }
                if let Some(name) = &start.color_by {
                    let layer = s.layers.cells.unwrap_or(0);
                    let columns = if s.layers.cells.is_some() {
                        s.tiles.columns(layer)
                    } else {
                        &[]
                    };
                    match columns.iter().position(|c| c.eq_ignore_ascii_case(name)) {
                        Some(i) => s.color_by(Some(Column {
                            layer,
                            index: i as u32,
                            flipped: false,
                        })),
                        None => {
                            let title = tr("没有这一列 metadata", "No such metadata column");
                            app.message = Some((format!("{title}: {name}"), columns.join(", ")));
                        }
                    }
                }
                if let Some(c) = start.center {
                    s.goto = Some((c, start.size.or(s.goto.map(|g| g.1)).unwrap_or(100.0)));
                }
            }
        }
        Ok(app)
    }

    /// 打开 iSOV 文件或保存的视野；如果是平台原始数据，转到导入。
    fn open(&mut self, path: &Path, ctx: &egui::Context) {
        if path.extension().is_some_and(|e| e.eq_ignore_ascii_case("json")) {
            match View::read(path) {
                Ok(Some(v)) => return self.open_view(path, &v, ctx),
                Ok(None) => {}
                Err(e) => {
                    let hint = e.downcast_ref::<Problem>().map_or("", |p| &p.hint);
                    let title = tr("打不开这个视野", "Cannot open this view");
                    self.message = Some((title.into(), format!("{e:#}\n{hint}")));
                    return;
                }
            }
        }
        let opened = IsovFile::open(path).and_then(|f| Session::new(f, self.gpu.clone(), ctx));
        match opened {
            Ok(s) => {
                let name = path.file_name().unwrap_or_default().to_string_lossy().into_owned();
                ctx.send_viewport_cmd(egui::ViewportCommand::Title(name));
                (self.session, self.message) = (Some(s), None);
            }
            Err(e) if e.downcast_ref::<Problem>().is_some_and(|p| p.code == "not_isov") => {
                self.dialog = Some(Dialog::new(Some(path.to_owned())));
            }
            Err(e) => self.message = Some((tr("打不开这个文件", "Cannot open this file").into(), format!("{e:#}"))),
        }
    }

    fn open_view(&mut self, path: &Path, v: &View, ctx: &egui::Context) {
        // 数据文件挪走了也没关系：放在视野旁边，或者现在正开着，都能对上。
        let current = self.session.as_ref().map(|s| s.tiles.file().path().to_owned());
        let current = current.filter(|p| p.file_name().is_some_and(|n| *n == *v.file_name()));
        let Some(file) = v.locate(path).or(current) else {
            let title = tr("找不到这个视野的数据文件", "The data file of this view is missing");
            let hint = tr(
                "把数据文件放到视野文件旁边，或先打开数据文件，再打开这个视野。",
                "Put the data file next to the view, or open the data file first and then the view.",
            );
            self.message = Some((title.into(), format!("{}\n\n{hint}", v.file.display())));
            return;
        };
        // 重新打开，没有记在视野里的设置都回到默认，看到的才和保存时一样。
        let old = self.session.take();
        self.open(&file, ctx);
        let Some(s) = &mut self.session else {
            self.session = old;
            return;
        };
        let problems = s.apply(v);
        if !problems.is_empty() {
            let title = tr("视野没有完全恢复", "The view was only partly restored");
            self.message = Some((title.into(), problems.join("\n")));
        }
    }

    fn pick_file(&mut self, ctx: &egui::Context) {
        if let Some(p) = rfd::FileDialog::new().add_filter("iSOV", &["isov", "json"]).pick_file() {
            self.open(&p, ctx);
        }
    }

    fn dialogs(&mut self, ctx: &egui::Context) {
        if let Some(d) = &mut self.dialog {
            match d.show(ctx) {
                Outcome::Open => {}
                Outcome::Close => self.dialog = None,
                Outcome::Done(path, notes) => {
                    self.dialog = None;
                    // 追加图层后重新打开，但保留当前的视野和基因。
                    let keep = self.session.take().filter(|s| s.tiles.file().path() == path);
                    self.open(&path, ctx);
                    if let (Some(old), Some(new)) = (keep, &mut self.session) {
                        new.camera = old.camera;
                        new.next_color = old.next_color;
                        new.layers.genes = old.layers.genes;
                        new.layers.review = old.layers.review;
                        new.layers.mark_scale = old.layers.mark_scale;
                        new.angle = old.angle;
                        (new.layers.contour, new.layers.contour_opacity) =
                            (old.layers.contour, old.layers.contour_opacity);
                        (new.layers.mask, new.layers.mask_opacity) = (old.layers.mask, old.layers.mask_opacity);
                        let before = &old.tiles.file().segmentations;
                        let mut added = None;
                        for (i, name) in new.tiles.file().segmentations.iter().enumerate() {
                            match before.iter().position(|n| n == name) {
                                Some(o) => {
                                    new.layers.cell_colors[i] = old.layers.cell_colors[o];
                                    if old.layers.overlay == Some(o as u32) {
                                        new.layers.overlay = Some(i as u32);
                                    }
                                    if old.layers.cells == Some(o as u32) {
                                        new.layers.cells = Some(i as u32);
                                    }
                                }
                                None => added = added.or(Some(i as u32)),
                            }
                        }
                        // 刚添加的边界直接显示；只加了染色图或 metadata 时，仍然看原来那个。
                        new.layers.cells = match (added, old.layers.cells) {
                            (None, None) => None,
                            (None, _) => new.layers.cells,
                            _ => added,
                        };
                    }
                    if !notes.is_empty() {
                        self.message = Some((tr("导入完成", "Import finished").into(), notes.join("\n")));
                    }
                }
            }
        }
        if let Some((title, text)) = &self.message {
            let mut close = false;
            let frame = egui::Frame::popup(&ctx.style_of(egui::Theme::Light)).inner_margin(20);
            let modal = egui::Modal::new("message".into()).frame(frame).show(ctx, |ui| {
                ui.set_width(420.0);
                ui.heading(title);
                ui.add_space(6.0);
                ui.label(text);
                ui.add_space(10.0);
                close = ui.add(primary(tr("好", "OK"))).clicked();
            });
            if close || modal.should_close() {
                self.message = None;
            }
        }
    }

    fn take_screenshot(&mut self, ctx: &egui::Context) {
        let Some(shot) = &mut self.screenshot else { return };
        ctx.request_repaint();
        let idle = self
            .session
            .as_ref()
            .is_none_or(|s| s.camera.is_some() && s.tiles.idle());
        shot.quiet_frames = if idle { shot.quiet_frames + 1 } else { 0 };
        if shot.quiet_frames == 1 {
            eprintln!("{{\"settled_ms\":{}}}", shot.started.elapsed().as_millis());
        }
        if shot.quiet_frames > 8 && !shot.requested {
            shot.requested = true;
            ctx.send_viewport_cmd(egui::ViewportCommand::Screenshot(Default::default()));
        }
        let image = ctx.input(|i| {
            i.events.iter().find_map(|e| match e {
                egui::Event::Screenshot { image, .. } => Some(image.clone()),
                _ => None,
            })
        });
        if let Some(image) = image {
            let mut out = format!("P6\n{} {}\n255\n", image.size[0], image.size[1]).into_bytes();
            out.extend(image.pixels.iter().flat_map(|p| [p.r(), p.g(), p.b()]));
            if let Err(e) = std::fs::write(&shot.path, out) {
                eprintln!("{e}");
            }
            ctx.send_viewport_cmd(egui::ViewportCommand::Close);
        }
    }
}

impl eframe::App for App {
    fn ui(&mut self, ui: &mut egui::Ui, _: &mut eframe::Frame) {
        let ctx = ui.ctx().clone();
        if let Some(path) = ctx.input(|i| i.raw.dropped_files.iter().find_map(|f| f.path.clone()))
            && self.dialog.as_ref().is_none_or(Dialog::accepts_input)
        {
            self.dialog = None;
            self.open(&path, &ctx);
        }
        let (mut open, mut import, mut add) = (false, false, false);
        if let Some(s) = &mut self.session {
            // 在 begin_frame 之前：此时 idle 说的是上一帧画出来时是否完整。
            if let Some(b) = &mut self.bench {
                ctx.request_repaint();
                let size = (ctx.content_rect().size() - Vec2::new(PANEL, 0.0)) * ctx.pixels_per_point();
                b.canvas = [size.x as u32, size.y as u32];
                if b.step(s) {
                    ctx.send_viewport_cmd(egui::ViewportCommand::Close);
                    self.bench = None;
                }
            }
            s.tiles.begin_frame();
            let panel = egui::Panel::left("layers").resizable(false).exact_size(PANEL);
            panel
                .frame(egui::Frame::side_top_panel(ui.style()).inner_margin(14))
                .show(ui, |ui| {
                    ui.horizontal(|ui| {
                        open = ui.button(tr("打开…", "Open…")).clicked();
                        import = ui.button(tr("导入数据…", "Import…")).clicked();
                        language::switch(ui);
                    });
                    ui.add_space(4.0);
                    egui::ScrollArea::vertical().show(ui, |ui| add = s.panel(ui));
                });
            egui::CentralPanel::default()
                .frame(egui::Frame::new().fill(BACKGROUND))
                .show(ui, |ui| s.canvas(ui, &self.gpu));
            s.tiles.end_frame();
            s.edit_markers(&ctx);
            if let Some(e) = s.tiles.error.take() {
                self.message = Some((tr("读取数据出错", "Failed to read the data").into(), e));
            }
        } else {
            egui::CentralPanel::default().show(ui, |ui| {
                ui.horizontal(language::switch);
                ui.vertical_centered(|ui| {
                    ui.add_space(ui.available_height() * 0.32);
                    ui.label(RichText::new(tr("检查细胞分割", "Check cell segmentation")).size(26.0));
                    ui.add_space(6.0);
                    ui.weak(tr(
                        "拖入一个样本文件夹，自动识别表达、染色图和细胞边界。也可直接打开 .isov 文件。",
                        "Drop a sample folder to find expression, stains and cell boundaries, or open an .isov file.",
                    ));
                    ui.add_space(18.0);
                    ui.horizontal(|ui| {
                        ui.add_space(ui.available_width() / 2.0 - 120.0);
                        import = ui.add(primary(tr("导入原始数据…", "Import raw data…"))).clicked();
                        open = ui.button(tr("打开 .isov…", "Open .isov…")).clicked();
                    });
                });
            });
        }
        if open {
            self.pick_file(&ctx);
        }
        if import {
            self.dialog = Some(Dialog::new(None));
        }
        if add && let Some(s) = &self.session {
            let file = s.tiles.file();
            let layer = s.layers.cells.map(|i| file.segmentations[i as usize].clone());
            self.dialog = Some(Dialog::add(file.path().to_owned(), layer, file.segmentations.clone()));
        }
        self.dialogs(&ctx);
        self.take_screenshot(&ctx);
    }
}

fn thousands(n: u64) -> String {
    let s = n.to_string();
    let mut out = String::new();
    for (i, c) in s.chars().enumerate() {
        if i > 0 && (s.len() - i).is_multiple_of(3) {
            out.push(',');
        }
        out.push(c);
    }
    out
}

/// 折算到 -180（不含）到 180 度。
fn wrap_degrees(d: f64) -> f64 {
    180.0 - (180.0 - d).rem_euclid(360.0)
}

/// 图例上的数值：大数不带小数，小数保留三位有效数字。
fn short_number(v: f32) -> String {
    let a = v.abs();
    if a >= 1000.0 || v.fract() == 0.0 {
        let n = thousands(a.round() as u64);
        if v < 0.0 { format!("-{n}") } else { n }
    } else {
        let digits = (2 - a.max(1e-6).log10().floor() as i32).clamp(0, 6) as usize;
        format!("{v:.digits$}")
    }
}

/// 彩色圆点，空心表示隐藏。
fn color_dot(ui: &mut egui::Ui, [r, g, b]: [u8; 3], on: bool) -> egui::Response {
    let (rect, dot) = ui.allocate_exact_size(Vec2::splat(18.0), Sense::click());
    if on {
        ui.painter().circle(
            rect.center(),
            6.5,
            Color32::from_rgb(r, g, b),
            Stroke::new(1.0, Color32::from_black_alpha(90)),
        );
    } else {
        ui.painter()
            .circle_stroke(rect.center(), 6.0, Stroke::new(1.5, Color32::GRAY));
    }
    dot
}

/// 眼睛按钮，划掉表示隐藏。自己画，不依赖字体里有没有这个符号。返回是否点了。
fn eye_button(ui: &mut egui::Ui, on: bool, label: &str) -> bool {
    let (rect, eye) = ui.allocate_exact_size(Vec2::splat(18.0), Sense::click());
    eye.widget_info(|| {
        egui::WidgetInfo::selected(
            egui::WidgetType::Checkbox,
            true,
            on,
            format!("{}: {label}", tr("显示", "Show")),
        )
    });
    let color = match (eye.hovered() || eye.has_focus(), on) {
        (true, _) => ui.visuals().strong_text_color(),
        (_, true) => ui.visuals().text_color(),
        _ => ui.visuals().weak_text_color(),
    };
    let (c, line) = (rect.center(), Stroke::new(1.3, color));
    let lid = |side: f32| {
        (0..=12)
            .map(|i| i as f32 / 6.0 - 1.0)
            .map(|x| c + Vec2::new(7.0 * x, side * 4.5 * (1.0 - x * x)))
            .collect()
    };
    for side in [-1.0, 1.0] {
        ui.painter().line(lid(side), line);
    }
    ui.painter().circle_filled(c, 2.2, color);
    if !on {
        ui.painter()
            .line_segment([c + Vec2::new(-5.5, 6.0), c + Vec2::new(5.5, -6.0)], line);
    }
    eye.on_hover_text(if on { tr("隐藏", "Hide") } else { tr("显示", "Show") })
        .clicked()
}

/// 点圆点选颜色：从调色板挑、输入颜色代码，或自由调色。返回新选的颜色。
/// `auto` 时多一个“自动”按钮，选它返回 `Some(None)`。
fn color_button(ui: &mut egui::Ui, color: [u8; 3], on: bool, label: &str, auto: bool) -> Option<Option<[u8; 3]>> {
    let dot = color_dot(ui, color, on).on_hover_text(tr("选择颜色", "Choose a color"));
    dot.widget_info(|| {
        egui::WidgetInfo::labeled(
            egui::WidgetType::ColorButton,
            true,
            format!("{}: {label}", tr("颜色", "Color")),
        )
    });
    let mut picked = None;
    let popup =
        egui::Popup::from_toggle_button_response(&dot).close_behavior(egui::PopupCloseBehavior::CloseOnClickOutside);
    popup.show(|ui| {
        ui.spacing_mut().item_spacing = Vec2::splat(6.0);
        for row in [display::PALETTE, display::PURE] {
            ui.horizontal(|ui| {
                for c in row {
                    let (rect, r) = ui.allocate_exact_size(Vec2::splat(20.0), Sense::click());
                    let edge = if c == color {
                        Stroke::new(2.5, ACCENT)
                    } else {
                        Stroke::new(1.0, Color32::from_black_alpha(90))
                    };
                    ui.painter().rect(
                        rect,
                        4.0,
                        Color32::from_rgb(c[0], c[1], c[2]),
                        edge,
                        egui::StrokeKind::Inside,
                    );
                    r.widget_info(|| {
                        egui::WidgetInfo::labeled(egui::WidgetType::ColorButton, true, display::color_code(c))
                    });
                    if r.on_hover_text(display::color_code(c)).clicked() {
                        picked = Some(Some(c));
                    }
                }
            });
        }
        ui.horizontal(|ui| {
            ui.label(tr("颜色代码", "Color code"));
            // 正在输入时保留原文，否则跟着当前颜色走。
            let id = ui.id().with("code");
            let mut text = ui
                .data(|d| d.get_temp::<String>(id))
                .unwrap_or_else(|| display::color_code(color));
            let typed = display::parse_color(&text);
            let edit = egui::TextEdit::singleline(&mut text).desired_width(80.0).char_limit(7);
            let edit = ui.add(edit.text_color_opt(typed.is_none().then(|| ui.visuals().error_fg_color)));
            // 三位的简写可能只是还没输完，离开输入框时才算数。
            if edit.lost_focus() || edit.changed() && text.trim_start_matches('#').len() == 6 {
                picked = display::parse_color(&text).map(Some).or(picked);
            }
            // 先取出来：在 data_mut 里再访问 egui 的状态会死锁。
            let typing = edit.has_focus();
            ui.data_mut(|d| {
                if typing {
                    d.insert_temp(id, text);
                } else {
                    d.remove_temp::<String>(id);
                }
            });
            if auto
                && ui
                    .button(tr("自动", "Auto"))
                    .on_hover_text(tr(
                        "深色背景上用白色，浅色背景上用黑色",
                        "White on dark, black on light backgrounds",
                    ))
                    .clicked()
            {
                picked = Some(None);
            }
        });
        let mut free = Color32::from_rgb(color[0], color[1], color[2]);
        ui.spacing_mut().slider_width = 202.0;
        if egui::color_picker::color_picker_color32(ui, &mut free, egui::color_picker::Alpha::Opaque) {
            picked = Some(Some([free.r(), free.g(), free.b()]));
        }
    });
    picked
}

/// 成像平台数的是转录本，测序平台数的是 UMI。
fn amount(file: &IsovFile, n: u64) -> String {
    if file.platform == "cosmx-cells" {
        return format!("{} {}", thousands(n), tr("个计数", "counts"));
    }
    let point = file.geometry.spot_shape == SpotShape::Point;
    format!(
        "{} {}",
        thousands(n),
        if point {
            tr("个转录本", "transcripts")
        } else {
            "UMI"
        }
    )
}

impl Session {
    fn new(file: IsovFile, gpu: Arc<Gpu>, ctx: &egui::Context) -> Result<Self> {
        let image = (!file.images.is_empty()).then_some(0);
        let layers = Layers {
            genes: Vec::new(),
            mark_scale: 1.0,
            // 没有染色图时，用总表达显示组织轮廓。
            density: image.is_none(),
            image,
            image_opacity: 0.8,
            image_gain: 1.0,
            cells: (!file.segmentations.is_empty()).then_some(0),
            overlay: None,
            review: None,
            cell_colors: vec![None; file.segmentations.len()],
            contour: true,
            contour_opacity: display::CONTOUR_OPACITY,
            mask: false,
            mask_opacity: display::MASK_OPACITY,
            colors: None,
        };
        Ok(Self {
            tiles: Tiles::new(file, gpu, ctx)?,
            layers,
            camera: None,
            angle: 0.0,
            editor: None,
            query: String::new(),
            unknown: Vec::new(),
            next_color: 0,
            hover: None,
            goto: None,
            view_size_um: [100.0; 2],
            view_saved: None,
        })
    }

    /// 接受用逗号、空格或换行分隔的多个基因名；`名称: 基因, 基因` 是一个标记组。
    /// 返回最后一个图层的位置。
    fn add_genes(&mut self, text: &str) -> Option<usize> {
        if let Some((name, genes)) = split_set(text) {
            let genes = self.find_genes(genes);
            return (!genes.is_empty()).then(|| self.add_layer(Some(name.to_owned()), genes));
        }
        self.find_genes(text)
            .into_iter()
            .map(|g| self.add_layer(None, vec![g]))
            .last()
    }

    /// 找不到的名字记在 `unknown` 里。
    fn find_genes(&mut self, text: &str) -> Vec<u32> {
        self.unknown.clear();
        let mut found = Vec::new();
        for name in split_genes(text) {
            match self.tiles.file().find_gene(name) {
                Some(g) if found.contains(&g) => {}
                Some(g) => found.push(g),
                None => self.unknown.push(name.to_owned()),
            }
        }
        found
    }

    /// 返回图层的位置。已有的图层保留原来的颜色。
    fn add_layer(&mut self, name: Option<String>, genes: Vec<u32>) -> usize {
        if let Some(i) = self
            .layers
            .genes
            .iter()
            .position(|l| l.name == name && (name.is_some() || l.genes == genes))
        {
            let l = &mut self.layers.genes[i];
            (l.genes, l.visible) = (genes, true);
            return i;
        }
        // 优先用没人用的颜色，这样删掉再加不会撞色。
        let free = display::PALETTE
            .into_iter()
            .find(|c| self.layers.genes.iter().all(|l| l.color != *c));
        let color = free.unwrap_or(display::PALETTE[self.next_color % display::PALETTE.len()]);
        self.next_color += 1;
        self.layers.genes.push(GeneLayer {
            name,
            genes,
            color,
            visible: true,
        });
        self.layers.genes.len() - 1
    }

    /// 换一套细胞边界，或都不显示。
    fn show_cells(&mut self, layer: Option<u32>) {
        let l = &mut self.layers;
        if l.cells != layer {
            // metadata 属于某一个边界图层。
            l.colors = None;
            if l.overlay == layer {
                l.overlay = None;
            }
        }
        l.cells = layer;
    }

    fn color_by(&mut self, column: Option<Column>) {
        self.layers.colors = column.map(|column| CellColors {
            column,
            visible: true,
            hidden: Default::default(),
            lut: None,
        });
    }

    /// 返回是否点了“添加图层”。
    fn panel(&mut self, ui: &mut egui::Ui) -> bool {
        let mut add = false;
        let file = self.tiles.file();
        ui.label(RichText::new(&file.sample).strong().size(15.0));
        let [w, h] = file.size_um();
        let platform = match file.platform.as_str() {
            "stereo-seq" => "Stereo-seq",
            "visium-hd" => "Visium HD",
            "spot-matrix" => tr("捕获点矩阵", "Spot matrix"),
            "transcripts" => tr("转录本坐标", "Transcripts"),
            "atera" => "Atera",
            "cosmx-cells" => tr("CosMx 细胞中心表达", "CosMx cell centers"),
            other => other,
        };
        if w.min(h) < 100.0 {
            ui.weak(format!("{platform} · {w:.1} × {h:.1} μm"));
        } else {
            ui.weak(format!("{platform} · {:.1} × {:.1} mm", w / 1000.0, h / 1000.0));
        }
        ui.horizontal(|ui| {
            ui.label(tr("旋转", "Rotate"))
                .on_hover_text(tr("也可以按住 Shift 拖动画布", "Or hold Shift and drag the canvas"));
            let drag = egui::DragValue::new(&mut self.angle)
                .range(-180.0..=180.0)
                .speed(0.5)
                .max_decimals(1)
                .suffix("°");
            ui.add(drag).on_hover_text(tr(
                "左右拖动，或点击后输入角度",
                "Drag sideways, or click to type an angle",
            ));
            if ui.button("+90°").clicked() {
                self.angle = wrap_degrees(self.angle + 90.0);
            }
            if self.angle != 0.0 && ui.button(tr("归零", "Reset")).clicked() {
                self.angle = 0.0;
            }
        });
        ui.horizontal(|ui| {
            let save = ui.small_button(tr("保存视野…", "Save view…")).on_hover_text(tr(
                "保存位置、基因、颜色和图层。以后用“打开…”或拖入窗口，就回到这个画面",
                "Save the place, genes, colors and layers. Open the file or drop it here to return to this view",
            ));
            if save.clicked() {
                self.save_view();
            }
            if ui.small_button(tr("聚焦细胞", "Focus cell")).clicked() {
                self.focus_hover();
            }
        });
        match &self.view_saved {
            Some(Ok(name)) => drop(ui.weak(format!("{} {name}", tr("已保存", "Saved")))),
            Some(Err(e)) => {
                let text = format!("{} {e}", tr("没有保存：", "Not saved:"));
                ui.label(RichText::new(text).color(ui.visuals().error_fg_color));
            }
            None => {}
        }
        ui.separator();

        ui.label(RichText::new(tr("基因", "Genes")).strong());
        // 搜索结果在按下时消失。分开控件 ID，避免松开时点到同一位置的图层开关。
        ui.push_id("gene search", |ui| self.gene_search(ui));
        self.gene_list(ui);
        if ui
            .button(tr("新建标记组…", "New marker set…"))
            .on_hover_text(tr(
                "一组基因合在一起，显示为一个颜色",
                "Several genes shown together in one color",
            ))
            .clicked()
        {
            self.editor = Some(Editor {
                layer: None,
                name: String::new(),
                genes: String::new(),
                error: None,
            });
        }
        if let Some(index) = &self.tiles.file().transcripts {
            ui.separator();
            crate::review::panel(ui, &index.columns, &mut self.layers.review);
        }
        if !self.layers.genes.is_empty() || self.layers.review.is_some() {
            ui.horizontal(|ui| {
                ui.label(tr("点大小", "Dot size"));
                ui.add(
                    egui::Slider::new(&mut self.layers.mark_scale, 0.5..=4.0)
                        .logarithmic(true)
                        .show_value(false),
                );
            });
        }
        ui.separator();

        let file = self.tiles.file();
        ui.label(RichText::new(tr("背景", "Background")).strong());
        for (i, info) in file.images.iter().enumerate() {
            let mut on = self.layers.image == Some(i as u32);
            if ui.checkbox(&mut on, &info.name).changed() {
                self.layers.image = on.then_some(i as u32);
            }
        }
        if self.layers.image.is_some() {
            ui.horizontal(|ui| {
                ui.label(tr("不透明度", "Opacity"));
                ui.add(egui::Slider::new(&mut self.layers.image_opacity, 0.0..=1.0).show_value(false));
            });
            ui.horizontal(|ui| {
                ui.label(tr("亮度", "Brightness"));
                ui.add(
                    egui::Slider::new(&mut self.layers.image_gain, 0.25..=8.0)
                        .logarithmic(true)
                        .show_value(false),
                );
            });
        }
        ui.checkbox(
            &mut self.layers.density,
            tr("全部基因的总表达", "Total expression of all genes"),
        );
        ui.separator();

        ui.label(RichText::new(tr("细胞边界", "Cell boundaries")).strong());
        for (i, name) in file.segmentations.iter().enumerate() {
            let mut on = self.layers.cells == Some(i as u32);
            let color = self.layers.cell_color(i as u32, file);
            ui.horizontal(|ui| {
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    if let Some(c) = color_button(ui, color, true, name, true) {
                        self.layers.cell_colors[i] = c;
                    }
                    ui.with_layout(egui::Layout::left_to_right(egui::Align::Center), |ui| {
                        ui.style_mut().wrap_mode = Some(egui::TextWrapMode::Truncate);
                        let mut row = ui.checkbox(&mut on, name);
                        if let Some(source) = &self.tiles.sources()[i] {
                            row = row.on_hover_text(format!("{} {source}", tr("来自", "From")));
                        }
                        if row.changed() {
                            if !on {
                                self.layers.overlay = None;
                            } else if self.layers.overlay == Some(i as u32) {
                                self.layers.overlay = self.layers.cells;
                            }
                            self.layers.cells = on.then_some(i as u32);
                            // metadata 属于某一个边界图层。
                            self.layers.colors = None;
                        }
                    });
                });
            });
        }
        if self.layers.cells.is_some() {
            let l = &mut self.layers;
            if file.segmentations.len() > 1 {
                let off = tr("不叠加", "Off");
                ui.horizontal(|ui| {
                    ui.label(tr("叠加轮廓", "Overlay"));
                    egui::ComboBox::from_id_salt("overlay")
                        .width(ui.available_width())
                        .truncate()
                        .selected_text(l.overlay.map_or(off, |i| file.segmentations[i as usize].as_str()))
                        .show_ui(ui, |ui| {
                            ui.selectable_value(&mut l.overlay, None, off);
                            for (i, name) in file.segmentations.iter().enumerate() {
                                if Some(i as u32) != l.cells
                                    && ui.selectable_value(&mut l.overlay, Some(i as u32), name).clicked()
                                {
                                    l.contour = true;
                                }
                            }
                        });
                });
            }
            let mut filled = *l.filled();
            egui::Grid::new("cell style").num_columns(2).show(ui, |ui| {
                for (label, on, opacity) in [
                    (tr("轮廓", "Contour"), &mut l.contour, &mut l.contour_opacity),
                    (tr("填充（mask）", "Mask"), &mut filled, &mut l.mask_opacity),
                ] {
                    ui.checkbox(on, label);
                    let slider = egui::Slider::new(opacity, 0.05..=1.0).show_value(false);
                    ui.add_enabled(*on, slider).on_hover_text(tr("不透明度", "Opacity"));
                    ui.end_row();
                }
            });
            *l.filled() = filled;
            ui.weak(tr(
                "按住空格可临时隐藏边界和着色",
                "Hold Space to hide boundaries and colors",
            ));
        } else if file.segmentations.is_empty() {
            ui.weak(tr("这个文件还没有细胞边界", "This file has no cell boundaries yet"));
        }
        ui.add_space(6.0);
        add |= ui
            .button(tr("添加染色图、边界或 metadata…", "Add stain, boundaries, metadata…"))
            .clicked();
        // 图例可能很长，放在最后。
        if let Some(layer) = self.layers.cells {
            ui.separator();
            self.metadata(ui, layer);
        }
        add
    }

    /// 选择一列 metadata 给细胞着色，以及它的图例。
    fn metadata(&mut self, ui: &mut egui::Ui, layer: u32) {
        ui.label(RichText::new(tr("细胞 metadata", "Cell metadata")).strong());
        let names = self.tiles.columns(layer);
        if names.is_empty() {
            ui.weak(tr("这个边界还没有 metadata", "These cells have no metadata yet"));
            return;
        }
        let none = tr("不着色", "No coloring");
        let old = self.layers.colors.as_ref().map(|c| c.column.index as usize);
        let mut picked = old;
        let combo = egui::ComboBox::from_id_salt("metadata")
            .width(ui.available_width())
            .truncate();
        combo.selected_text(old.map_or(none, |i| &names[i])).show_ui(ui, |ui| {
            ui.selectable_value(&mut picked, None, none);
            for (i, n) in names.iter().enumerate() {
                ui.selectable_value(&mut picked, Some(i), n);
            }
        });
        if picked != old {
            self.color_by(picked.map(|i| Column {
                layer,
                index: i as u32,
                flipped: false,
            }));
        }
        let Some(colors) = &mut self.layers.colors else { return };
        let Some(data) = self.tiles.coloring(colors.column) else {
            ui.spinner();
            return;
        };
        let mut category = data.values.is_category();
        if data.convertible
            && ui
                .checkbox(&mut category, tr("按分类显示", "Show as categories"))
                .changed()
        {
            let column = Column {
                flipped: !colors.column.flipped,
                ..colors.column
            };
            self.color_by(Some(column));
            return;
        }
        match &data.legend {
            Legend::Range([lo, hi]) => {
                let (rect, _) = ui.allocate_exact_size(Vec2::new(ui.available_width(), 12.0), Sense::hover());
                let mut mesh = egui::Mesh::default();
                for i in 0..=32u32 {
                    let t = i as f32 / 32.0;
                    let [r, g, b] = display::sequential_color(t);
                    for y in [rect.top(), rect.bottom()] {
                        mesh.colored_vertex(Pos2::new(rect.left() + rect.width() * t, y), Color32::from_rgb(r, g, b));
                    }
                    if i > 0 {
                        mesh.add_triangle(i * 2 - 2, i * 2 - 1, i * 2);
                        mesh.add_triangle(i * 2 - 1, i * 2, i * 2 + 1);
                    }
                }
                ui.painter().add(mesh);
                ui.horizontal(|ui| {
                    ui.weak(format!("≤ {}", short_number(*lo)));
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        ui.weak(format!("≥ {}", short_number(*hi)))
                    });
                });
            }
            Legend::Labels(labels) => {
                ui.horizontal(|ui| {
                    if ui.button(tr("全部显示", "Show all")).clicked() {
                        colors.hidden.clear();
                        colors.lut = None;
                    }
                    if ui.button(tr("全部隐藏", "Hide all")).clicked() {
                        colors.hidden = (0..labels.len()).collect();
                        colors.lut = None;
                    }
                });
                for (i, (name, n)) in labels.iter().enumerate() {
                    ui.horizontal(|ui| {
                        let on = !colors.hidden.contains(&i);
                        let dot = color_dot(ui, display::category_color(i), on);
                        dot.widget_info(|| egui::WidgetInfo::selected(egui::WidgetType::Checkbox, true, on, name));
                        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                            ui.weak(thousands(*n as u64));
                            ui.with_layout(egui::Layout::left_to_right(egui::Align::Center), |ui| {
                                let text = ui.add(egui::Button::new(name).frame(false).truncate());
                                if text
                                    .on_hover_text(tr("点击显示或隐藏", "Click to show or hide"))
                                    .clicked()
                                    || dot.clicked()
                                {
                                    if on {
                                        colors.hidden.insert(i)
                                    } else {
                                        colors.hidden.remove(&i)
                                    };
                                    colors.lut = None;
                                }
                            });
                        });
                    });
                }
            }
        }
        if data.missing > 0 {
            ui.weak(format!(
                "{} {}",
                thousands(data.missing as u64),
                tr("个细胞没有数据，不着色", "cells without data are not colored")
            ));
        }
    }

    fn edit_markers(&mut self, ctx: &egui::Context) {
        let Some(mut e) = self.editor.take() else { return };
        let (mut save, mut cancel) = (false, false);
        let frame = egui::Frame::popup(&ctx.style_of(egui::Theme::Light)).inner_margin(20);
        let modal = egui::Modal::new("markers".into()).frame(frame).show(ctx, |ui| {
            ui.set_width(380.0);
            ui.heading(if e.layer.is_some() {
                tr("修改标记组", "Edit marker set")
            } else {
                tr("新建标记组", "New marker set")
            });
            ui.add_space(6.0);
            ui.label(tr("名称", "Name"));
            let hint = tr("如 小胶质细胞", "e.g. Microglia");
            ui.add(
                egui::TextEdit::singleline(&mut e.name)
                    .hint_text(hint)
                    .desired_width(f32::INFINITY),
            );
            ui.label(tr("基因", "Genes"));
            let hint = tr("如 Csf1r, Cx3cr1, Tmem119", "e.g. Csf1r, Cx3cr1, Tmem119");
            ui.add(
                egui::TextEdit::multiline(&mut e.genes)
                    .hint_text(hint)
                    .desired_width(f32::INFINITY)
                    .desired_rows(4),
            );
            if let Some(text) = &e.error {
                ui.label(RichText::new(text).color(ui.visuals().error_fg_color));
            }
            ui.add_space(10.0);
            ui.horizontal(|ui| {
                save = ui.add(primary(tr("确定", "Save"))).clicked();
                cancel = ui.button(tr("取消", "Cancel")).clicked();
            });
        });
        if save {
            e.error = self.save_markers(&e).err();
        }
        if !(cancel || modal.should_close() || save && e.error.is_none()) {
            self.editor = Some(e);
        }
    }

    fn save_markers(&mut self, e: &Editor) -> Result<(), String> {
        let genes = self.find_genes(&e.genes);
        // 对话框里直接指出来，改好再保存，不留下一个缺基因的标记组。
        let unknown = std::mem::take(&mut self.unknown);
        if !unknown.is_empty() {
            return Err(format!(
                "{} {}",
                tr("没有这些基因：", "Not in this file:"),
                unknown.join(", ")
            ));
        }
        if genes.is_empty() {
            return Err(tr("请输入基因名", "Enter some gene names").into());
        }
        let taken = |name: &str| {
            self.layers
                .genes
                .iter()
                .enumerate()
                .any(|(i, l)| Some(i) != e.layer && l.name.as_deref() == Some(name))
        };
        let name = match e.name.trim() {
            "" => (1..)
                .map(|n| format!("{} {n}", tr("标记组", "Marker set")))
                .find(|n| !taken(n))
                .unwrap(),
            n if taken(n) => return Err(tr("已经有同名的标记组", "A marker set with this name already exists").into()),
            n => n.to_owned(),
        };
        match e.layer.and_then(|i| self.layers.genes.get_mut(i)) {
            Some(l) => (l.name, l.genes) = (Some(name), genes),
            None => drop(self.add_layer(Some(name), genes)),
        }
        Ok(())
    }

    fn gene_search(&mut self, ui: &mut egui::Ui) {
        let hint = tr("输入基因名，如 CD3D, TRAC", "Gene names, e.g. CD3D, TRAC");
        let edit = ui.add(
            egui::TextEdit::singleline(&mut self.query)
                .hint_text(hint)
                .desired_width(f32::INFINITY),
        );
        let enter = edit.lost_focus() && ui.input(|i| i.key_pressed(Key::Enter));
        let q = self.query.trim().to_uppercase();
        let many = q.contains([',', '，', '、', ' ', ':', '：']);
        let mut hits: Vec<u32> = Vec::new();
        if !q.is_empty() && !many {
            let genes = &self.tiles.file().genes;
            hits = (0..genes.len() as u32)
                .filter(|&g| {
                    let g = &genes[g as usize];
                    g.name.to_uppercase().contains(&q) || g.id.eq_ignore_ascii_case(&q)
                })
                .collect();
            // 完全一致、前缀、其他；同类里表达高的在前。
            hits.sort_by_cached_key(|&g| {
                let n = genes[g as usize].name.to_uppercase();
                (n != q, !n.starts_with(&q), std::cmp::Reverse(genes[g as usize].total))
            });
            hits.truncate(7);
        }
        let mut chosen = None;
        if edit.has_focus() || enter {
            for &g in &hits {
                let gene = &self.tiles.file().genes[g as usize];
                let row = ui.horizontal(|ui| {
                    let name = ui.add(egui::Button::new(&gene.name).frame(false));
                    let total = RichText::new(amount(self.tiles.file(), gene.total)).weak();
                    let count = ui.add(egui::Button::new(total).frame(false));
                    name.is_pointer_button_down_on() || count.is_pointer_button_down_on()
                });
                // 用按下而不是松开判断：按下时输入框失去焦点，列表随即消失。
                if row.inner {
                    chosen = Some(g);
                }
            }
        }
        if enter {
            chosen = chosen.or(hits.first().copied());
            if chosen.is_none() && !q.is_empty() {
                let text = std::mem::take(&mut self.query);
                self.add_genes(&text);
            }
            edit.request_focus();
        }
        if let Some(g) = chosen {
            self.add_layer(None, vec![g]);
            self.query.clear();
            self.unknown.clear();
        }
        if !self.unknown.is_empty() {
            let text = format!(
                "{} {}",
                tr("没有这些基因：", "Not in this file:"),
                self.unknown.join(", ")
            );
            ui.label(RichText::new(text).color(ui.visuals().error_fg_color));
        }
    }

    fn gene_list(&mut self, ui: &mut egui::Ui) {
        let (mut remove, mut edit) = (None, None);
        for (i, l) in self.layers.genes.iter_mut().enumerate() {
            let file = self.tiles.file();
            let names = || {
                l.genes
                    .iter()
                    .map(|&g| file.genes[g as usize].name.as_str())
                    .collect::<Vec<_>>()
                    .join(", ")
            };
            let title = l.name.clone().unwrap_or_else(names);
            let total = l.genes.iter().map(|&g| file.genes[g as usize].total).sum();
            let mut toggle = false;
            ui.horizontal(|ui| {
                toggle |= eye_button(ui, l.visible, &title);
                if let Some(Some(c)) = color_button(ui, l.color, l.visible, &title, false) {
                    l.color = c;
                }
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    if ui
                        .add(egui::Button::new("×").frame(false))
                        .on_hover_text(tr("移除", "Remove"))
                        .clicked()
                    {
                        remove = Some(i);
                    }
                    ui.with_layout(egui::Layout::left_to_right(egui::Align::Center), |ui| {
                        let amount = amount(file, total);
                        // 先给 UMI 数留出位置，名称太长时截断。
                        let width = ui
                            .painter()
                            .layout_no_wrap(
                                amount.clone(),
                                egui::TextStyle::Body.resolve(ui.style()),
                                Color32::BLACK,
                            )
                            .size()
                            .x;
                        let room = ui.available_width() - width - 2.0 * ui.spacing().item_spacing.x;
                        let name = ui.scope(|ui| {
                            ui.set_max_width(room.max(40.0));
                            let text = RichText::new(&title);
                            let text = if l.visible { text } else { text.weak() };
                            ui.add(egui::Button::new(text).frame(false).truncate())
                        });
                        toggle |= name
                            .inner
                            .on_hover_text(tr("点击显示或隐藏", "Click to show or hide"))
                            .clicked();
                        ui.weak(amount);
                    });
                });
            });
            if l.name.is_some() {
                ui.horizontal(|ui| {
                    ui.add_space(52.0);
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        if ui.small_button(tr("修改", "Edit")).clicked() {
                            edit = Some(Editor {
                                layer: Some(i),
                                name: title.clone(),
                                genes: names(),
                                error: None,
                            });
                        }
                        ui.with_layout(egui::Layout::left_to_right(egui::Align::Center), |ui| {
                            ui.add(egui::Label::new(RichText::new(names()).weak().small()).truncate());
                        });
                    });
                });
            }
            l.visible ^= toggle;
        }
        if let Some(i) = remove {
            self.layers.genes.remove(i);
        }
        if edit.is_some() {
            self.editor = edit;
        }
    }

    fn canvas(&mut self, ui: &mut egui::Ui, gpu: &Arc<Gpu>) {
        let (rect, response) = ui.allocate_exact_size(ui.available_size(), Sense::click_and_drag());
        if rect.width() < 2.0 || rect.height() < 2.0 {
            return;
        }
        // 输完基因把指针移到画布上，空格和快捷键就该作用于画布，不必先点一下。
        let arrived = response.hovered() && self.query.is_empty() && ui.input(|i| i.pointer.delta() != Vec2::ZERO);
        if response.clicked() || response.drag_started() || arrived {
            ui.memory_mut(|m| {
                if let Some(id) = m.focused() {
                    m.surrender_focus(id)
                }
            });
        }
        let file = self.tiles.file();
        let angle = self.angle.to_radians();
        let whole = Camera::fit(file.geometry.origin_um, file.size_um(), rect.size(), angle);
        let mut camera = match (self.goto.take(), self.camera) {
            (Some((center, size)), _) => Camera {
                center,
                scale: rect.height() as f64 / size,
                angle,
            },
            (None, Some(c)) => Camera { angle, ..c },
            (None, None) => whole,
        };
        let range = [whole.scale * 0.4, 400.0];
        self.navigate(ui, &response, rect, &mut camera, whole, range);
        self.camera = Some(camera);
        self.view_size_um = [rect.width(), rect.height()].map(|v| v as f64 / camera.scale);
        if camera.angle != angle {
            self.angle = wrap_degrees(camera.angle.to_degrees());
        }
        self.update_lut(gpu);

        let typing = ui.memory(|m| m.focused().is_some());
        let hide = !typing && ui.input(|i| i.key_down(Key::Space));
        let ppp = ui.ctx().pixels_per_point();
        let (commands, shown) = canvas::paint(camera, rect, ppp, &self.layers, !hide, &mut self.tiles);
        if let Some(frame) = gpu.frame(commands) {
            ui.painter().add(egui_wgpu::Callback::new_paint_callback(rect, frame));
        }
        let pointer = response.hover_pos();
        self.update_hover(pointer.map(|p| camera.to_um(rect, p)), &shown);
        self.overlay(ui, rect, camera, &shown, pointer);
        if let Some(p) = pointer
            && self.layers.review.is_some()
        {
            let radius = (2.0 * self.layers.mark_scale as f64).max(4.0) / camera.scale;
            if let Some(text) = canvas::molecule_at(&mut self.tiles, &shown, camera.to_um(rect, p), radius) {
                response.on_hover_ui_at_pointer(|ui| {
                    ui.label(text);
                });
            }
        }
    }

    fn focus_hover(&mut self) {
        let Some((hover, _)) = &self.hover else { return };
        if hover.outline.is_empty() {
            return;
        }
        let mut lo = [f32::MAX; 2];
        let mut hi = [f32::MIN; 2];
        for p in &hover.outline {
            for k in 0..2 {
                lo[k] = lo[k].min(p[k]);
                hi[k] = hi[k].max(p[k]);
            }
        }
        let center = [(lo[0] + hi[0]) as f64 / 2.0, (lo[1] + hi[1]) as f64 / 2.0];
        let size = (hi[0] - lo[0]).max(hi[1] - lo[1]) as f64 * 1.8;
        self.goto = Some((center, size.max(10.0)));
    }

    fn save_view(&mut self) {
        let Some(view) = self.view() else { return };
        let Some(path) = rfd::FileDialog::new().set_file_name("isov-view.json").save_file() else {
            return;
        };
        let name = path.file_name().unwrap_or_default().to_string_lossy().into_owned();
        self.view_saved = Some(view.write(&path).map(|()| name).map_err(|e| format!("{e:#}")));
    }

    /// 现在的画面。[`Session::apply`] 是反过来。
    fn view(&self) -> Option<View> {
        let camera = self.camera?;
        let (file, l) = (self.tiles.file(), &self.layers);
        let cells = |i: u32| file.segmentations[i as usize].clone();
        let gene = |&g: &u32| file.genes[g as usize].name.clone();
        let columns = file.transcripts.as_ref().map_or(&[][..], |t| t.columns.as_slice());
        let color_by = l.colors.as_ref().map(|c| {
            let data = self.tiles.loaded_coloring(c.column);
            let labels = match data.map(|d| &d.legend) {
                Some(Legend::Labels(labels)) => labels.as_slice(),
                _ => &[],
            };
            let hidden = labels.iter().enumerate().filter(|(i, _)| c.hidden.contains(i));
            let kind = |d: &isov_core::metadata::Coloring| match d.values.is_category() {
                true => view::Kind::Category,
                false => view::Kind::Continuous,
            };
            view::ColorBy {
                column: self.tiles.columns(c.column.layer)[c.column.index as usize].clone(),
                visible: c.visible,
                kind: data.filter(|_| c.column.flipped).map(kind),
                hidden: hidden.map(|(_, (name, _))| name.clone()).collect(),
            }
        });
        let colors = file.segmentations.iter().zip(&l.cell_colors);
        let [width, height] = self.view_size_um;
        Some(View {
            version: view::VERSION,
            file: std::path::absolute(file.path()).unwrap_or_else(|_| file.path().to_owned()),
            center_um: camera.center,
            size_um: height,
            width_um: Some(width),
            rotate_degrees: self.angle,
            genes: l
                .genes
                .iter()
                .map(|g| view::Genes {
                    name: g.name.clone(),
                    genes: g.genes.iter().map(gene).collect(),
                    color: Some(view::Color(g.color)),
                    visible: g.visible,
                })
                .collect(),
            dot_size: l.mark_scale,
            image: Some(l.image.map(|i| file.images[i as usize].name.clone())),
            image_opacity: l.image_opacity,
            image_gain: l.image_gain,
            density: Some(l.density),
            cells: Some(l.cells.map(cells)),
            overlay: l.overlay.map(cells),
            cells_colors: colors.filter_map(|(n, c)| Some((n.clone(), view::Color((*c)?)))).collect(),
            contour: l.contour,
            contour_opacity: l.contour_opacity,
            mask: l.mask,
            mask_opacity: l.mask_opacity,
            color_by,
            transcript_color: l.review.map(|r| columns[r.column].clone()),
            compare_assignment: l.review.and_then(|r| r.other).map(|i| columns[i].clone()),
            shared_cell_ids: l.review.is_some_and(|r| r.shared_ids),
        })
    }

    /// 在刚打开的文件上恢复一个视野。文件里没有的内容跳过，并逐条说明。
    fn apply(&mut self, v: &View) -> Vec<String> {
        let mut problems = Vec::new();
        let mut missing = Vec::new();
        for (i, set) in v.genes.iter().enumerate() {
            let find = |n: &String| self.tiles.file().find_gene(n).ok_or(n.clone());
            let (mut genes, mut unknown) = (Vec::new(), Vec::new());
            for name in &set.genes {
                match find(name) {
                    Ok(g) if genes.contains(&g) => {}
                    Ok(g) => genes.push(g),
                    Err(n) => unknown.push(n),
                }
            }
            missing.append(&mut unknown);
            if !genes.is_empty() {
                let at = self.add_layer(set.name.clone(), genes);
                let l = &mut self.layers.genes[at];
                l.color = set.color.map_or(display::PALETTE[i % display::PALETTE.len()], |c| c.0);
                l.visible = set.visible;
            }
        }
        if !missing.is_empty() {
            problems.push(format!("{} {}", tr("没有这些基因：", "Not in this file:"), missing.join(", ")));
        }

        let file = self.tiles.file();
        let mut find = |names: &[String], wanted: &str, zh: &'static str, en: &'static str| {
            let at = names.iter().position(|n| n == wanted).map(|i| i as u32);
            if at.is_none() {
                problems.push(format!("{} {wanted}", tr(zh, en)));
            }
            at
        };
        let (no_cells_zh, no_cells) = ("没有这套细胞边界：", "No such cell boundaries:");
        let images: Vec<String> = file.images.iter().map(|i| i.name.clone()).collect();
        let l = &mut self.layers;
        if let Some(image) = &v.image {
            l.image = image.as_ref().and_then(|n| find(&images, n, "没有这张染色图：", "No such stain image:"));
        }
        if let Some(cells) = &v.cells {
            l.cells = cells.as_ref().and_then(|n| find(&file.segmentations, n, no_cells_zh, no_cells));
        }
        let overlay = v.overlay.as_ref().and_then(|n| find(&file.segmentations, n, no_cells_zh, no_cells));
        l.overlay = overlay.filter(|i| Some(*i) != l.cells);
        for (name, color) in &v.cells_colors {
            if let Some(i) = find(&file.segmentations, name, no_cells_zh, no_cells) {
                l.cell_colors[i as usize] = Some(color.0);
            }
        }
        l.density = v.density.unwrap_or(l.density);
        // 与面板上滑块的范围一致。
        l.mark_scale = v.dot_size.clamp(0.5, 4.0);
        l.image_gain = v.image_gain.clamp(0.25, 8.0);
        (l.image_opacity, l.contour_opacity, l.mask_opacity) = (v.image_opacity, v.contour_opacity, v.mask_opacity);
        (l.contour, l.mask) = (v.contour, v.mask);

        if let (Some(c), Some(layer)) = (&v.color_by, l.cells) {
            let columns = self.tiles.columns(layer);
            match columns.iter().position(|n| n.eq_ignore_ascii_case(&c.column)) {
                Some(i) => {
                    let mut flipped = false;
                    let mut hidden = Vec::new();
                    // 分类的名称和看法要看数据才知道，平时留给后台去读。
                    if c.kind.is_some() || !c.hidden.is_empty() {
                        match file.metadata(&file.segmentations[layer as usize], &columns[i]) {
                            Ok(values) => {
                                flipped = c.flips(&values) && values.flipped().is_some();
                                hidden = c.apply(values).1;
                            }
                            Err(e) => problems.push(format!("{e:#}")),
                        }
                    }
                    let column = Column { layer, index: i as u32, flipped };
                    l.colors =
                        Some(CellColors { column, visible: c.visible, hidden: hidden.into_iter().collect(), lut: None });
                }
                None => {
                    problems.push(format!("{} {}", tr("没有这一列 metadata：", "No such metadata column:"), c.column))
                }
            }
        }
        if let Some(name) = &v.transcript_color {
            let columns = file.transcripts.as_ref().map_or(&[][..], |t| t.columns.as_slice());
            l.review = crate::review::Review::resolve(columns, name, v.compare_assignment.as_deref(), v.shared_cell_ids);
            if l.review.is_none() {
                let title = tr("转录本列不可用或无法比较：", "Unavailable or incompatible transcript columns:");
                let names = [Some(name), v.compare_assignment.as_ref()];
                problems.push(format!("{title} {}", names.into_iter().flatten().cloned().collect::<Vec<_>>().join(", ")));
            }
        }
        self.angle = wrap_degrees(v.rotate_degrees);
        self.goto = Some((v.center_um, v.size_um));
        problems
    }

    /// 数据读到以后，或隐藏的分类变化后，重建色表。
    fn update_lut(&mut self, gpu: &Gpu) {
        let Some(c) = self.layers.colors.as_mut().filter(|c| c.lut.is_none()) else {
            return;
        };
        let Some(data) = self.tiles.coloring(c.column) else {
            return;
        };
        let lut = std::array::from_fn(|i| {
            let ([r, g, b], on) = match data.legend {
                Legend::Range(_) => (display::sequential_color(i as f32 / 255.0), true),
                Legend::Labels(_) => (display::category_color(i), !c.hidden.contains(&i)),
            };
            [r, g, b, if on { 255 } else { 0 }]
        });
        c.lut = Some(gpu.upload_lut(&lut));
    }

    fn navigate(&self, ui: &egui::Ui, r: &egui::Response, rect: Rect, c: &mut Camera, whole: Camera, range: [f64; 2]) {
        if r.dragged() {
            match (ui.input(|i| i.modifiers.shift), r.interact_pointer_pos()) {
                // 像转一张纸：指针绕画布中心转多少，切片就转多少。
                (true, Some(now)) => {
                    let angle = |p: Pos2| (p - rect.center()).angle() as f64;
                    c.rotate(rect, rect.center(), angle(now) - angle(now - r.drag_delta()));
                }
                _ => c.pan(r.drag_delta()),
            }
        }
        if let Some(at) = r.hover_pos() {
            ui.input(|i| {
                let pinch = i.zoom_delta() as f64;
                if pinch != 1.0 {
                    c.zoom(rect, at, pinch, range);
                }
                let turn = i.rotation_delta() as f64;
                if turn != 0.0 {
                    c.rotate(rect, at, turn);
                }
                for e in &i.events {
                    if let egui::Event::MouseWheel {
                        unit, delta, modifiers, ..
                    } = e
                    {
                        if modifiers.command || modifiers.ctrl {
                            continue;
                        }
                        // 触控板双指滑动是平移，鼠标滚轮是缩放。
                        match unit {
                            egui::MouseWheelUnit::Point => c.pan(*delta),
                            _ => c.zoom(rect, at, 1.2f64.powf(delta.y as f64), range),
                        }
                    }
                }
            });
            if r.double_clicked() {
                c.zoom(rect, at, 2.0, range);
            }
        }
        if ui.memory(|m| m.focused().is_none()) {
            ui.input(|i| {
                for (key, f) in [(Key::Plus, 1.5), (Key::Equals, 1.5), (Key::Minus, 1.0 / 1.5)] {
                    if i.key_pressed(key) {
                        c.zoom(rect, rect.center(), f, range);
                    }
                }
                let step = 80.0;
                for (key, d) in [
                    (Key::ArrowLeft, Vec2::new(step, 0.0)),
                    (Key::ArrowRight, Vec2::new(-step, 0.0)),
                    (Key::ArrowUp, Vec2::new(0.0, step)),
                    (Key::ArrowDown, Vec2::new(0.0, -step)),
                ] {
                    if i.key_pressed(key) {
                        c.pan(d);
                    }
                }
                if i.key_pressed(Key::F) {
                    *c = whole;
                }
            });
        }
    }

    fn update_hover(&mut self, um: Option<[f64; 2]>, shown: &Shown) {
        let hit = um.and_then(|p| canvas::pick(&mut self.tiles, shown, p));
        self.hover = hit.map(|h| {
            // 指针还在同一个细胞里时不重复读取编号。
            let known = self
                .hover
                .as_ref()
                .filter(|(o, _)| o.layer == h.layer && o.cell == h.cell)
                .map(|(_, id)| id.clone());
            let id = known.unwrap_or_else(|| {
                let seg = self.layers.cells.and_then(|i| self.tiles.segmentation(i));
                seg.and_then(|s| s.cell_id(h.cell).ok()).unwrap_or_default()
            });
            (h, id)
        });
    }

    fn overlay(&self, ui: &egui::Ui, rect: Rect, camera: Camera, shown: &Shown, pointer: Option<Pos2>) {
        let painter = ui.painter_at(rect);
        let font = FontId::proportional(13.0);
        if let Some((h, _)) = &self.hover {
            let pts: Vec<Pos2> = h
                .outline
                .iter()
                .map(|p| camera.to_screen(rect, p.map(|v| v as f64)))
                .collect();
            painter.add(egui::Shape::closed_line(
                pts,
                Stroke::new(2.5, Color32::from_rgb(0x60, 0xA5, 0xFA)),
            ));
        }
        // 文字放在半透明底上，浅色的 H&E 背景上也能看清。
        let tag = |text: String, anchor: egui::Align2, at: Pos2| {
            let g = painter.layout_no_wrap(text, font.clone(), Color32::WHITE);
            let r = anchor.anchor_size(at, g.size() + Vec2::new(16.0, 8.0));
            painter.rect_filled(r, 5.0, Color32::from_black_alpha(170));
            painter.galley(r.min + Vec2::new(8.0, 4.0), g, Color32::WHITE);
        };

        let file = self.tiles.file();
        let bin = file.geometry.unit_um * (1u64 << shown.level) as f64;
        // 单分子坐标的 0.1 μm 格子只是存储精度，比定位误差还小，不算合并。
        let native = match file.geometry.spot_shape {
            SpotShape::Point => 1.0,
            _ => file.geometry.spot_um.max(file.geometry.unit_um),
        };
        let mut parts = Vec::new();
        if let Some(p) = pointer {
            let um = camera.to_um(rect, p);
            parts.push(format!("x {:.1}  y {:.1} μm", um[0], um[1]));
        }
        // 空白处要能分清：没测到表达，还是那里本来就没有捕获点。
        if let Some(Ok(Some(state))) = pointer.map(|p| file.capture_at(camera.to_um(rect, p))) {
            parts.push(
                match state {
                    Some(Capture::InTissue) => tr("有捕获点，组织内", "Capture spot, in tissue"),
                    Some(Capture::OutsideTissue) => tr("有捕获点，组织外", "Capture spot, outside tissue"),
                    Some(Capture::TissueUnknown) => tr("有捕获点", "Capture spot"),
                    None => tr("没有捕获点", "No capture spot"),
                }
                .to_owned(),
            );
        }
        if let Some((h, id)) = &self.hover {
            parts.push(format!("{} {id}", tr("细胞", "Cell")));
            if let Some(column) = self.layers.colors.as_ref().map(|c| c.column)
                && let Some(data) = self.tiles.loaded_coloring(column)
            {
                let value = data.values.text(h.cell as usize);
                let name = &self.tiles.columns(column.layer)[column.index as usize];
                parts.push(format!(
                    "{name}: {}",
                    value.as_deref().unwrap_or(tr("没有数据", "no data"))
                ));
            }
        }
        if self.layers.genes.iter().any(|l| l.visible) {
            parts.push(if bin <= native {
                tr("原始分辨率", "Native resolution").to_owned()
            } else {
                format!("{} {bin:.1} μm", tr("表达合并为", "Expression binned to"))
            });
        }
        if self.angle != 0.0 {
            parts.push(format!("{} {:.1}°", tr("旋转", "Rotated"), self.angle));
        }
        if shown.molecules_too_small {
            parts.push(tr("放大后显示转录本着色", "Zoom in for transcript colors").to_owned());
        }
        if shown.cells_too_small {
            parts.push(tr("放大后显示细胞边界", "Zoom in to see cell boundaries").to_owned());
        }
        if !parts.is_empty() {
            tag(
                parts.join("   "),
                egui::Align2::LEFT_BOTTOM,
                rect.left_bottom() + Vec2::new(12.0, -12.0),
            );
        }

        let um = display::nice_length(140.0 / camera.scale);
        let len = (um * camera.scale) as f32;
        let text = if um >= 1000.0 {
            format!("{} mm", um / 1000.0)
        } else {
            format!("{um} μm")
        };
        let end = rect.right_bottom() + Vec2::new(-20.0, -20.0);
        let back = Rect::from_min_max(end - Vec2::new(len.max(48.0) + 8.0, 26.0), end + Vec2::new(8.0, 8.0));
        painter.rect_filled(back, 5.0, Color32::from_black_alpha(170));
        painter.line_segment([end - Vec2::new(len, 0.0), end], Stroke::new(2.5, Color32::WHITE));
        painter.text(
            end - Vec2::new(len / 2.0, 5.0),
            egui::Align2::CENTER_BOTTOM,
            text,
            font,
            Color32::WHITE,
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use egui_kittest::{Harness, kittest::Queryable};

    /// 40 × 40 µm：左边一个细胞全是 EPCAM，右边 CD3D 落在两个细胞之间。
    fn data(dir: &Path) -> (PathBuf, PathBuf) {
        let mut gem = String::from("geneID\tx\ty\tMIDCount\n");
        for y in 20..40 {
            for x in 10..30 {
                gem += &format!("EPCAM\t{x}\t{y}\t1\n");
            }
        }
        for x in 44..50 {
            gem += &format!("CD3D\t{x}\t30\t2\n");
        }
        gem += "VIM\t0\t0\t1\nVIM\t79\t79\t1\n";
        let square = |id: u32, a: u32, b: u32| {
            format!(
                r#"{{"type":"Feature","id":{id},"geometry":{{"type":"Polygon","coordinates":[[[{a},15],[{b},15],[{b},45],[{a},45],[{a},15]]]}}}}"#
            )
        };
        let cells = format!(
            r#"{{"type":"FeatureCollection","features":[{},{}]}}"#,
            square(71, 5, 35),
            square(72, 55, 75)
        );
        std::fs::write(dir.join("demo.gem"), gem).unwrap();
        std::fs::write(dir.join("cells.geojson"), cells).unwrap();
        (dir.join("demo.gem"), dir.join("cells.geojson"))
    }

    fn settle(h: &mut Harness<'_, App>, what: &str, done: impl Fn(&App) -> bool) {
        for _ in 0..500 {
            h.step();
            if done(h.state()) {
                h.step();
                return;
            }
            std::thread::sleep(std::time::Duration::from_millis(10));
        }
        panic!("{what}");
    }

    #[test]
    fn numbers_and_angles() {
        assert_eq!(
            [190.0, -180.0, 180.0, 450.0].map(wrap_degrees),
            [-170.0, 180.0, 180.0, 90.0]
        );
        let values = [12345.6, 12.0, std::f32::consts::PI, 0.01234, -0.5];
        assert_eq!(values.map(short_number), ["12,346", "12", "3.14", "0.0123", "-0.500"]);
    }

    /// 标记组、旋转、按 metadata 着色。
    #[test]
    fn marker_set_rotation_and_metadata() {
        let _lang = language::lock_english();
        let dir = std::env::temp_dir().join(format!("isov-viewer-meta-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let (gem, cells) = data(&dir);
        std::fs::write(
            dir.join("obs.csv"),
            "cell_id,type,total_umis\n72,B,200\n71,A,400\n99,C,5\n",
        )
        .unwrap();
        let start = Start {
            file: Some(gem),
            ..Default::default()
        };
        let mut h = Harness::builder()
            .with_size(Vec2::new(1200.0, 800.0))
            .wgpu()
            .build_eframe(|cc| App::new(cc, start).unwrap());
        h.step();
        let dialog = h.state_mut().dialog.as_mut().unwrap();
        dialog.set_cells(cells);
        dialog.set_metadata(dir.join("obs.csv"));
        // 对话框高度变化后要再过一帧才居中。
        h.step();
        h.step();
        h.get_by_label("Import").click();
        settle(&mut h, "import", |a| a.session.is_some());
        h.step();
        assert!(h.state().message.as_ref().unwrap().1.contains("1 rows omitted"));
        h.state_mut().message = None;
        h.step();

        fn session<'a>(h: &'a mut Harness<'_, App>) -> &'a mut Session {
            h.state_mut().session.as_mut().unwrap()
        }
        let idle = |a: &App| a.session.as_ref().unwrap().tiles.idle();
        let canvas = Rect::from_min_max(Pos2::new(PANEL, 0.0), Pos2::new(1200.0, 800.0));
        let pixel = |h: &mut Harness<'_, App>, um: [f64; 2]| {
            settle(h, "tiles", idle);
            let image = h.render().unwrap();
            let p = session(h).camera.unwrap().to_screen(canvas, um) * h.ctx.pixels_per_point();
            let [r, g, b, _] = image.get_pixel(p.x as u32, p.y as u32).0;
            [r, g, b].map(i32::from)
        };
        let close = |a: [i32; 3], b: [i32; 3]| a.iter().zip(b).all(|(a, b)| (a - b).abs() < 40);

        // 新建标记组：写错的基因当场指出，改好后两个基因是同一个颜色。
        h.get_by_label("New marker set…").click();
        h.step();
        session(&mut h).editor = Some(Editor {
            layer: None,
            name: "T".into(),
            genes: "cd3d nope".into(),
            error: None,
        });
        h.step();
        h.get_by_label("Save").click();
        h.step();
        h.step();
        assert!(
            session(&mut h)
                .editor
                .as_ref()
                .unwrap()
                .error
                .as_ref()
                .unwrap()
                .ends_with("nope")
        );
        session(&mut h).editor.as_mut().unwrap().genes = "cd3d, EPCAM, CD3D".into();
        h.step();
        h.get_by_label("Save").click();
        h.step();
        h.step();
        let s = session(&mut h);
        assert!(s.editor.is_none() && s.layers.genes.len() == 1 && s.layers.genes[0].genes.len() == 2);
        let green = display::PALETTE[0].map(i32::from);
        let (cd3d, epcam) = ([23.75, 15.25], [10.25, 15.25]);
        for at in [cd3d, epcam] {
            let got = pixel(&mut h, at);
            assert!(
                got[1] > 120 && got[1] > got[0] + 50 && got[1] > got[2] + 40,
                "{got:?} {green:?}"
            );
        }

        // 眼睛按钮隐藏标记组但不删除，再点恢复。
        let shown = pixel(&mut h, cd3d);
        h.get_by_label("Show: T").click();
        h.step();
        assert!(!close(pixel(&mut h, cd3d), shown));
        assert!(session(&mut h).layers.genes.len() == 1 && !session(&mut h).layers.genes[0].visible);
        h.get_by_label("Show: T").click();
        h.step();
        assert!(close(pixel(&mut h, cd3d), shown));

        // 转过 90° 后，原来在右边的点到了下面；颜色和拾取都跟着走。
        h.get_by_label("+90°").click();
        h.step();
        h.key_press(Key::F);
        let got = pixel(&mut h, cd3d);
        assert!(got[1] > 120 && got[1] > got[0] + 50, "{got:?}");
        let camera = session(&mut h).camera.unwrap();
        let [left, right] = [epcam, cd3d].map(|p| camera.to_screen(canvas, p));
        assert!((left.x - right.x).abs() < 0.1 && right.y > left.y + 100.0);
        h.hover_at(left);
        h.step();
        h.step();
        assert_eq!(session(&mut h).hover.as_ref().unwrap().1, "71");

        // 按分类着色：两个细胞两种颜色，隐藏后露出背景。
        session(&mut h).layers.genes.clear();
        session(&mut h).layers.density = false;
        let column = |index| {
            Some(Column {
                layer: 0,
                index,
                flipped: false,
            })
        };
        assert_eq!(session(&mut h).tiles.columns(0), ["total_umis", "type"]);
        session(&mut h).color_by(column(1));
        session(&mut h).layers.mask_opacity = 1.0;
        let color = |i| display::category_color(i).map(i32::from);
        let (a, b) = ([4.0, 9.0], [32.0, 12.0]);
        assert!(close(pixel(&mut h, a), color(0)) && close(pixel(&mut h, b), color(1)));
        // 细胞之外不着色。
        let empty = display::BACKGROUND.map(i32::from);
        assert!(close(pixel(&mut h, cd3d), empty));
        h.get_all_by_label("A").next().unwrap().click();
        h.step();
        assert!(close(pixel(&mut h, a), empty) && close(pixel(&mut h, b), color(1)));

        // 按数值着色，缩小到看不清轮廓时每个细胞是一个圆点。
        session(&mut h).color_by(column(0));
        session(&mut h).layers.mask_opacity = 1.0;
        session(&mut h).camera.as_mut().unwrap().scale = 0.4;
        let ends = [1.0, 0.0].map(|t| display::sequential_color(t).map(i32::from));
        let (a, b) = (pixel(&mut h, [10.0, 15.0]), pixel(&mut h, [32.5, 15.0]));
        assert!(close(a, ends[0]) && close(b, ends[1]), "{a:?} {b:?}");
        drop(h);
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn review_pixels_and_secondary_contours() {
        let _lang = language::lock_english();
        let dir = std::env::temp_dir().join(format!("isov-review-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let (_, cells) = data(&dir);
        let csv = dir.join("transcripts.csv");
        std::fs::write(
            &csv,
            "gene,x,y,transcript_id,cell_id,assignment_B\nA,10,10,007,5,2\nA,25,10,008,UNASSIGNED,7\n",
        )
        .unwrap();
        let other = dir.join("secondary.csv");
        std::fs::write(&other, "cell_id,vertex_x,vertex_y\n2,19,2\n2,29,2\n2,29,18\n2,19,18\n").unwrap();
        let mut job = isov_import::Job::new(csv, dir.join("review.isov"));
        let mut primary = isov_import::Layer::new(cells);
        primary.placement = Some(isov_import::Placement {
            um_per_px: 0.5,
            offset_um: [0.0, 0.0],
        });
        job.cells = vec![primary, isov_import::Layer::new(other)];
        job.transcript_metadata = true;
        isov_import::run(&job, &isov_core::Progress::none()).unwrap();
        let start = Start {
            file: Some(job.output),
            cells: Some("cells".into()),
            overlay: Some("secondary".into()),
            transcript_color: Some("cell_id".into()),
            compare_assignment: Some("assignment_B".into()),
            center: Some([16., 10.]),
            size: Some(32.),
            ..Default::default()
        };
        let mut h = Harness::builder()
            .with_size(Vec2::new(1200.0, 900.0))
            .wgpu()
            .build_eframe(|cc| App::new(cc, start).unwrap());
        h.state_mut().session.as_mut().unwrap().layers.density = false;
        settle(&mut h, "review", |a| a.session.as_ref().unwrap().tiles.idle());
        let canvas = Rect::from_min_max(Pos2::new(PANEL, 0.0), Pos2::new(1200.0, 900.0));
        let at = |um| {
            h.state()
                .session
                .as_ref()
                .unwrap()
                .camera
                .unwrap()
                .to_screen(canvas, um)
                * h.ctx.pixels_per_point()
        };
        let points = [[10., 10.], [25., 10.], [19., 10.]].map(at);
        let image = h.render().unwrap();
        let rgb = |p: Pos2| image.get_pixel(p.x as u32, p.y as u32).0;
        assert_eq!(rgb(points[0]), crate::review::palette(false)[2]);
        assert_eq!(rgb(points[1]), crate::review::palette(false)[4]);
        let [red, green, blue, _] = rgb(points[2]);
        assert!(red > green && green > blue, "overlay must be gold");
        h.get_by_label("Shared cell IDs").click();
        h.step();
        settle(&mut h, "shared", |a| a.session.as_ref().unwrap().tiles.idle());
        let image = h.render().unwrap();
        assert_eq!(
            image.get_pixel(points[0].x as u32, points[0].y as u32).0,
            crate::review::palette(false)[5]
        );
        drop(h);
        std::fs::remove_dir_all(dir).unwrap();
    }

    /// 两种软件的分割结果文件同名：各起名字后一起导入，切换着看，改颜色、改成填充。
    #[test]
    fn several_segmentations_and_colors() {
        let _lang = language::lock_english();
        let dir = std::env::temp_dir().join(format!("isov-viewer-cells-{}", std::process::id()));
        std::fs::create_dir_all(dir.join("other")).unwrap();
        let (gem, cells) = data(&dir);
        // 另一套只有一个细胞，正好是第一套漏掉的 CD3D 那块。
        let other = dir.join("other/cells.geojson");
        let ring = "[[39,15],[53,15],[53,45],[39,45],[39,15]]";
        std::fs::write(
            &other,
            format!(r#"[{{"id":1,"geometry":{{"type":"Polygon","coordinates":[{ring}]}}}}]"#),
        )
        .unwrap();
        let start = Start {
            file: Some(gem),
            genes: vec!["nope".into(), "CD3D".into()],
            ..Default::default()
        };
        let mut h = Harness::builder()
            .with_size(Vec2::new(1200.0, 800.0))
            .wgpu()
            .build_eframe(|cc| App::new(cc, start).unwrap());
        h.step();
        let dialog = h.state_mut().dialog.as_mut().unwrap();
        dialog.set_cells(cells);
        dialog.set_cells(other.clone());
        assert_eq!(dialog.cell_names(), ["cells", "cells 2"]);
        *dialog.cell_names()[0] = "Same".into();
        *dialog.cell_names()[1] = " Same ".into();
        // 对话框高度变化后要再过一帧才居中。
        h.step();
        h.step();
        h.get_by_label("Import").click();
        settle(&mut h, "refused", |a| a.dialog.as_ref().is_some_and(|d| d.failed()));
        *h.state_mut().dialog.as_mut().unwrap().cell_names()[1] = "Cellpose 3".into();
        // 对话框高度变化后要再过一帧才居中。
        h.step();
        h.step();
        h.get_by_label("Import").click();
        settle(&mut h, "import", |a| a.session.is_some());
        h.state_mut().message = None;

        fn session<'a>(h: &'a mut Harness<'_, App>) -> &'a mut Session {
            h.state_mut().session.as_mut().unwrap()
        }
        let canvas = Rect::from_min_max(Pos2::new(PANEL, 0.0), Pos2::new(1200.0, 800.0));
        let pixel = |h: &mut Harness<'_, App>, um: [f64; 2]| {
            settle(h, "tiles", |a| a.session.as_ref().unwrap().tiles.idle());
            let image = h.render().unwrap();
            let p = session(h).camera.unwrap().to_screen(canvas, um) * h.ctx.pixels_per_point();
            let [r, g, b, _] = image.get_pixel(p.x as u32, p.y as u32).0;
            [r, g, b]
        };
        session(&mut h).layers.density = false;
        assert_eq!(session(&mut h).tiles.file().segmentations, ["Cellpose 3", "Same"]);
        assert_eq!(session(&mut h).tiles.sources()[0].as_deref(), Some("cells.geojson"));

        // 默认只有轮廓，细胞内部是背景。
        let (left, gap) = ([10.0, 9.0], [23.0, 9.0]);
        assert_eq!(
            (pixel(&mut h, left), pixel(&mut h, gap)),
            (display::BACKGROUND, display::BACKGROUND)
        );
        // 换成填充，选纯黄色：填的是这一套的细胞，别处不受影响。
        h.get_by_label("Contour").click();
        h.get_by_label("Mask").click();
        h.step();
        session(&mut h).layers.mask_opacity = 1.0;
        h.get_by_label("Color: Cellpose 3").click();
        h.step();
        h.step();
        h.get_by_label("#FFFF00").click();
        h.step();
        h.key_press(Key::Escape);
        h.step();
        assert_eq!(
            (pixel(&mut h, left), pixel(&mut h, gap)),
            (display::BACKGROUND, [255, 255, 0])
        );
        // 没有轮廓也能指到细胞。
        let at = session(&mut h).camera.unwrap().to_screen(canvas, gap);
        h.hover_at(at);
        h.step();
        h.step();
        assert_eq!(session(&mut h).hover.as_ref().unwrap().1, "1");
        // 换一套：颜色各记各的，显示方式不变。
        h.get_by_label("Same").click();
        h.step();
        assert_eq!(
            (pixel(&mut h, left), pixel(&mut h, gap)),
            ([255; 3], display::BACKGROUND)
        );
        // 半透明的填充。
        session(&mut h).layers.mask_opacity = 0.5;
        assert!(pixel(&mut h, left).iter().all(|v| (120..140).contains(v)));
        // 看全片时每个细胞是一个圆点；这个文件没有存细胞中心，由顶点算出。
        session(&mut h).layers.mask_opacity = 1.0;
        let fit = session(&mut h).camera.unwrap();
        session(&mut h).camera.as_mut().unwrap().scale = 0.25;
        assert_eq!(pixel(&mut h, [10.0, 15.0]), [255; 3]);
        session(&mut h).camera = Some(fit);

        // 基因的颜色用代码指定，并且覆盖在填充上面。
        session(&mut h).add_genes("CD3D, EPCAM");
        h.step();
        h.get_by_label("Color: EPCAM").click();
        h.step();
        h.step();
        let code = || egui::accesskit::Role::TextInput;
        let edit = h.get_all_by_role(code()).last().unwrap();
        edit.click();
        h.step();
        h.key_press_modifiers(egui::Modifiers::COMMAND, Key::A);
        h.step();
        h.get_all_by_role(code()).last().unwrap().type_text("#1030");
        h.step();
        let epcam = |h: &mut Harness<'_, App>| session(h).layers.genes[1].color;
        assert_eq!(epcam(&mut h), display::PALETTE[1]);
        h.get_all_by_role(code()).last().unwrap().type_text("F0");
        h.step();
        h.step();
        assert_eq!(epcam(&mut h), [0x10, 0x30, 0xF0]);
        h.key_press(Key::Escape);
        h.step();
        session(&mut h).layers.mask = false;
        let [r, g, b] = pixel(&mut h, [10.25, 15.25]);
        assert!(b > 120 && b > r + 60 && b > g + 60, "{:?}", [r, g, b]);

        // 追加一套后直接看新的，原来的颜色还在。
        h.get_by_label("Add stain, boundaries, metadata…").click();
        h.step();
        h.step();
        h.state_mut().dialog.as_mut().unwrap().set_cells(other);
        *h.state_mut().dialog.as_mut().unwrap().cell_names()[0] = "Baysor".into();
        h.step();
        h.step();
        h.get_by_label("Add").click();
        settle(&mut h, "add", |a| {
            a.dialog.is_none() && a.session.as_ref().unwrap().tiles.file().segmentations.len() == 3
        });
        let s = session(&mut h);
        assert_eq!(
            (s.layers.cells, &s.layers.cell_colors[..]),
            (Some(0), &[None, Some([255, 255, 0]), None][..])
        );
        assert!(!s.layers.contour && s.layers.genes[1].color == [0x10, 0x30, 0xF0]);
        drop(h);
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn drop_atera_example_and_import_molecules() {
        let _lang = language::lock_english();
        let example = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/atera/Atera-Breast-FF");
        let root = std::env::temp_dir().join(format!("isov-atera-drop-{}", std::process::id()));
        let dir = root.join("sample");
        std::fs::create_dir(&root).unwrap();
        std::fs::create_dir(&dir).unwrap();
        std::fs::create_dir(dir.join("morphology_2d")).unwrap();
        for path in [
            "experiment.spatial",
            "transcripts.zarr.zip",
            "cells.zarr.zip",
            "morphology_2d/ch0000_dapi.ome.tif",
        ] {
            std::fs::copy(example.join(path), dir.join(path)).unwrap();
        }
        let mut h = Harness::builder()
            .with_size(Vec2::new(1200., 850.))
            .wgpu()
            .build_eframe(|cc| App::new(cc, Start::default()).unwrap());
        h.input_mut().dropped_files.push(egui::DroppedFile {
            path: Some(dir.clone()),
            ..Default::default()
        });
        h.step();
        h.input_mut().dropped_files.clear();
        h.run();
        h.get_by_label("Recognized as Atera (Zarr v6)");
        h.get_by_label("ch0000_dapi.ome.tif");
        h.get_by_label("cells.zarr.zip");
        h.get_by_label("Includes cell and nucleus outlines");
        h.get_by_label("Keep transcript IDs and metadata").click();
        h.run();
        h.get_by_label("Import").click();
        h.step();
        settle(&mut h, "Atera example import", |a| a.session.is_some());
        let file = h.state().session.as_ref().unwrap().tiles.file();
        assert_eq!(file.platform, "atera");
        assert_eq!(file.transcripts.as_ref().unwrap().count(), 62_179);
        assert_eq!(file.total_count, 62_179);
        assert_eq!(file.images.len(), 1);
        assert_eq!(file.segmentations, ["cells", "cells_nuclei"]);
        assert_eq!(file.segmentation("cells").unwrap().n_cells(), 10);
        assert_eq!(file.segmentation("cells_nuclei").unwrap().n_cells(), 10);
        assert_eq!(file.pixel_transform.unwrap().0[0], 0.21249222);
        drop(h);
        std::fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn drop_sample_collection_and_import_without_overwriting() {
        let _lang = language::lock_english();
        let dir = std::env::temp_dir().join(format!("isov-folder-drop-{}", std::process::id()));
        std::fs::create_dir(&dir).unwrap();
        for name in ["Lung1", "Lung2"] {
            let sample = dir.join(name);
            std::fs::create_dir(&sample).unwrap();
            std::fs::write(sample.join("tx_file.csv"), "x_global_px,y_global_px,target\n-10,3,A\n").unwrap();
            std::fs::write(
                sample.join("polygons.csv"),
                "fov,cellID,x_global_px,y_global_px\n1,7,-12,0\n1,7,-8,0\n1,7,-10,7\n",
            )
            .unwrap();
            std::fs::write(sample.join("metadata_file.csv"), "fov,cell_ID,kind\n1,7,alpha\n").unwrap();
        }
        let existing = dir.join("Lung2.isov");
        std::fs::write(&existing, "keep").unwrap();
        let mut h = Harness::builder()
            .with_size(Vec2::new(1100., 740.))
            .wgpu()
            .build_eframe(|cc| App::new(cc, Start::default()).unwrap());
        h.input_mut().dropped_files.push(egui::DroppedFile {
            path: Some(dir.clone()),
            ..Default::default()
        });
        h.step();
        h.input_mut().dropped_files.clear();
        h.run();
        h.get_by_role(egui::accesskit::Role::ComboBox).click();
        h.run();
        h.get_by_label("Lung2").click();
        // 选定样本后出现图层与注释，等滚动区域和居中的对话框完成布局。
        h.run();
        h.get_by_label("Lung2 (2).isov");
        h.get_by_label("Import").click();
        h.step();
        assert!(
            !h.state().dialog.as_ref().is_some_and(Dialog::accepts_input),
            "import did not start"
        );
        settle(&mut h, "folder import", |a| a.session.is_some());
        let file = h.state().session.as_ref().unwrap().tiles.file();
        assert_eq!(file.sample, "Lung2");
        assert_eq!(file.path(), dir.join("Lung2 (2).isov"));
        assert_eq!(file.metadata_names("polygons").unwrap(), ["kind"]);
        assert_eq!(std::fs::read_to_string(existing).unwrap(), "keep");
        // 在搜索结果上按下并松开鼠标后，新添加的图层应保持显示。
        h.state_mut().message = None;
        h.step();
        let search = egui::accesskit::Role::TextInput;
        h.get_by_role(search).click();
        h.step();
        h.get_by_role(search).type_text("A");
        h.step();
        h.get_by_label("A").click();
        h.step();
        let genes = &h.state().session.as_ref().unwrap().layers.genes;
        assert_eq!(genes.len(), 1);
        assert!(genes[0].visible);
        drop(h);
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// 保存视野后重新打开，设置和画面都与保存时相同；数据文件和视野一起挪走也一样。
    #[test]
    fn saved_view_reopens_as_it_was() {
        let _lang = language::lock_english();
        let dir = std::env::temp_dir().join(format!("isov-viewer-view-{}", std::process::id()));
        let (old, new) = (dir.join("old"), dir.join("new"));
        std::fs::create_dir_all(&old).unwrap();
        std::fs::create_dir_all(&new).unwrap();
        let (gem, cells) = data(&old);
        std::fs::write(old.join("obs.csv"), "cell_id,cluster\n71,1\n72,2\n").unwrap();
        let ring = "[[39,15],[53,15],[53,45],[39,45],[39,15]]";
        let other = old.join("other.geojson");
        std::fs::write(&other, format!(r#"[{{"id":1,"geometry":{{"type":"Polygon","coordinates":[{ring}]}}}}]"#)).unwrap();
        let mut job = isov_import::Job::new(gem, old.join("s.isov"));
        job.cells = vec![isov_import::Layer::new(cells), isov_import::Layer::new(other)];
        job.metadata = vec![isov_import::Metadata { path: old.join("obs.csv"), layer: Some("cells".into()) }];
        isov_import::run(&job, &isov_core::Progress::none()).unwrap();

        let open = |start: Start| {
            Harness::builder()
                .with_size(Vec2::new(1200.0, 800.0))
                .wgpu()
                .build_eframe(|cc| App::new(cc, start).unwrap())
        };
        let file = |p: PathBuf| Start { file: Some(p), ..Default::default() };
        let idle = |a: &App| a.session.as_ref().is_some_and(|s| s.tiles.idle());
        let mut h = open(file(job.output.clone()));
        let s = h.state_mut().session.as_mut().unwrap();
        s.add_genes("T: CD3D, VIM");
        s.add_genes("EPCAM");
        (s.layers.genes[0].color, s.layers.genes[1].visible) = ([255, 0, 0], false);
        s.show_cells(Some(0));
        s.layers.overlay = Some(1);
        s.layers.cell_colors[1] = Some([0, 255, 255]);
        (s.layers.density, s.layers.mark_scale, s.layers.mask_opacity) = (false, 1.5, 0.75);
        // 只有两个细胞，编号被当成了数值：改按分类看，再隐藏其中一类。
        s.color_by(Some(Column { layer: 0, index: 0, flipped: true }));
        (s.angle, s.goto) = (30.0, Some(([20.0, 15.0], 36.0)));
        settle(&mut h, "tiles", idle);
        let s = h.state_mut().session.as_mut().unwrap();
        let hide = match &s.tiles.loaded_coloring(Column { layer: 0, index: 0, flipped: true }).unwrap().legend {
            Legend::Labels(l) => l.iter().position(|l| l.0 == "2"),
            Legend::Range(_) => None,
        };
        let colors = s.layers.colors.as_mut().unwrap();
        colors.hidden.extend(hide);
        assert_eq!(colors.hidden.len(), 1);
        colors.lut = None;
        settle(&mut h, "tiles", idle);
        let saved = h.state().session.as_ref().unwrap().view().unwrap();
        let before = h.render().unwrap();
        saved.write(&new.join("v.json")).unwrap();
        assert_eq!((saved.file.is_absolute(), saved.size_um.round()), (true, 36.0));
        drop(h);
        std::fs::rename(&job.output, new.join("s.isov")).unwrap();

        let mut h = open(file(new.join("v.json")));
        settle(&mut h, "reopen", idle);
        assert!(h.state().message.is_none(), "{:?}", h.state().message);
        let again = h.state().session.as_ref().unwrap().view().unwrap();
        assert_eq!(again, View { file: new.join("s.isov"), ..saved.clone() });
        let after = h.render().unwrap();
        let differ = before.pixels().zip(after.pixels()).filter(|(a, b)| a != b).count();
        assert_eq!((before.dimensions(), differ), (after.dimensions(), 0));

        // 命令行的选项加在视野之上；换了边界图层，原来的着色就不适用了。
        drop(h);
        let start = Start { cells: Some("other".into()), center: Some([10.0, 12.0]), ..file(new.join("v.json")) };
        let mut h = open(start);
        settle(&mut h, "override", idle);
        let v = h.state().session.as_ref().unwrap().view().unwrap();
        assert_eq!((v.center_um, v.size_um.round(), v.rotate_degrees), ([10.0, 12.0], 36.0, 30.0));
        assert_eq!((v.cells, v.overlay, v.color_by), (Some(Some("other".into())), None, None));

        // 已经打开的文件，拖入别处的视野也能对上；缺的内容逐条指出，其余照常恢复。
        let mut edited = saved.clone();
        edited.file = "/gone/s.isov".into();
        edited.genes[0].genes.push("NOPE".into());
        edited.overlay = Some("StarDist".into());
        edited.write(&dir.join("edited.json")).unwrap();
        let drop_in = |h: &mut Harness<'_, App>, path: PathBuf| {
            h.input_mut().dropped_files.push(egui::DroppedFile { path: Some(path), ..Default::default() });
            h.step();
            h.input_mut().dropped_files.clear();
        };
        drop_in(&mut h, dir.join("edited.json"));
        let text = h.state().message.as_ref().unwrap().1.clone();
        assert!(text.contains("NOPE") && text.contains("StarDist"), "{text}");
        settle(&mut h, "partial", idle);
        let v = h.state().session.as_ref().unwrap().view().unwrap();
        assert_eq!((v.genes, v.overlay, v.color_by), (saved.genes, None, saved.color_by));

        // 找不到数据时说明原因，原来打开的文件不受影响。
        h.state_mut().message = None;
        edited.file = "/gone/other.isov".into();
        edited.write(&dir.join("edited.json")).unwrap();
        drop_in(&mut h, dir.join("edited.json"));
        assert!(h.state().message.as_ref().unwrap().1.contains("/gone/other.isov"));
        assert!(h.state().session.is_some());
        drop(h);
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// 从导入到看到漏分的细胞，走一遍用户的完整流程。
    #[test]
    fn import_then_inspect() {
        let _lang = language::lock_english();
        let dir = std::env::temp_dir().join(format!("isov-viewer-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let (gem, cells) = data(&dir);
        let start = Start {
            file: Some(gem),
            ..Default::default()
        };
        let mut h = Harness::builder()
            .with_size(Vec2::new(1200.0, 800.0))
            .wgpu()
            .build_eframe(|cc| App::new(cc, start).unwrap());
        h.step();
        h.state_mut().dialog.as_mut().unwrap().set_cells(cells);
        // 对话框高度变化后要再过一帧才居中。
        h.step();
        h.step();
        h.get_by_label("Import").click();
        settle(&mut h, "import", |a| a.session.is_some());
        h.state_mut().message = None;
        settle(&mut h, "tiles", |a| a.session.as_ref().unwrap().tiles.idle());

        // 输入片段并回车，选中的是建议里的第一个。
        let edit = || egui::accesskit::Role::TextInput;
        h.get_by_role(edit()).click();
        h.step();
        h.get_by_role(edit()).type_text("cd3");
        h.step();
        h.key_press(Key::Enter);
        h.step();
        // 一次粘贴多个名字，未知的要指出来。
        h.get_by_role(edit()).type_text("epcam, nope");
        h.step();
        h.key_press(Key::Enter);
        h.step();
        let s = h.state().session.as_ref().unwrap();
        let names: Vec<&str> = s
            .layers
            .genes
            .iter()
            .map(|l| s.tiles.file().genes[l.genes[0] as usize].name.as_str())
            .collect();
        assert_eq!(
            (names, s.unknown.as_slice()),
            (vec!["CD3D", "EPCAM"], &["nope".to_owned()][..])
        );

        // 画布占据面板右侧。指到左边的细胞能看到编号，指到 CD3D 那里则不属于任何细胞。
        let canvas = Rect::from_min_max(Pos2::new(272.0, 0.0), Pos2::new(1200.0, 800.0));
        settle(&mut h, "tiles", |a| a.session.as_ref().unwrap().tiles.idle());
        let camera = h.state().session.as_ref().unwrap().camera.unwrap();
        let cell_at = |h: &mut Harness<'_, App>, um: [f64; 2]| {
            h.hover_at(camera.to_screen(canvas, um));
            h.step();
            h.step();
            h.state()
                .session
                .as_ref()
                .unwrap()
                .hover
                .as_ref()
                .map(|(_, id)| id.clone())
        };
        assert_eq!(cell_at(&mut h, [10.0, 15.0]).as_deref(), Some("71"));
        assert_eq!(cell_at(&mut h, [23.5, 15.0]), None);
        assert_eq!(cell_at(&mut h, [32.0, 15.0]).as_deref(), Some("72"));

        // 像素核对：CD3D 处是它的颜色，按住空格后边界消失。
        let image = h.render().unwrap();
        let k = h.ctx.pixels_per_point();
        let px = |image: &image::RgbaImage, um: [f64; 2]| {
            let p = camera.to_screen(canvas, um);
            image.get_pixel((p.x * k) as u32, (p.y * k) as u32).0
        };
        let [r, g, b, _] = px(&image, [23.75, 15.25]);
        assert!(g > 150 && g > r + 60 && g > b + 60, "{:?}", [r, g, b]);
        // 指针在右边的细胞里，它的轮廓是蓝色高亮；左边的是普通白线。
        assert_eq!(px(&image, [27.5, 12.0]), [0x60, 0xA5, 0xFA, 255]);
        let edge = [2.5, 12.0];
        assert!(px(&image, edge)[0] > 150, "{:?}", px(&image, edge));
        h.key_down(Key::Space);
        h.step();
        let hidden = h.render().unwrap();
        assert!(px(&hidden, edge)[0] < 60, "{:?}", px(&hidden, edge));
        h.key_up(Key::Space);

        // 滚轮放大后，F 回到全片。
        h.event(egui::Event::MouseWheel {
            unit: egui::MouseWheelUnit::Line,
            delta: Vec2::new(0.0, 3.0),
            phase: egui::TouchPhase::Move,
            modifiers: Default::default(),
        });
        h.step();
        assert!(h.state().session.as_ref().unwrap().camera.unwrap().scale > camera.scale * 1.5);
        h.key_press(Key::F);
        h.step();
        assert_eq!(h.state().session.as_ref().unwrap().camera.unwrap().scale, camera.scale);
        drop(h);
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
