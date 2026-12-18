//! 主界面：左侧图层面板，右侧画布。

use std::path::{Path, PathBuf};
use std::sync::Arc;

use anyhow::{Context, Result};
use eframe::egui::{self, Color32, CornerRadius, FontId, Key, Pos2, Rect, RichText, Sense, Stroke, Vec2};
use eframe::egui_wgpu;
use isov_core::lang::tr;
use isov_core::{Capture, Problem, IsovFile, SpotShape, display};

use crate::Start;
use crate::canvas::{self, Camera, GeneLayer, Hover, Layers, Shown};
use crate::gpu::Gpu;
use crate::import::{Dialog, Outcome, primary};
use crate::tiles::Tiles;

pub const ACCENT: Color32 = Color32::from_rgb(0x1F, 0x5F, 0xBF);
const BACKGROUND: Color32 = Color32::from_rgb(display::BACKGROUND[0], display::BACKGROUND[1], display::BACKGROUND[2]);

struct Session {
    tiles: Tiles,
    layers: Layers,
    camera: Option<Camera>,
    query: String,
    unknown: Vec<String>,
    next_color: usize,
    hover: Option<(Hover, String)>,
    /// 打开后要去的位置和视野高度。
    goto: Option<([f64; 2], f64)>,
}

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
        Self { script: Default::default(), started: None, last: std::time::Instant::now(), frames: Vec::new(), whole: None, canvas: [0; 2] }
    }

    /// 绘制前调用，移动视野。返回是否已经全部测完。
    fn step(&mut self, s: &mut Session) -> bool {
        let Some(now) = s.camera else { return false };
        if self.whole.is_none() {
            if !s.tiles.idle() {
                return false;
            }
            self.whole = Some(now);
            let at = |um_per_px: f64| Camera { scale: 1.0 / um_per_px, ..now };
            self.script = [("pan_whole", now), ("pan_1um_per_px", at(1.0)), ("pan_0.1um_per_px", at(0.1)), ("zoom", now)].into();
        }
        let Some(&(name, from)) = self.script.front() else { return true };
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
        self.frames.push(((time - self.last).as_secs_f64() * 1000.0, !s.tiles.idle()));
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
            Camera { scale: from.scale * (10.0 / from.scale).powf(k), ..from }
        } else {
            // 每秒移动 800 个逻辑像素，走圆弧，始终留在组织内。
            let r = 1200.0 / from.scale;
            let a = t * 800.0 / 1200.0;
            Camera { center: [from.center[0] + r * a.sin(), from.center[1] + r * (1.0 - a.cos())], ..from }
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
    let Some(bytes) = candidates.iter().find_map(|p| std::fs::read(p).ok()) else { return };
    let mut fonts = egui::FontDefinitions::default();
    fonts.font_data.insert("cjk".into(), Arc::new(egui::FontData::from_owned(bytes)));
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
        for w in [&mut s.visuals.widgets.inactive, &mut s.visuals.widgets.hovered, &mut s.visuals.widgets.active] {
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
                s.add_genes(&start.genes.join(","));
                s.goto = start.center.map(|c| (c, start.size.unwrap_or(100.0)));
            }
        }
        Ok(app)
    }

    /// 打开 iSOV 文件；如果是平台原始数据，转到导入。
    fn open(&mut self, path: &Path, ctx: &egui::Context) {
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

    fn pick_file(&mut self, ctx: &egui::Context) {
        if let Some(p) = rfd::FileDialog::new().add_filter("iSOV", &["isov"]).pick_file() {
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
        let idle = self.session.as_ref().is_none_or(|s| s.camera.is_some() && s.tiles.idle());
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
            && self.dialog.is_none()
        {
            self.open(&path, &ctx);
        }
        let (mut open, mut import, mut add) = (false, false, false);
        if let Some(s) = &mut self.session {
            // 在 begin_frame 之前：此时 idle 说的是上一帧画出来时是否完整。
            if let Some(b) = &mut self.bench {
                ctx.request_repaint();
                let size = (ctx.content_rect().size() - Vec2::new(272.0, 0.0)) * ctx.pixels_per_point();
                b.canvas = [size.x as u32, size.y as u32];
                if b.step(s) {
                    ctx.send_viewport_cmd(egui::ViewportCommand::Close);
                    self.bench = None;
                }
            }
            s.tiles.begin_frame();
            let panel = egui::Panel::left("layers").resizable(false).exact_size(272.0);
            panel.frame(egui::Frame::side_top_panel(ui.style()).inner_margin(14)).show(ui, |ui| {
                ui.horizontal(|ui| {
                    open = ui.button(tr("打开…", "Open…")).clicked();
                    import = ui.button(tr("导入数据…", "Import…")).clicked();
                });
                ui.add_space(4.0);
                egui::ScrollArea::vertical().show(ui, |ui| add = s.panel(ui));
            });
            egui::CentralPanel::default().frame(egui::Frame::new().fill(BACKGROUND)).show(ui, |ui| s.canvas(ui, &self.gpu));
            s.tiles.end_frame();
            if let Some(e) = s.tiles.error.take() {
                self.message = Some((tr("读取数据出错", "Failed to read the data").into(), e));
            }
        } else {
            egui::CentralPanel::default().show(ui, |ui| {
                ui.vertical_centered(|ui| {
                    ui.add_space(ui.available_height() * 0.32);
                    ui.label(RichText::new(tr("检查细胞分割", "Check cell segmentation")).size(26.0));
                    ui.add_space(6.0);
                    ui.weak(tr(
                        "把原始表达、核染色和细胞边界叠在一起看。可以直接把文件拖进来。",
                        "Raw expression, nuclear stain and cell boundaries in one view. You can drop a file here.",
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
            self.dialog = Some(Dialog::add(s.tiles.file().path().to_owned()));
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

/// 成像平台数的是转录本，测序平台数的是 UMI。
fn amount(file: &IsovFile, n: u64) -> String {
    let point = file.geometry.spot_shape == SpotShape::Point;
    format!("{} {}", thousands(n), if point { tr("个转录本", "transcripts") } else { "UMI" })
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
        };
        Ok(Self {
            tiles: Tiles::new(file, gpu, ctx)?,
            layers,
            camera: None,
            query: String::new(),
            unknown: Vec::new(),
            next_color: 0,
            hover: None,
            goto: None,
        })
    }

    /// 接受用逗号、空格或换行分隔的多个基因名。
    fn add_genes(&mut self, text: &str) {
        self.unknown.clear();
        for name in text.split([',', '，', '、', ';', ' ', '\n', '\t']).map(str::trim).filter(|s| !s.is_empty()) {
            match self.tiles.file().find_gene(name) {
                Some(g) => self.add_gene(g),
                None => self.unknown.push(name.to_owned()),
            }
        }
    }

    fn add_gene(&mut self, gene: u32) {
        if let Some(l) = self.layers.genes.iter_mut().find(|l| l.gene == gene) {
            l.visible = true;
            return;
        }
        // 优先用没人用的颜色，这样删掉再加不会撞色。
        let n = display::PALETTE.len();
        let free = (0..n).find(|c| self.layers.genes.iter().all(|l| l.color != *c));
        let color = free.unwrap_or(self.next_color % n);
        self.next_color += 1;
        self.layers.genes.push(GeneLayer { gene, color, visible: true });
    }

    /// 返回是否点了“添加图层”。
    fn panel(&mut self, ui: &mut egui::Ui) -> bool {
        let mut add = false;
        let file = self.tiles.file();
        ui.label(RichText::new(&file.sample).strong().size(15.0));
        let [w, h] = file.size_um().map(|v| v / 1000.0);
        let platform = match file.platform.as_str() {
            "stereo-seq" => "Stereo-seq",
            "visium-hd" => "Visium HD",
            "spot-matrix" => tr("捕获点矩阵", "Spot matrix"),
            "transcripts" => tr("转录本坐标", "Transcripts"),
            other => other,
        };
        ui.weak(format!("{platform} · {w:.1} × {h:.1} mm"));
        ui.separator();

        ui.label(RichText::new(tr("基因", "Genes")).strong());
        self.gene_search(ui);
        self.gene_list(ui);
        if !self.layers.genes.is_empty() {
            ui.horizontal(|ui| {
                ui.label(tr("点大小", "Dot size"));
                ui.add(egui::Slider::new(&mut self.layers.mark_scale, 0.5..=4.0).logarithmic(true).show_value(false));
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
                ui.add(egui::Slider::new(&mut self.layers.image_gain, 0.25..=8.0).logarithmic(true).show_value(false));
            });
        }
        ui.checkbox(&mut self.layers.density, tr("全部基因的总表达", "Total expression of all genes"));
        ui.separator();

        ui.label(RichText::new(tr("细胞边界", "Cell boundaries")).strong());
        for (i, name) in file.segmentations.iter().enumerate() {
            let mut on = self.layers.cells == Some(i as u32);
            if ui.checkbox(&mut on, name).changed() {
                self.layers.cells = on.then_some(i as u32);
            }
        }
        if self.layers.cells.is_some() {
            ui.weak(tr("按住空格可临时隐藏边界", "Hold Space to hide boundaries"));
        } else if file.segmentations.is_empty() {
            ui.weak(tr("这个文件还没有细胞边界", "This file has no cell boundaries yet"));
        }
        ui.add_space(6.0);
        add |= ui.button(tr("添加染色图或边界…", "Add stain or boundaries…")).clicked();
        add
    }

    fn gene_search(&mut self, ui: &mut egui::Ui) {
        let hint = tr("输入基因名，如 CD3D, TRAC", "Gene names, e.g. CD3D, TRAC");
        let edit = ui.add(egui::TextEdit::singleline(&mut self.query).hint_text(hint).desired_width(f32::INFINITY));
        let enter = edit.lost_focus() && ui.input(|i| i.key_pressed(Key::Enter));
        let q = self.query.trim().to_uppercase();
        let many = q.contains([',', '，', '、', ' ']);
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
                    let r = ui.add(egui::Button::new(&gene.name).frame(false));
                    ui.weak(amount(self.tiles.file(), gene.total));
                    r
                });
                // 用按下而不是松开判断：按下时输入框失去焦点，列表随即消失。
                if row.inner.is_pointer_button_down_on() {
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
            self.add_gene(g);
            self.query.clear();
            self.unknown.clear();
        }
        if !self.unknown.is_empty() {
            let text = format!("{} {}", tr("没有这些基因：", "Not in this file:"), self.unknown.join(", "));
            ui.label(RichText::new(text).color(ui.visuals().error_fg_color));
        }
    }

    fn gene_list(&mut self, ui: &mut egui::Ui) {
        let mut remove = None;
        for (i, l) in self.layers.genes.iter_mut().enumerate() {
            let g = &self.tiles.file().genes[l.gene as usize];
            ui.horizontal(|ui| {
                let [r, gr, b] = display::PALETTE[l.color % display::PALETTE.len()];
                let (rect, dot) = ui.allocate_exact_size(Vec2::splat(18.0), Sense::click());
                let color = Color32::from_rgb(r, gr, b);
                if l.visible {
                    ui.painter().circle(rect.center(), 6.5, color, Stroke::new(1.0, Color32::from_black_alpha(90)));
                } else {
                    ui.painter().circle_stroke(rect.center(), 6.0, Stroke::new(1.5, Color32::GRAY));
                }
                dot.widget_info(|| egui::WidgetInfo::selected(egui::WidgetType::Checkbox, true, l.visible, &g.name));
                let name = ui.add(egui::Button::new(&g.name).frame(false));
                if dot.clicked() || name.on_hover_text(tr("点击显示或隐藏", "Click to show or hide")).clicked() {
                    l.visible = !l.visible;
                }
                ui.weak(amount(self.tiles.file(), g.total));
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    if ui.add(egui::Button::new("×").frame(false)).on_hover_text(tr("移除", "Remove")).clicked() {
                        remove = Some(i);
                    }
                });
            });
        }
        if let Some(i) = remove {
            self.layers.genes.remove(i);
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
            ui.memory_mut(|m| if let Some(id) = m.focused() { m.surrender_focus(id) });
        }
        let file = self.tiles.file();
        let whole = Camera::fit(file.geometry.origin_um, file.size_um(), rect.size());
        let mut camera = match (self.goto.take(), self.camera) {
            (Some((center, size)), _) => Camera { center, scale: rect.height() as f64 / size },
            (None, Some(c)) => c,
            (None, None) => whole,
        };
        let range = [whole.scale * 0.4, 400.0];
        self.navigate(ui, &response, rect, &mut camera, whole, range);
        self.camera = Some(camera);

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
    }

    fn navigate(&self, ui: &egui::Ui, r: &egui::Response, rect: Rect, c: &mut Camera, whole: Camera, range: [f64; 2]) {
        if r.dragged() {
            c.pan(r.drag_delta());
        }
        if let Some(at) = r.hover_pos() {
            ui.input(|i| {
                let pinch = i.zoom_delta() as f64;
                if pinch != 1.0 {
                    c.zoom(rect, at, pinch, range);
                }
                for e in &i.events {
                    if let egui::Event::MouseWheel { unit, delta, modifiers, .. } = e {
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
            let known = self.hover.as_ref().filter(|(o, _)| o.cell == h.cell).map(|(_, id)| id.clone());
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
            let pts: Vec<Pos2> = h.outline.iter().map(|p| camera.to_screen(rect, p.map(|v| v as f64))).collect();
            painter.add(egui::Shape::closed_line(pts, Stroke::new(2.5, Color32::from_rgb(0x60, 0xA5, 0xFA))));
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
        if let Some((_, id)) = &self.hover {
            parts.push(format!("{} {id}", tr("细胞", "Cell")));
        }
        if self.layers.genes.iter().any(|l| l.visible) {
            parts.push(if bin <= native {
                tr("原始分辨率", "Native resolution").to_owned()
            } else {
                format!("{} {bin:.1} μm", tr("表达合并为", "Expression binned to"))
            });
        }
        if shown.cells_too_small {
            parts.push(tr("放大后显示细胞边界", "Zoom in to see cell boundaries").to_owned());
        }
        if !parts.is_empty() {
            tag(parts.join("   "), egui::Align2::LEFT_BOTTOM, rect.left_bottom() + Vec2::new(12.0, -12.0));
        }

        let um = display::nice_length(140.0 / camera.scale);
        let len = (um * camera.scale) as f32;
        let text = if um >= 1000.0 { format!("{} mm", um / 1000.0) } else { format!("{um} μm") };
        let end = rect.right_bottom() + Vec2::new(-20.0, -20.0);
        let back = Rect::from_min_max(end - Vec2::new(len.max(48.0) + 8.0, 26.0), end + Vec2::new(8.0, 8.0));
        painter.rect_filled(back, 5.0, Color32::from_black_alpha(170));
        painter.line_segment([end - Vec2::new(len, 0.0), end], Stroke::new(2.5, Color32::WHITE));
        painter.text(end - Vec2::new(len / 2.0, 5.0), egui::Align2::CENTER_BOTTOM, text, font, Color32::WHITE);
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
            format!(r#"{{"type":"Feature","id":{id},"geometry":{{"type":"Polygon","coordinates":[[[{a},15],[{b},15],[{b},45],[{a},45],[{a},15]]]}}}}"#)
        };
        let cells = format!(r#"{{"type":"FeatureCollection","features":[{},{}]}}"#, square(71, 5, 35), square(72, 55, 75));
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

    /// 从导入到看到漏分的细胞，走一遍用户的完整流程。
    #[test]
    fn import_then_inspect() {
        isov_core::lang::set_chinese(false);
        let dir = std::env::temp_dir().join(format!("isov-viewer-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let (gem, cells) = data(&dir);
        let start = Start { file: Some(gem), ..Default::default() };
        let mut h = Harness::builder()
            .with_size(Vec2::new(1200.0, 800.0))
            .wgpu()
            .build_eframe(|cc| App::new(cc, start).unwrap());
        h.step();
        h.state_mut().dialog.as_mut().unwrap().set_cells(cells);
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
        let names: Vec<&str> = s.layers.genes.iter().map(|l| s.tiles.file().genes[l.gene as usize].name.as_str()).collect();
        assert_eq!((names, s.unknown.as_slice()), (vec!["CD3D", "EPCAM"], &["nope".to_owned()][..]));

        // 画布占据面板右侧。指到左边的细胞能看到编号，指到 CD3D 那里则不属于任何细胞。
        let canvas = Rect::from_min_max(Pos2::new(272.0, 0.0), Pos2::new(1200.0, 800.0));
        settle(&mut h, "tiles", |a| a.session.as_ref().unwrap().tiles.idle());
        let camera = h.state().session.as_ref().unwrap().camera.unwrap();
        let cell_at = |h: &mut Harness<'_, App>, um: [f64; 2]| {
            h.hover_at(camera.to_screen(canvas, um));
            h.step();
            h.step();
            h.state().session.as_ref().unwrap().hover.as_ref().map(|(_, id)| id.clone())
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
