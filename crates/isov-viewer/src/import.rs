//! 导入对话框。所有准备工作都在界面里完成，用户不接触命令行。

use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex};

use anyhow::Result;
use eframe::egui::{self, Color32, RichText};
use isov_core::lang::tr;
use isov_core::{Cancelled, Problem, Progress};
use isov_import::{Detected, Job, Layer, Metadata, Notes, Placement};

const IMAGES: &[&str] = &["tif", "tiff", "png", "jpg", "jpeg"];
const TABLES: &[&str] = &["csv", "tsv", "txt", "gz", "parquet"];
const CELLS: &[&str] = &["tif", "tiff", "geojson", "json", "gef", "csv", "parquet", "gz"];

enum Target {
    New { input: Option<PathBuf>, found: Option<Result<Detected, Problem>>, output: Option<PathBuf> },
    /// 文件，以及正在看的边界图层。
    Add(PathBuf, Option<String>),
}

struct Running {
    state: Arc<Mutex<(String, f32)>>,
    cancel: Arc<AtomicBool>,
    result: Arc<Mutex<Option<Result<Notes>>>>,
}

pub struct Dialog {
    target: Target,
    sample: String,
    pitch_um: f64,
    image: Option<PathBuf>,
    cells: Option<PathBuf>,
    metadata: Option<PathBuf>,
    manual: bool,
    um_per_px: f64,
    offset_um: [f64; 2],
    running: Option<Running>,
    error: Option<(String, String)>,
}

pub enum Outcome {
    Open,
    Close,
    /// 完成，附带要打开的文件和说明。
    Done(PathBuf, Notes),
}

fn describe(e: &anyhow::Error) -> (String, String) {
    (format!("{e:#}"), e.downcast_ref::<Problem>().map_or(String::new(), |p| p.hint.clone()))
}

impl Dialog {
    fn with(target: Target) -> Self {
        Self {
            target,
            sample: String::new(),
            pitch_um: isov_import::BMK_S3000_PITCH_UM,
            image: None,
            cells: None,
            metadata: None,
            manual: false,
            um_per_px: 0.5,
            offset_um: [0.0; 2],
            running: None,
            error: None,
        }
    }

    pub fn new(input: Option<PathBuf>) -> Self {
        let mut d = Self::with(Target::New { input: None, found: None, output: None });
        if let Some(p) = input {
            d.set_input(p);
        }
        d
    }

    /// 给已打开的文件追加图层。
    pub fn add(file: PathBuf, layer: Option<String>) -> Self {
        Self::with(Target::Add(file, layer))
    }

    fn set_input(&mut self, path: PathBuf) {
        let Target::New { input, found, output } = &mut self.target else { return };
        let hit = isov_import::detect(&path).map_err(|e| {
            e.downcast::<Problem>().unwrap_or_else(|e| Problem::new("failed", format!("{e:#}"), String::new()))
        });
        if let Ok(d) = &hit {
            self.sample = d.sample.clone();
            self.cells = d.cells.first().cloned();
            // Visium HD 的矩阵在输出目录深处，结果放在用户选择的位置旁边更好找。
            let dir = path.parent().unwrap_or(Path::new("."));
            *output = Some(dir.join(format!("{}.isov", d.sample)));
        }
        (*input, *found, self.error) = (Some(path), Some(hit), None);
    }

    #[cfg(test)]
    pub fn set_cells(&mut self, path: PathBuf) {
        self.cells = Some(path);
    }

    #[cfg(test)]
    pub fn set_metadata(&mut self, path: PathBuf) {
        self.metadata = Some(path);
    }

    fn start(&mut self, ctx: &egui::Context) {
        let placement = self.manual.then_some(Placement { um_per_px: self.um_per_px, offset_um: self.offset_um });
        let layer = |p: &Option<PathBuf>| -> Vec<Layer> {
            p.iter().map(|p| Layer { placement, ..Layer::new(p.clone()) }).collect()
        };
        let (images, cells) = (layer(&self.image), layer(&self.cells));
        // 同时添加的边界优先，否则对应正在看的那个。
        let current = match &self.target {
            Target::Add(_, layer) if cells.is_empty() => layer.clone(),
            _ => None,
        };
        let metadata: Vec<Metadata> = self.metadata.iter().map(|p| Metadata { path: p.clone(), layer: current.clone() }).collect();
        let state = Arc::new(Mutex::new((String::new(), 0.0)));
        let cancel = Arc::new(AtomicBool::new(false));
        let result = Arc::new(Mutex::new(None));
        let progress = {
            let (state, cancel, ctx) = (state.clone(), cancel.clone(), ctx.clone());
            Progress::new(move |stage, f| {
                *state.lock().unwrap() = (stage.to_owned(), f);
                ctx.request_repaint();
                !cancel.load(Ordering::Relaxed)
            })
        };
        let work: Box<dyn FnOnce() -> Result<Notes> + Send> = match &self.target {
            Target::New { input: Some(input), output: Some(output), .. } => {
                let mut job = Job::new(input.clone(), output.clone());
                (job.images, job.cells, job.metadata, job.pitch_um) = (images, cells, metadata, self.pitch_um);
                job.sample = Some(self.sample.trim().to_owned()).filter(|s| !s.is_empty());
                // 保存位置由系统对话框选定，覆盖与否已在那里确认。
                job.overwrite = true;
                Box::new(move || isov_import::run(&job, &progress))
            }
            Target::Add(file, _) => {
                let file = file.clone();
                Box::new(move || isov_import::add_layers(&file, &images, &cells, &metadata, &progress))
            }
            _ => return,
        };
        let (done, ctx) = (result.clone(), ctx.clone());
        std::thread::spawn(move || {
            let r = work();
            *done.lock().unwrap() = Some(r);
            ctx.request_repaint();
        });
        self.error = None;
        self.running = Some(Running { state, cancel, result });
    }

    pub fn show(&mut self, ctx: &egui::Context) -> Outcome {
        if let Some(r) = &self.running {
            let finished = r.result.lock().unwrap().take();
            match finished {
                Some(Ok(notes)) => {
                    let file = match &self.target {
                        Target::New { output, .. } => output.clone().unwrap_or_default(),
                        Target::Add(f, _) => f.clone(),
                    };
                    return Outcome::Done(file, notes);
                }
                Some(Err(e)) => {
                    self.running = None;
                    if e.downcast_ref::<Cancelled>().is_none() {
                        self.error = Some(describe(&e));
                    }
                }
                None => {}
            }
        }
        let mut outcome = Outcome::Open;
        let frame = egui::Frame::popup(&ctx.style_of(egui::Theme::Light)).inner_margin(20);
        let modal = egui::Modal::new("import".into()).frame(frame).show(ctx, |ui| {
            ui.set_width(520.0);
            ui.heading(match self.target {
                Target::New { .. } => tr("导入数据", "Import data"),
                Target::Add(..) => tr("添加染色图、细胞边界或 metadata", "Add a stain image, cell boundaries or metadata"),
            });
            ui.add_space(8.0);
            if let Some(r) = &self.running {
                let (stage, f) = r.state.lock().unwrap().clone();
                ui.label(stage);
                ui.add(egui::ProgressBar::new(f).show_percentage());
                ui.add_space(8.0);
                let stopping = r.cancel.load(Ordering::Relaxed);
                if ui.add_enabled(!stopping, egui::Button::new(tr("取消导入", "Cancel import"))).clicked() {
                    r.cancel.store(true, Ordering::Relaxed);
                }
                return;
            }
            self.form(ui);
            ui.add_space(12.0);
            if let Some((message, hint)) = &self.error {
                ui.label(RichText::new(message).color(ui.visuals().error_fg_color));
                ui.label(hint);
                ui.add_space(8.0);
            }
            ui.horizontal(|ui| {
                let ready = match &self.target {
                    Target::New { found, output, .. } => matches!(found, Some(Ok(_))) && output.is_some(),
                    Target::Add(..) => self.image.is_some() || self.cells.is_some() || self.metadata.is_some(),
                };
                let label = match self.target {
                    Target::New { .. } => tr("开始导入", "Import"),
                    Target::Add(..) => tr("添加", "Add"),
                };
                if ui.add_enabled(ready, primary(label)).clicked() {
                    self.start(ui.ctx());
                }
                if ui.button(tr("关闭", "Close")).clicked() {
                    outcome = Outcome::Close;
                }
            });
        });
        if modal.should_close() && self.running.is_none() {
            outcome = Outcome::Close;
        }
        outcome
    }

    fn form(&mut self, ui: &mut egui::Ui) {
        let mut picked = None;
        egui::Grid::new("import").num_columns(2).spacing([12.0, 10.0]).min_col_width(84.0).show(ui, |ui| {
            if let Target::New { input, found, output } = &mut self.target {
                ui.label(tr("表达数据", "Expression"));
                ui.vertical(|ui| {
                    ui.horizontal(|ui| {
                        if ui.button(tr("选择文件…", "Choose file…")).clicked() {
                            picked = rfd::FileDialog::new().pick_file();
                        }
                        if ui.button(tr("选择文件夹…", "Choose folder…")).clicked() {
                            picked = rfd::FileDialog::new().pick_folder();
                        }
                    });
                    if let Some(p) = input {
                        ui.add(egui::Label::new(p.display().to_string()).truncate());
                    } else {
                        ui.weak(tr(
                            "文件：.gem、.gef、csv、parquet。文件夹：Visium HD、百创 S3000、Xenium",
                            "Files: .gem, .gef, csv, parquet. Folders: Visium HD, BMK S3000, Xenium",
                        ));
                    }
                    match found {
                        Some(Ok(d)) => {
                            ui.label(format!("{} {}", tr("识别为", "Recognized as"), d.platform.label().replace('µ', "μ")));
                        }
                        Some(Err(p)) => {
                            ui.label(RichText::new(&p.message).color(ui.visuals().error_fg_color));
                            ui.label(&p.hint);
                        }
                        None => {}
                    }
                });
                ui.end_row();
                if let Some(Ok(d)) = found {
                    ui.label(tr("样本名", "Sample"));
                    ui.add(egui::TextEdit::singleline(&mut self.sample).desired_width(260.0));
                    ui.end_row();
                    if d.platform.needs_pitch() {
                        ui.label(tr("捕获点间距", "Spot spacing"));
                        ui.horizontal(|ui| {
                            ui.add(egui::DragValue::new(&mut self.pitch_um).range(0.05..=200.0).speed(0.05).suffix(" μm"));
                            ui.weak(tr("相邻点的中心距，S3000 为 3.5", "center to center; 3.5 for S3000"));
                        });
                        ui.end_row();
                    }
                    ui.label(tr("保存到", "Save as"));
                    ui.horizontal(|ui| {
                        if ui.button(tr("更改…", "Change…")).clicked() {
                            let name = format!("{}.isov", self.sample.trim());
                            if let Some(p) = rfd::FileDialog::new().set_file_name(name).save_file() {
                                *output = Some(p);
                            }
                        }
                        if let Some(p) = output {
                            ui.add(egui::Label::new(p.display().to_string()).truncate());
                        }
                    });
                    ui.end_row();
                }
            }
            let usable = !matches!(&self.target, Target::New { found, .. } if !matches!(found, Some(Ok(_))));
            if usable {
                choose(ui, tr("染色图", "Stain image"), IMAGES, &mut self.image);
                choose(ui, tr("细胞边界", "Cell boundaries"), CELLS, &mut self.cells);
                choose(ui, tr("细胞 metadata", "Cell metadata"), TABLES, &mut self.metadata);
                if self.metadata.is_some() {
                    ui.label("");
                    ui.weak(tr("每行一个细胞，用 cell_id 列对应细胞边界", "One row per cell; the cell_id column matches the boundaries"));
                    ui.end_row();
                }
                ui.label("");
                ui.checkbox(&mut self.manual, tr("手动指定图像位置", "Set the image position manually"));
                ui.end_row();
                if self.manual {
                    ui.label(tr("像素大小", "Pixel size"));
                    ui.add(egui::DragValue::new(&mut self.um_per_px).range(0.001..=100.0).speed(0.001).max_decimals(5).suffix(" μm"));
                    ui.end_row();
                    ui.label(tr("左上角位置", "Top-left corner"));
                    ui.horizontal(|ui| {
                        for (v, p) in self.offset_um.iter_mut().zip(["x ", "y "]) {
                            ui.add(egui::DragValue::new(v).speed(0.5).prefix(p).suffix(" μm"));
                        }
                    });
                    ui.end_row();
                }
            }
        });
        if let Some(p) = picked {
            self.set_input(p);
        }
    }
}

pub fn primary(text: &str) -> egui::Button<'_> {
    egui::Button::new(RichText::new(text).color(Color32::WHITE)).fill(crate::app::ACCENT)
}

fn choose(ui: &mut egui::Ui, label: &str, extensions: &[&str], path: &mut Option<PathBuf>) {
    ui.label(label);
    ui.horizontal(|ui| {
        if ui.button(tr("选择…", "Choose…")).clicked()
            && let Some(p) = rfd::FileDialog::new().add_filter(label, extensions).pick_file()
        {
            *path = Some(p);
        }
        match path {
            Some(p) => {
                let name = p.file_name().unwrap_or_default().to_string_lossy().into_owned();
                if ui.button("×").on_hover_text(tr("移除", "Remove")).clicked() {
                    *path = None;
                }
                ui.add(egui::Label::new(name).truncate());
            }
            None => {
                ui.weak(tr("可选", "optional"));
            }
        }
    });
    ui.end_row();
}
