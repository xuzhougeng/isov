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
const TABLES: &[&str] = &["csv", "tsv", "txt", "gz", "parquet", "h5ad"];
const CELLS: &[&str] = &["tif", "tiff", "png", "geojson", "json", "gef", "csv", "parquet", "gz", "zip"];

enum Target {
    New { input: Option<PathBuf>, found: Option<Result<Detected, Problem>>, output: Option<PathBuf> },
    Add {
        file: PathBuf,
        /// 正在看的边界图层。
        layer: Option<String>,
        /// 文件里已有的边界图层。
        names: Vec<String>,
    },
}

struct Running {
    state: Arc<Mutex<(String, f32)>>,
    cancel: Arc<AtomicBool>,
    result: Arc<Mutex<Option<Result<Notes>>>>,
}

pub struct Dialog {
    target: Target,
    samples: Vec<PathBuf>,
    overwrite: bool,
    sample: String,
    pitch_um: f64,
    unit_um: f64,
    transcript_metadata: bool,
    image: Option<PathBuf>,
    /// 每套边界的文件和名称，可以来自不同的分割软件。
    cells: Vec<(PathBuf, String)>,
    metadata: Option<PathBuf>,
    /// 同时添加几套边界时，metadata 属于第几套。
    metadata_of: usize,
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
            samples: Vec::new(),
            overwrite: false,
            sample: String::new(),
            pitch_um: isov_import::BMK_S3000_PITCH_UM,
            unit_um: 1.0,
            transcript_metadata: false,
            image: None,
            cells: Vec::new(),
            metadata: None,
            metadata_of: 0,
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

    pub fn accepts_input(&self) -> bool {
        matches!(self.target, Target::New { .. }) && self.running.is_none()
    }

    /// 给已打开的文件追加图层。
    pub fn add(file: PathBuf, layer: Option<String>, names: Vec<String>) -> Self {
        Self::with(Target::Add { file, layer, names })
    }

    /// 再加一套边界，名称先用文件名，重名时加上编号。
    fn add_cells(&mut self, path: PathBuf) {
        let base = isov_import::stem(&path);
        let taken = |n: &String| {
            self.cells.iter().any(|c| c.1 == *n) || matches!(&self.target, Target::Add { names, .. } if names.contains(n))
        };
        let numbered = (2..).map(|i| format!("{base} {i}"));
        let name = std::iter::once(base.clone()).chain(numbered).find(|n| !taken(n)).unwrap();
        self.cells.push((path, name));
    }

    fn set_input(&mut self, path: PathBuf) {
        self.samples.clear();
        self.select_sample(path.clone());
        if let Target::New { found: Some(Err(problem)), .. } = &self.target
            && problem.code == "unrecognized_input" && path.is_dir() {
            self.samples = isov_import::sample_choices(&path);
            if let [only] = &self.samples[..] {
                self.select_sample(only.clone());
                self.samples.clear();
            }
        }
    }

    fn select_sample(&mut self, path: PathBuf) {
        let Target::New { input, found, output } = &mut self.target else { return };
        let hit = isov_import::detect(&path).map_err(|e| {
            e.downcast::<Problem>().unwrap_or_else(|e| Problem::new("failed", format!("{e:#}"), String::new()))
        });
        let mut cells = Vec::new();
        self.image = None;
        self.metadata = None;
        self.transcript_metadata = false;
        self.metadata_of = 0;
        self.manual = false;
        self.overwrite = false;
        *output = None;
        if let Ok(d) = &hit {
            self.sample = d.sample.clone();
            self.pitch_um = d.pitch_um;
            self.unit_um = d.cosmx_unit_um.unwrap_or(1.0);
            self.image = d.images.first().cloned();
            self.metadata = d.metadata.clone();
            cells = d.cells.clone();
            // Visium HD 的矩阵在输出目录深处，结果放在用户选择的位置旁边更好找。
            let dir = path.parent().unwrap_or(Path::new("."));
            let first = dir.join(format!("{}.isov", d.sample));
            *output = std::iter::once(first)
                .chain((2..).map(|n| dir.join(format!("{} ({n}).isov", d.sample))))
                .find(|p| !p.exists());
        }
        (*input, *found, self.error) = (Some(path), Some(hit), None);
        self.cells.clear();
        cells.into_iter().for_each(|p| self.add_cells(p));
    }

    #[cfg(test)]
    pub fn set_cells(&mut self, path: PathBuf) {
        self.add_cells(path);
    }

    #[cfg(test)]
    pub fn failed(&self) -> bool {
        self.error.is_some()
    }

    #[cfg(test)]
    pub fn cell_names(&mut self) -> Vec<&mut String> {
        self.cells.iter_mut().map(|c| &mut c.1).collect()
    }

    #[cfg(test)]
    pub fn set_metadata(&mut self, path: PathBuf) {
        self.metadata = Some(path);
    }

    fn start(&mut self, ctx: &egui::Context) {
        let placement = self.manual.then_some(Placement { um_per_px: self.um_per_px, offset_um: self.offset_um });
        let images: Vec<Layer> = self.image.iter().map(|p| Layer { placement, ..Layer::new(p.clone()) }).collect();
        let cells: Vec<Layer> =
            self.cells.iter().map(|(p, name)| Layer { path: p.clone(), name: Some(name.clone()), placement }).collect();
        // 同时添加的边界优先，否则对应正在看的那个。
        let current = match &self.target {
            Target::Add { layer, .. } if cells.is_empty() => layer.clone(),
            _ => self.cells.get(self.metadata_of).or(self.cells.first()).map(|c| c.1.trim().to_owned()),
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
                (job.images, job.cells, job.metadata) = (images, cells, metadata);
                job.pitch_um = Some(self.pitch_um);
                job.unit_um = Some(self.unit_um);
                job.transcript_metadata = self.transcript_metadata;
                job.sample = Some(self.sample.trim().to_owned()).filter(|s| !s.is_empty());
                // 只有主动更改保存位置并在系统对话框中确认过的文件才允许覆盖。
                job.overwrite = self.overwrite;
                Box::new(move || isov_import::run(&job, &progress))
            }
            Target::Add { file, .. } => {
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
                        Target::Add { file, .. } => file.clone(),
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
            ui.set_style(ctx.style_of(egui::Theme::Light));
            ui.set_width(520.0);
            // 切换样本时按窗口分配空间，避免滚动区受上一帧较短的表单限制而逐帧长高。
            ui.set_max_height(ctx.content_rect().height());
            ui.heading(match self.target {
                Target::New { .. } => tr("导入数据", "Import data"),
                Target::Add { .. } => tr("添加染色图、细胞边界或 metadata", "Add a stain image, cell boundaries or metadata"),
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
            let max_height = (ctx.content_rect().height() - 180.).max(180.);
            egui::ScrollArea::vertical().max_height(max_height).show(ui, |ui| self.form(ui));
            ui.add_space(12.0);
            if let Some((message, hint)) = &self.error {
                ui.label(RichText::new(message).color(ui.visuals().error_fg_color));
                ui.label(hint);
                ui.add_space(8.0);
            }
            ui.horizontal(|ui| {
                let ready = match &self.target {
                    Target::New { found, output, .. } => matches!(found, Some(Ok(_))) && output.is_some(),
                    Target::Add { .. } => self.image.is_some() || !self.cells.is_empty() || self.metadata.is_some(),
                };
                let label = match self.target {
                    Target::New { .. } => tr("开始导入", "Import"),
                    Target::Add { .. } => tr("添加", "Add"),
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
        let mut selection = None;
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
                        ui.add(egui::Label::new(p.display().to_string()).truncate()).on_hover_text(p.display().to_string());
                    } else {
                        ui.weak(tr(
                            "可选择 GEM、GEF、CSV、Parquet 文件或平台输出目录。",
                            "Choose a GEM, GEF, CSV, Parquet file or a platform output folder.",
                        ));
                    }
                    let selected = self.samples.iter().find(|p| Some(*p) == input.as_ref());
                    if !self.samples.is_empty() {
                        let prompt = tr("请选择一个样本", "Select a sample");
                        let label = selected.and_then(|p| p.file_name()).and_then(|s| s.to_str()).unwrap_or(prompt);
                        ui.label(format!("{} {}", self.samples.len(), tr("个可导入样本", "available samples")));
                        egui::ComboBox::from_id_salt("sample_folder")
                            .selected_text(label)
                            .width(300.0)
                            .show_ui(ui, |ui| {
                                for p in &self.samples {
                                    let name = p.file_name().unwrap_or_default().to_string_lossy();
                                    let item = ui.selectable_label(Some(p) == selected, name.as_ref());
                                    if item.on_hover_text(p.display().to_string()).clicked() {
                                        selection = Some(p.clone());
                                    }
                                }
                            });
                    }
                    match found {
                        Some(Ok(d)) => {
                            ui.label(format!("{} {}", tr("识别为", "Recognized as"), d.label().replace('µ', "μ")));
                            if let Some(note) = &d.warning {
                                ui.label(note.replace('µ', "μ"));
                            }
                        }
                        Some(Err(_)) if !self.samples.is_empty() && selected.is_none() => {}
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
                            ui.weak(tr("相邻点的中心距", "center to center"));
                        });
                        ui.end_row();
                    }
                    if matches!(d.platform, isov_import::Platform::Transcripts | isov_import::Platform::CosmxCells) {
                        ui.label(tr("坐标单位", "Coordinate unit"));
                        ui.add(egui::DragValue::new(&mut self.unit_um).range(0.00001..=1000.0).speed(0.0001).max_decimals(6).suffix(" μm"));
                        ui.end_row();
                    }
                    if matches!(d.platform, isov_import::Platform::Transcripts | isov_import::Platform::Atera) {
                        ui.label(tr("逐分子检查", "Molecule review"));
                        let hint = if d.platform == isov_import::Platform::Atera {
                            tr("编号由网格和原始行号生成。全片逐分子索引可能需要数百 GB 临时空间。",
                                "IDs use grid and source row. Whole-slide indexing may need hundreds of GB of temporary space.")
                        } else {
                            tr("每行一个分子，额外占用磁盘。支持 cell_id、assignment_* 和 meta_* 列。",
                                "One molecule per row. Uses extra disk space. Supports cell_id, assignment_* and meta_* columns.")
                        };
                        ui.checkbox(&mut self.transcript_metadata, tr("保留转录本 ID 和归属等信息", "Keep transcript IDs and metadata"))
                            .on_hover_text(hint);
                        ui.end_row();
                    }
                    ui.label(tr("保存到", "Save as"));
                    ui.horizontal(|ui| {
                        if ui.button(tr("更改…", "Change…")).clicked() {
                            let name = format!("{}.isov", self.sample.trim());
                            if let Some(p) = rfd::FileDialog::new().set_file_name(name).save_file() {
                                self.overwrite = p.is_file();
                                *output = Some(p);
                            }
                        }
                        if let Some(p) = output {
                            let file = p.file_name().unwrap_or_default().to_string_lossy();
                            ui.add(egui::Label::new(file.as_ref()).truncate()).on_hover_text(p.display().to_string());
                        }
                    });
                    ui.end_row();
                }
            }
            let usable = !matches!(&self.target, Target::New { found, .. } if !matches!(found, Some(Ok(_))));
            if usable {
                choose(ui, tr("染色图", "Stain image"), IMAGES, &mut self.image);
                self.choose_cells(ui);
                choose(ui, tr("细胞 metadata", "Cell metadata"), TABLES, &mut self.metadata);
                if self.metadata.is_some() {
                    ui.label("");
                    ui.weak(tr("每行一个细胞，按细胞编号匹配边界", "One row per cell, matched by cell identifier"));
                    ui.end_row();
                    if self.cells.len() > 1 {
                        self.metadata_of = self.metadata_of.min(self.cells.len() - 1);
                        ui.label(tr("对应的边界", "Describes"));
                        let name = |i: usize| self.cells[i].1.as_str();
                        egui::ComboBox::from_id_salt("metadata of").selected_text(name(self.metadata_of)).show_ui(ui, |ui| {
                            for i in 0..self.cells.len() {
                                ui.selectable_value(&mut self.metadata_of, i, name(i));
                            }
                        });
                        ui.end_row();
                    }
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
        } else if let Some(p) = selection {
            self.select_sample(p);
        }
    }

    /// 可以选几套边界，各起一个名字，例如分割软件的名称。
    fn choose_cells(&mut self, ui: &mut egui::Ui) {
        let label = tr("细胞边界", "Cell boundaries");
        ui.label(label);
        ui.vertical(|ui| {
            let mut remove = None;
            for (i, (path, name)) in self.cells.iter_mut().enumerate() {
                ui.horizontal(|ui| {
                    if ui.button("×").on_hover_text(tr("移除", "Remove")).clicked() {
                        remove = Some(i);
                    }
                    let edit = egui::TextEdit::singleline(name).desired_width(150.0);
                    ui.add(edit).on_hover_text(tr("名称，例如分割软件的名字", "A name, e.g. the segmentation software"));
                    let file = path.file_name().unwrap_or_default().to_string_lossy();
                    ui.add(egui::Label::new(RichText::new(file).weak()).truncate()).on_hover_text(path.display().to_string());
                });
                if path.ends_with("cells.zarr.zip") {
                    ui.weak(tr("同时导入细胞和细胞核轮廓", "Includes cell and nucleus outlines"));
                }
            }
            if let Some(i) = remove {
                self.cells.remove(i);
                if self.metadata_of == i {
                    self.metadata = None;
                    self.metadata_of = 0;
                } else if self.metadata_of > i {
                    self.metadata_of -= 1;
                }
            }
            ui.horizontal(|ui| {
                let text = if self.cells.is_empty() { tr("选择…", "Choose…") } else { tr("再加一套…", "Add another…") };
                if ui.button(text).clicked()
                    && let Some(paths) = rfd::FileDialog::new().add_filter(label, CELLS).pick_files()
                {
                    paths.into_iter().for_each(|p| self.add_cells(p));
                }
                if self.cells.is_empty() {
                    ui.weak(tr("可选，可以是几种软件的结果", "optional; several programs' results are fine"));
                }
            });
        });
        ui.end_row();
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
