//! 各平台原始数据到 iSOV 的转换。平台差异只存在于这个 crate。
//!
//! 新增一个平台只需要两步：在 [`detect`] 里认出它，再写一个把记录推给 `Builder` 的函数。

mod atera;
mod cosmx;
mod folders;
mod gef;
mod h5ad;
mod image;
mod mask;
mod merfish;
mod metadata;
mod molecules;
mod mtx;
mod polygons;
mod table;
mod visium_hd;

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, bail};
pub use folders::sample_choices;
use isov_core::lang::tr;
use isov_core::provenance::{self, Input, Removed, Step};
use isov_core::{Affine, Builder, IsovFile, Problem, Progress};
use rust_hdf5::H5File;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Platform {
    StereoGem,
    StereoGef,
    VisiumHd,
    SpotMatrix,
    Atera,
    Transcripts,
    CosmxCells,
}

impl Platform {
    /// 写入文件、也供命令行使用的稳定名称。
    pub fn id(self) -> &'static str {
        match self {
            Self::StereoGem | Self::StereoGef => "stereo-seq",
            Self::VisiumHd => "visium-hd",
            Self::SpotMatrix => "spot-matrix",
            Self::Atera => "atera",
            Self::Transcripts => "transcripts",
            Self::CosmxCells => "cosmx-cells",
        }
    }

    /// 原始数据的具体格式，写进来历。同一平台可以有几种。
    fn source_format(self) -> &'static str {
        match self {
            Self::StereoGem => "stereo-gem",
            Self::StereoGef => "stereo-gef",
            _ => self.id(),
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            Self::StereoGem => "Stereo-seq (GEM)",
            Self::StereoGef => "Stereo-seq (GEF)",
            Self::VisiumHd => "Visium HD (2 µm)",
            Self::SpotMatrix => tr("矩阵 + 坐标（百创 S3000 等）", "Matrix + positions (BMK S3000, ...)"),
            Self::Atera => "Atera (Zarr v6)",
            Self::Transcripts => tr("转录本坐标表（Xenium 等）", "Transcript table (Xenium, ...)"),
            Self::CosmxCells => tr("CosMx 细胞表达矩阵（按细胞中心显示）", "CosMx matrix at cell centers"),
        }
    }

    /// 需要用户确认捕获点间距才能换算成微米。
    pub fn needs_pitch(self) -> bool {
        self == Self::SpotMatrix
    }
}

/// 识别结果：是什么平台，以及旁边有哪些可以一起导入的图层。
#[derive(Clone, Debug)]
pub struct Detected {
    pub platform: Platform,
    /// 同一平台的不同导出格式可以出现在同一份样本列表里。
    pub assay: Option<&'static str>,
    /// 实际要读取的文件或目录。
    pub path: PathBuf,
    pub images: Vec<PathBuf>,
    pub cells: Vec<PathBuf>,
    /// 只预选和第一套边界配对的注释表。
    pub metadata: Option<PathBuf>,
    pub sample: String,
    pub pitch_um: f64,
    /// CosMx 全局像素坐标的单位，适用于转录本和细胞中心。
    pub cosmx_unit_um: Option<f64>,
    pub warning: Option<String>,
}

impl Detected {
    pub fn label(&self) -> &'static str {
        match (self.assay, self.platform) {
            (Some("Visium"), _) if self.path.is_file() => "Visium (molecule_info.h5)",
            (Some("Visium"), _) => "Visium (MTX)",
            (_, Platform::CosmxCells) | (None, _) => self.platform.label(),
            (Some(name), _) => name,
        }
    }
}

/// 图层的放置方式。省略时使用平台给出的配准。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Placement {
    pub um_per_px: f64,
    pub offset_um: [f64; 2],
}

#[derive(Clone, Debug)]
pub struct Layer {
    pub path: PathBuf,
    /// 省略时取文件名。不同软件的分割结果常常同名，需要各起一个名字。
    pub name: Option<String>,
    pub placement: Option<Placement>,
}

impl Layer {
    pub fn new(path: PathBuf) -> Self {
        Self {
            path,
            name: None,
            placement: None,
        }
    }

    fn name(&self) -> String {
        self.name
            .as_deref()
            .map(str::trim)
            .map_or_else(|| stem(&self.path), str::to_owned)
    }
}

/// 一张细胞 metadata 表，以及它描述的边界图层。
#[derive(Clone, Debug)]
pub struct Metadata {
    pub path: PathBuf,
    /// 省略时用同时导入的最后一个边界图层；没有的话用文件里的第一个。
    pub layer: Option<String>,
}

pub struct Job {
    pub input: PathBuf,
    pub output: PathBuf,
    pub sample: Option<String>,
    /// 相邻捕获点的中心距，仅用于 [`Platform::SpotMatrix`]。
    pub pitch_um: Option<f64>,
    /// 转录本或细胞中心表里一个坐标单位等于多少微米。
    pub unit_um: Option<f64>,
    /// Keep an additional spatial index of unmerged transcript observations.
    pub transcript_metadata: bool,
    pub images: Vec<Layer>,
    pub cells: Vec<Layer>,
    pub metadata: Vec<Metadata>,
    /// 允许覆盖已有的输出文件。
    pub overwrite: bool,
}

pub const BMK_S3000_PITCH_UM: f64 = 3.5;

impl Job {
    pub fn new(input: PathBuf, output: PathBuf) -> Self {
        Self {
            input,
            output,
            sample: None,
            pitch_um: None,
            unit_um: None,
            transcript_metadata: false,
            images: Vec::new(),
            cells: Vec::new(),
            metadata: Vec::new(),
            overwrite: false,
        }
    }
}

/// 导入过程中值得告诉用户的事，例如跳过了多少无效轮廓。
pub type Notes = Vec<String>;

/// 一次写入的来历。导入函数边读边登记，最后写进文件；其中的说明同时返回给界面和命令行。
struct Report {
    step: Step,
    /// 用户选的文件夹。原始文件的路径相对于它记录，不泄露它在哪里。
    base: Option<PathBuf>,
}

impl Report {
    fn new(action: &'static str, base: Option<&Path>) -> Self {
        let step = Step {
            action,
            software: concat!("isov ", env!("CARGO_PKG_VERSION")).into(),
            time: provenance::now(),
            ..Step::default()
        };
        Self { step, base: base.map(Path::to_owned) }
    }

    fn push(&mut self, note: String) {
        self.step.notes.push(note);
    }

    fn input(&mut self, role: &'static str, path: &Path, layer: Option<&str>) {
        let file = match self.base.as_ref().and_then(|b| path.strip_prefix(b).ok()) {
            Some(p) if !p.as_os_str().is_empty() => {
                p.components().map(|c| c.as_os_str().to_string_lossy()).collect::<Vec<_>>().join("/")
            }
            _ => path.file_name().unwrap_or_default().to_string_lossy().into_owned(),
        };
        let bytes = path.metadata().map_or(0, |m| m.len());
        self.step.inputs.push(Input { role, file, bytes, layer: layer.map(str::to_owned) });
    }

    fn parameter(&mut self, name: &str, value: impl Into<serde_json::Value>) {
        self.step.parameters.insert(name.into(), value.into());
    }

    fn removed(&mut self, reason: &'static str, unit: &'static str, n: u64, layer: Option<&str>) {
        if n > 0 {
            self.step.removed.push(Removed { reason, unit, n, layer: layer.map(str::to_owned) });
        }
    }

    fn columns_not_imported<'a>(&mut self, names: impl IntoIterator<Item = &'a String>) {
        self.step.columns_not_imported.extend(names.into_iter().filter(|n| !n.is_empty()).cloned());
    }
}

fn exists(dir: &Path, names: &[&str]) -> Option<PathBuf> {
    names.iter().map(|n| dir.join(n)).find(|p| p.exists())
}

fn lower_name(path: &Path) -> String {
    path.file_name().unwrap_or_default().to_string_lossy().to_lowercase()
}

/// 去掉所有已知扩展名的文件名。
pub fn stem(path: &Path) -> String {
    let mut name = path.file_name().unwrap_or_default().to_string_lossy().into_owned();
    if name.eq_ignore_ascii_case("cells.zarr.zip") {
        return "cells".into();
    }
    while let Some((head, ext)) = name.rsplit_once('.') {
        let known = [
            "gz", "gem", "gef", "cellbin", "tissue", "raw", "isov", "h5", "tif", "tiff", "ome", "png", "jpg", "jpeg",
            "csv", "tsv", "txt", "parquet", "geojson", "json", "h5ad",
        ];
        if head.is_empty() || !known.contains(&ext.to_lowercase().as_str()) {
            break;
        }
        name = head.to_owned();
    }
    name
}

fn space_estimate(bytes: u64) -> String {
    const KB: f64 = 1_000.0;
    const MB: f64 = 1_000_000.0;
    const GB: f64 = 1_000_000_000.0;
    let bytes = bytes as f64;
    if bytes >= GB {
        format!("{:.0} GB", bytes / GB)
    } else if bytes >= MB {
        format!("{:.0} MB", bytes / MB)
    } else if bytes >= KB {
        format!("{:.0} KB", bytes / KB)
    } else {
        format!("{bytes:.0} bytes")
    }
}

/// 判断一个文件或文件夹是什么数据。只看文件名和表头，不读取表达数据。
pub fn detect(path: &Path) -> Result<Detected> {
    if !path.exists() {
        bail!(Problem::new(
            "file_not_found",
            format!("{}: {}", tr("找不到", "not found"), path.display()),
            tr("检查路径", "check the path"),
        ));
    }
    let found = |platform, path: &Path| Detected {
        platform,
        assay: None,
        path: path.to_owned(),
        images: Vec::new(),
        cells: Vec::new(),
        metadata: None,
        sample: stem(path),
        pitch_um: BMK_S3000_PITCH_UM,
        cosmx_unit_um: None,
        warning: None,
    };
    let mut hit = if path.is_dir() {
        if path.join("transcripts.zarr.zip").is_file() && path.join("experiment.spatial").is_file() {
            let estimate = atera::review_estimate(path)?;
            let mut d = found(Platform::Atera, path);
            if let Some(bytes) = estimate {
                let space = space_estimate(bytes);
                d.warning = Some(if isov_core::lang::is_chinese() {
                    format!("逐分子检查至少需要约 {space} 临时空间。")
                } else {
                    format!("Molecule review needs at least about {space} of temporary space.")
                });
            }
            d.images.extend(exists(path, &["morphology_2d/ch0000_dapi.ome.tif"]));
            d.cells.extend(exists(path, &["cells.zarr.zip"]));
            Some(d)
        } else if let Some(bin) = visium_hd::find(path) {
            let mut d = found(Platform::VisiumHd, &bin);
            if visium_hd::positions(&bin).is_none() {
                d.warning = Some(tr(
                    "缺少 tissue_positions.parquet，无法自动配准图像和边界。补齐后重新导入。",
                    "Missing tissue_positions.parquet. Reimport with this file for automatic image and boundary registration.",
                ).into());
                return Ok(Detected {
                    sample: stem(path),
                    ..d
                });
            }
            for root in bin.ancestors().take(3) {
                for seg in [
                    "segmented_outputs/cell_segmentations.geojson",
                    "segmented_outputs/nucleus_segmentations.geojson",
                ] {
                    let p = root.join(seg);
                    if p.exists() && !d.cells.contains(&p) {
                        d.cells.push(p);
                    }
                }
            }
            Some(d)
        } else if mtx::find(path).is_some() {
            Some(found(Platform::SpotMatrix, path))
        } else if let Some(h5) = molecules::find(path) {
            Some(found(Platform::SpotMatrix, &h5))
        } else if let Some(t) = exists(
            path,
            &[
                "transcripts.parquet",
                "transcripts.csv.gz",
                "transcripts.csv",
                "transcripts.tsv",
                "transcripts.tsv.gz",
                "detected_transcripts.csv",
                "detected_transcripts.parquet",
            ],
        )
        .or_else(|| cosmx::transcripts(path))
        .or_else(|| merfish::regions(path))
        {
            Some(found(Platform::Transcripts, &t))
        } else if let Some(matrix) = cosmx::matrix(path) {
            Some(found(Platform::CosmxCells, &matrix))
        } else if let Some(gef) =
            exists(path, &["tissue.gef", "raw.gef"]).filter(|_| path.join("cellbin.gef").is_file())
        {
            let mut d = found(Platform::StereoGef, &gef);
            d.cells.extend(exists(path, &["cellbin.gef"]));
            d.cells.extend(exists(path, &["adjusted.cellbin.gef"]));
            Some(d)
        } else {
            None
        }
    } else {
        let name = lower_name(path);
        if name.starts_with("atera") && name.ends_with("_outs.zip") {
            bail!(Problem::new(
                "atera_bundle",
                tr("请先解压 Atera 外层 ZIP。", "Extract the outer Atera ZIP first."),
                tr(
                    "保留内部 ZIP，选择含 experiment.spatial 的文件夹。",
                    "Keep the inner ZIPs intact and choose the folder with experiment.spatial."
                ),
            ));
        } else if name.ends_with(".gef") {
            match gef::has_expression(path)? {
                true => Some(found(Platform::StereoGef, path)),
                false => None,
            }
        } else if name == "molecule_info.h5" && path.parent().and_then(molecules::find).is_some() {
            Some(found(Platform::SpotMatrix, path))
        } else if table::is_table(&name) {
            match table::kind(path)? {
                table::Kind::Gem => Some(found(Platform::StereoGem, path)),
                table::Kind::Transcripts => Some(found(Platform::Transcripts, path)),
                table::Kind::Unknown(_) => None,
            }
        } else if name.ends_with("matrix.mtx.gz") || name.ends_with("matrix.mtx") {
            path.parent()
                .filter(|p| mtx::find(p).is_some())
                .map(|p| found(Platform::SpotMatrix, p))
        } else {
            None
        }
    };
    if let Some(d) = &mut hit {
        if path.is_dir() {
            d.sample = stem(&path.canonicalize().unwrap_or_else(|_| path.to_owned()));
        }
        if d.platform == Platform::SpotMatrix {
            if d.path.is_file() {
                molecules::validate(&d.path)?;
                d.assay = Some("Visium");
                d.pitch_um = 100.0;
            } else if mtx::find(&d.path).is_some_and(|files| files.visium) {
                d.assay = Some("Visium");
                d.pitch_um = 100.0;
            } else if let Some(um) = dbit_pitch(&d.path) {
                d.assay = Some("DBiT");
                d.pitch_um = um;
                d.warning = Some(
                    tr(
                        "间距来自 DBiT 目录名，请核对中心距。",
                        "DBiT spacing inferred from the folder name. Verify the center distance.",
                    )
                    .into(),
                );
            } else {
                if exists(&d.path, &["cell_locations.tsv.gz", "cell_locations.tsv"]).is_some() {
                    d.assay = Some("SeekSpace");
                } else if d.path.join("level_matrix/level_1").is_dir() {
                    d.assay = Some("BMK (level 1)");
                }
                d.warning = Some(
                    tr(
                        "坐标表不含物理单位。默认间距 3.5 μm 适用于百创 S3000，请按实际数据修改。",
                        "Positions have no units. The default spacing of 3.5 µm is for BMK S3000. Check your platform.",
                    )
                    .into(),
                );
            }
        }
        if d.platform == Platform::CosmxCells {
            d.assay = Some("CosMx");
            d.cosmx_unit_um = Some(cosmx::pixel_size(&d.path, &mut d.warning));
        }
        if d.platform == Platform::Transcripts
            && let Some(dir) = d.path.parent()
        {
            let name = lower_name(&d.path);
            if name.starts_with("transcripts.") || name.starts_with("detected_transcripts.") {
                d.cells
                    .extend(exists(dir, &["cell_boundaries.parquet", "cell_boundaries.csv.gz"]));
                if name.starts_with("detected_transcripts.") {
                    d.assay = Some("MERFISH");
                } else if dir.join("experiment.xenium").is_file() {
                    d.assay = Some("Xenium");
                }
            }
            if cosmx::is_tx(&name) {
                let header = table::header(&d.path)?;
                if cosmx::global(&header) {
                    d.assay = Some("CosMx");
                    d.cosmx_unit_um = Some(cosmx::pixel_size(&d.path, &mut d.warning));
                    d.cells.extend(cosmx::polygons(&d.path));
                }
            }
        }
        if path.is_dir() {
            folders::companions(d);
        }
        return Ok(d.clone());
    }
    if h5ad::is_h5ad(path) {
        bail!(Problem::new(
            "unrecognized_input",
            tr(
                "AnnData 只有每个细胞的计数，没有原始表达位置，不能作为表达导入",
                "AnnData holds counts per cell without the original positions, so it cannot be imported as expression"
            ),
            tr(
                "先导入原始数据和细胞边界，再把这个 .h5ad 作为 metadata 添加",
                "import the raw data with cell boundaries, then add this .h5ad with --metadata"
            ),
        ));
    }
    if ["zarr.json", ".zattrs", ".zgroup"].iter().any(|n| path.join(n).is_file()) {
        bail!(Problem::new(
            "unrecognized_input",
            format!("{}: {}", tr("这是 Zarr 数据，可能是 SpatialData", "this is a Zarr store, possibly SpatialData"), path.display()),
            tr(
                "SpatialData 用 Python 转换：isov.from_spatialdata(sdata, \"s.isov\", um_per_unit=...)",
                "convert SpatialData in Python: isov.from_spatialdata(sdata, \"s.isov\", um_per_unit=...)"
            ),
        ));
    }
    bail!(Problem::new(
        "unrecognized_input",
        format!(
            "{}: {}",
            tr("认不出这是哪种表达数据", "not a recognized expression dataset"),
            path.display()
        ),
        tr(
            "支持：.gem(.gz)、含 bin1 的 .gef、Visium 输出目录、matrix.mtx + 坐标表、含 gene/x/y 列的 csv 或 parquet",
            "supported: .gem(.gz), .gef with bin1, a Visium output folder, matrix.mtx + positions, csv or parquet with gene/x/y columns",
        ),
    ))
}

/// 完整导入。先写临时文件，全部成功后才改名，所以失败或取消不会留下半个文件。
pub fn run(job: &Job, progress: &Progress) -> Result<Notes> {
    let found = detect(&job.input)?;
    if job.transcript_metadata && !matches!(found.platform, Platform::Transcripts | Platform::Atera) {
        bail!(
            "{}",
            tr(
                "逐分子信息需要转录本坐标表或 Atera 数据",
                "transcript metadata requires a transcript table or Atera data"
            )
        );
    }
    if job.output.exists() && !job.overwrite {
        bail!(Problem::new(
            "output_exists",
            format!(
                "{}: {}",
                tr("输出文件已存在", "output already exists"),
                job.output.display()
            ),
            tr("换一个文件名，或允许覆盖", "choose another path or pass --overwrite"),
        ));
    }
    for path in job
        .images
        .iter()
        .chain(&job.cells)
        .map(|l| &l.path)
        .chain(job.metadata.iter().map(|m| &m.path))
    {
        check_exists(path)?;
    }
    let pitch_um = job.pitch_um.unwrap_or(found.pitch_um);
    let unit_um = job.unit_um.or(found.cosmx_unit_um).unwrap_or(1.0);
    for (what, v) in [("pitch_um", pitch_um), ("unit_um", unit_um)] {
        if !(v > 0.0 && v.is_finite()) {
            bail!(Problem::new(
                "invalid_value",
                format!("{what} = {v}"),
                tr("必须是正数", "must be a positive number")
            ));
        }
    }
    check_names(&job.images, &[])?;
    check_names(&job.cells, &[])?;
    let mut partial = job.output.clone().into_os_string();
    partial.push(".partial");
    let partial = Partial(PathBuf::from(partial));
    let sample = job.sample.clone().unwrap_or_else(|| found.sample.clone());

    let mut report = Report::new("import", Some(&job.input).filter(|p| p.is_dir()).map(PathBuf::as_path));
    report.step.source_format = found.platform.source_format();
    // 目录类的平台由各自的导入函数登记实际读取的文件。
    if found.path.is_file() {
        report.input("expression", &found.path, None);
    }
    let default = match found.platform {
        Platform::SpotMatrix => {
            report.parameter("pitch_um", pitch_um);
            Some(("pitch_um", pitch_um == found.pitch_um))
        }
        Platform::Transcripts | Platform::CosmxCells => {
            report.parameter("unit_um", unit_um);
            Some(("unit_um", found.cosmx_unit_um == Some(unit_um)))
        }
        _ => None,
    };
    // 有提醒说明原始文件没有给出这个值。用户原样接受默认值时仍然算默认值。
    if let Some((name, true)) = default
        && found.warning.is_some()
    {
        report.step.assumed.push(name);
    }
    let overridden = match found.platform {
        Platform::SpotMatrix => job.pitch_um.is_some(),
        Platform::Transcripts | Platform::CosmxCells => job.unit_um.is_some(),
        _ => false,
    };
    if !overridden {
        report.step.notes.extend(found.warning);
    }
    let pixel = match found.platform {
        Platform::Atera => Some(atera::import(
            &found.path,
            &partial.0,
            &sample,
            job.transcript_metadata,
            progress,
            &mut report,
        )?),
        Platform::StereoGem => table::import_gem(&found.path, &partial.0, &sample, progress, &mut report)?,
        Platform::StereoGef => gef::import(&found.path, &partial.0, &sample, progress, &mut report)?,
        Platform::VisiumHd => visium_hd::import(&found.path, &partial.0, &sample, progress, &mut report)?,
        Platform::SpotMatrix if found.path.is_file() => {
            molecules::import(&found.path, &partial.0, &sample, pitch_um, progress, &mut report)?
        }
        Platform::SpotMatrix => mtx::import(&found.path, &partial.0, &sample, pitch_um, progress, &mut report)?,
        Platform::CosmxCells => cosmx::import_cells(&found.path, &partial.0, &sample, unit_um, progress, &mut report)?,
        Platform::Transcripts => {
            table::import_transcripts(
                &found.path,
                &partial.0,
                &sample,
                unit_um,
                job.transcript_metadata,
                progress,
                &mut report,
            )?;
            let pixel = if found.cosmx_unit_um.is_some() {
                Some(unit_um)
            } else {
                found.path.parent().and_then(xenium_pixel_size)
            };
            pixel.map(|v| Affine::scale_offset(v, [0.; 2]))
        }
    };
    let file = H5File::open_rw(&partial.0)?;
    if let Some(p) = pixel {
        isov_core::set_pixel_transform(&file, p)?;
    }
    add_to(
        &file,
        pixel,
        &job.images,
        &job.cells,
        &job.metadata,
        progress,
        &mut report,
    )?;
    provenance::append(&file, &report.step)?;
    file.close()?;
    std::fs::rename(&partial.0, &job.output)
        .with_context(|| format!("{} {}", tr("无法写入", "cannot write"), job.output.display()))?;
    Ok(report.step.notes)
}

fn dbit_pitch(path: &Path) -> Option<f64> {
    let name = lower_name(path);
    let suffix = name.strip_prefix("dbit_")?.rsplit('_').next()?.strip_suffix("um")?;
    suffix.parse::<f64>().ok().filter(|v| v.is_finite() && *v > 0.0)
}

fn xenium_pixel_size(path: &Path) -> Option<f64> {
    let meta: serde_json::Value = serde_json::from_slice(&std::fs::read(path.join("experiment.xenium")).ok()?).ok()?;
    let size = meta["pixel_size"].as_f64()?;
    (size.is_finite() && size > 0.0).then_some(size)
}

/// 给已有的 iSOV 文件追加图像、细胞边界或细胞 metadata。在副本上操作，成功后替换，原文件不会损坏。
pub fn add_layers(
    path: &Path,
    images: &[Layer],
    cells: &[Layer],
    metadata: &[Metadata],
    progress: &Progress,
) -> Result<Notes> {
    for path in images
        .iter()
        .chain(cells)
        .map(|l| &l.path)
        .chain(metadata.iter().map(|m| &m.path))
    {
        check_exists(path)?;
    }
    let old = IsovFile::open(path)?;
    check_names(images, &old.images.iter().map(|i| i.name.clone()).collect::<Vec<_>>())?;
    check_names(cells, &old.segmentations)?;
    let pixel = old.pixel_transform;
    drop(old);
    let mut partial = path.to_owned().into_os_string();
    partial.push(".partial");
    let partial = Partial(PathBuf::from(partial));
    progress.report(tr("准备文件", "Preparing the file"), 0.0)?;
    std::fs::copy(path, &partial.0)?;
    let mut report = Report::new("add", None);
    let file = H5File::open_rw(&partial.0)?;
    add_to(&file, pixel, images, cells, metadata, progress, &mut report)?;
    provenance::append(&file, &report.step)?;
    file.close()?;
    std::fs::rename(&partial.0, path)?;
    Ok(report.step.notes)
}

fn check_exists(path: &Path) -> Result<()> {
    if path.is_file() {
        return Ok(());
    }
    bail!(Problem::new(
        "file_not_found",
        format!("{}: {}", tr("找不到文件", "file not found"), path.display()),
        tr("检查路径", "check the path"),
    ))
}

/// 图层名要在开始之前检查：导入可能要几分钟，不能到最后才说重名。
fn check_names(layers: &[Layer], existing: &[String]) -> Result<()> {
    let mut taken: std::collections::HashSet<_> = existing.iter().cloned().collect();
    for layer in layers {
        let name = layer.name();
        if name.is_empty() || name.contains(['/', '\0']) || name == "." || name == ".." {
            bail!(Problem::new(
                "invalid_layer_name",
                format!("{}: {name:?}", tr("图层名称无效", "invalid layer name")),
                tr(
                    "名称不能为空，也不能含有斜杠",
                    "the name must not be empty or contain a slash"
                ),
            ));
        }
        let mut names = vec![name.clone()];
        if lower_name(&layer.path) == "cells.zarr.zip" {
            names.push(format!("{name}_nuclei"));
        }
        if let Some(name) = names.into_iter().find(|n| !taken.insert(n.clone())) {
            bail!(Problem::new(
                "duplicate_layer",
                format!(
                    "{}: {name}",
                    tr("已经有同名图层", "a layer with this name already exists")
                ),
                tr(
                    "换一个名称，例如分割软件的名字",
                    "give it another name, such as the segmentation program; on the command line: --cells Cellpose=mask.tif"
                ),
            ));
        }
    }
    Ok(())
}

struct Partial(PathBuf);

impl Drop for Partial {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.0);
    }
}

fn add_to(
    file: &H5File,
    pixel: Option<Affine>,
    images: &[Layer],
    cells: &[Layer],
    metadata: &[Metadata],
    progress: &Progress,
    report: &mut Report,
) -> Result<()> {
    let place = |layer: &Layer| -> Option<Affine> {
        layer
            .placement
            .map(|p| Affine::scale_offset(p.um_per_px, p.offset_um))
            .or(pixel)
    };
    let need = |layer: &Layer| {
        place(layer).ok_or_else(|| {
            Problem::new(
                "missing_pixel_size",
                format!(
                    "{}: {}",
                    tr("不知道像素大小", "unknown pixel size"),
                    layer.path.display()
                ),
                tr("请填写每像素多少微米", "pass the pixel size, e.g. --um-per-px 0.2125"),
            )
        })
    };
    for layer in images {
        report.input("image", &layer.path, Some(&layer.name()));
        let mut transform = need(layer)?;
        if layer.placement.is_none()
            && let Some(scale) = folders::visium_scale(&layer.path)
        {
            // 缩略图像素先映射回全分辨率图像，保留 HD 的旋转和平移。边界仍在全分辨率坐标系。
            for i in [0, 1, 3, 4] {
                transform.0[i] /= scale;
            }
        }
        image::import(file, &layer.path, &layer.name(), transform, progress)
            .with_context(|| layer.path.display().to_string())?;
    }
    let mut planes = HashMap::new();
    for layer in cells {
        let name = lower_name(&layer.path);
        let context = || layer.path.display().to_string();
        report.input("cells", &layer.path, Some(&layer.name()));
        if name == "cells.zarr.zip" {
            atera::boundaries(file, layer, progress, report).with_context(context)?;
            continue;
        }
        let placement = layer.placement.map(|p| Affine::scale_offset(p.um_per_px, p.offset_um));
        if name.ends_with(".parquet")
            && let Some(parts) = merfish::read(&layer.path, progress).with_context(context)?
        {
            let mut names = Vec::new();
            for (z, out) in parts {
                let key = format!("{} Z{z}", layer.name());
                write_cells(file, layer, &key, out, report)?;
                names.push(key);
            }
            planes.insert(layer.name(), names);
            continue;
        }
        let mut out = isov_core::SegmentationWriter::new();
        let mut fov_local = false;
        progress.report(tr("读取细胞边界", "Reading cell boundaries"), 0.0)?;
        if name.ends_with(".gef") {
            gef::import_cells(&layer.path, &mut out, progress)
        } else if [".geojson", ".json"]
            .iter()
            .any(|e| name.strip_suffix(".gz").unwrap_or(&name).ends_with(e))
        {
            need(layer)
                .map_err(Into::into)
                .and_then(|t| polygons::import_geojson(&layer.path, t, &mut out, progress))
        } else if table::is_table(&name) {
            table::import_vertices(&layer.path, placement, pixel, &mut out, progress).map(|local| fov_local = local)
        } else {
            need(layer)
                .map_err(Into::into)
                .and_then(|t| mask::import(&layer.path, t, &mut out, progress))
        }
        .with_context(context)?;
        write_cells(file, layer, &layer.name(), out, report)?;
        if fov_local {
            let g = file.root_group().group(&format!("segmentations/{}", layer.name()))?;
            g.set_attr_numeric("fov_local_ids", &1u8)?;
        }
    }
    if metadata.is_empty() {
        return Ok(());
    }
    let root = file.root_group();
    let known = match root.group_names()?.iter().any(|g| g == "segmentations") {
        true => root.group("segmentations")?.group_names()?,
        false => Vec::new(),
    };
    for m in metadata {
        let layer = m
            .layer
            .clone()
            .or_else(|| cells.last().map(Layer::name))
            .or_else(|| known.first().cloned());
        if let Some(names) = layer.as_ref().and_then(|l| planes.get(l)) {
            report.input("metadata", &m.path, layer.as_deref());
            for name in names {
                metadata::import(file, &m.path, name, progress, report).with_context(|| m.path.display().to_string())?;
            }
            continue;
        }
        let Some(layer) = layer.filter(|l| known.contains(l)) else {
            bail!(Problem::new(
                "layer_not_found",
                tr(
                    "没有可以对应 metadata 的细胞边界",
                    "there is no cell boundary layer for the metadata"
                ),
                match known.is_empty() {
                    true => tr(
                        "metadata 按细胞编号对应，请同时添加细胞边界",
                        "metadata is matched by cell id; add cell boundaries too"
                    )
                    .to_owned(),
                    false => format!(
                        "{} {}",
                        tr("已有的边界图层：", "available boundary layers:"),
                        known.join(", ")
                    ),
                },
            ))
        };
        report.input("metadata", &m.path, Some(&layer));
        metadata::import(file, &m.path, &layer, progress, report).with_context(|| m.path.display().to_string())?;
    }
    Ok(())
}

fn write_cells(
    file: &H5File,
    layer: &Layer,
    name: &str,
    out: isov_core::SegmentationWriter,
    report: &mut Report,
) -> Result<()> {
    if out.skipped() > 0 {
        report.push(format!(
            "{name}: {} {}",
            tr("跳过了无效的细胞轮廓，数量", "invalid cell outlines skipped:"),
            out.skipped()
        ));
        report.removed("invalid_outline", "outlines", out.skipped() as u64, Some(name));
    }
    out.write(file, name)
        .with_context(|| layer.path.display().to_string())?;
    let source = layer.path.file_name().unwrap_or_default().to_string_lossy();
    isov_core::set_segmentation_source(file, name, &source)?;
    Ok(())
}

/// 基因去重：同一个 ID 只登记一次。
#[derive(Default)]
struct Genes {
    by_key: HashMap<Box<[u8]>, u32>,
    last: (Vec<u8>, u32),
}

impl Genes {
    /// 数据通常按基因或按细胞成串出现，先和上一个比较能省掉大部分哈希。
    fn get(&mut self, builder: &mut Builder, key: &[u8], name: impl FnOnce() -> String) -> u32 {
        if !self.by_key.is_empty() && self.last.0 == key {
            return self.last.1;
        }
        let id = match self.by_key.get(key) {
            Some(&id) => id,
            None => {
                let id = builder.add_gene(&String::from_utf8_lossy(key), &name());
                self.by_key.insert(key.into(), id);
                id
            }
        };
        self.last.0.clear();
        self.last.0.extend_from_slice(key);
        self.last.1 = id;
        id
    }
}
