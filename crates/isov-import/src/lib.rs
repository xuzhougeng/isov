//! 各平台原始数据到 iSOV 的转换。平台差异只存在于这个 crate。
//!
//! 新增一个平台只需要两步：在 [`detect`] 里认出它，再写一个把记录推给 `Builder` 的函数。

mod gef;
mod image;
mod mask;
mod metadata;
mod mtx;
mod polygons;
mod table;
mod visium_hd;

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, bail};
use rust_hdf5::H5File;
use isov_core::lang::tr;
use isov_core::{Affine, Builder, Problem, Progress, IsovFile};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Platform {
    StereoGem,
    StereoGef,
    VisiumHd,
    SpotMatrix,
    Transcripts,
}

impl Platform {
    /// 写入文件、也供命令行使用的稳定名称。
    pub fn id(self) -> &'static str {
        match self {
            Self::StereoGem | Self::StereoGef => "stereo-seq",
            Self::VisiumHd => "visium-hd",
            Self::SpotMatrix => "spot-matrix",
            Self::Transcripts => "transcripts",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            Self::StereoGem => "Stereo-seq (GEM)",
            Self::StereoGef => "Stereo-seq (GEF)",
            Self::VisiumHd => "Visium HD (2 µm)",
            Self::SpotMatrix => tr("矩阵 + 坐标（百创 S3000 等）", "Matrix + positions (BMK S3000, ...)"),
            Self::Transcripts => tr("转录本坐标表（Xenium 等）", "Transcript table (Xenium, ...)"),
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
    /// 实际要读取的文件或目录。
    pub path: PathBuf,
    pub images: Vec<PathBuf>,
    pub cells: Vec<PathBuf>,
    pub sample: String,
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
        Self { path, name: None, placement: None }
    }

    fn name(&self) -> String {
        self.name.as_deref().map(str::trim).map_or_else(|| stem(&self.path), str::to_owned)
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
    pub pitch_um: f64,
    /// 转录本表里一个坐标单位等于多少微米。
    pub unit_um: f64,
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
            pitch_um: BMK_S3000_PITCH_UM,
            unit_um: 1.0,
            images: Vec::new(),
            cells: Vec::new(),
            metadata: Vec::new(),
            overwrite: false,
        }
    }
}

/// 导入过程中值得告诉用户的事，例如跳过了多少无效轮廓。
pub type Notes = Vec<String>;

fn exists(dir: &Path, names: &[&str]) -> Option<PathBuf> {
    names.iter().map(|n| dir.join(n)).find(|p| p.exists())
}

fn lower_name(path: &Path) -> String {
    path.file_name().unwrap_or_default().to_string_lossy().to_lowercase()
}

/// 去掉所有已知扩展名的文件名。
pub fn stem(path: &Path) -> String {
    let mut name = path.file_name().unwrap_or_default().to_string_lossy().into_owned();
    while let Some((head, ext)) = name.rsplit_once('.') {
        let known = [
            "gz", "gem", "gef", "cellbin", "tissue", "raw", "isov", "h5", "tif", "tiff", "ome", "png", "jpg", "jpeg", "csv",
            "tsv", "txt", "parquet", "geojson", "json",
        ];
        if head.is_empty() || !known.contains(&ext.to_lowercase().as_str()) {
            break;
        }
        name = head.to_owned();
    }
    name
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
        path: path.to_owned(),
        images: Vec::new(),
        cells: Vec::new(),
        sample: stem(path),
    };
    let mut hit = if path.is_dir() {
        if let Some(bin) = visium_hd::find(path) {
            let mut d = found(Platform::VisiumHd, &bin);
            for root in path.ancestors().take(3).chain(bin.ancestors().take(4)) {
                for seg in ["segmented_outputs/cell_segmentations.geojson", "segmented_outputs/nucleus_segmentations.geojson"] {
                    let p = root.join(seg);
                    if p.exists() && !d.cells.contains(&p) {
                        d.cells.push(p);
                    }
                }
            }
            Some(d)
        } else if mtx::find(path).is_some() {
            Some(found(Platform::SpotMatrix, path))
        } else if let Some(t) = exists(path, &["transcripts.parquet", "transcripts.csv.gz", "detected_transcripts.csv"]) {
            let mut d = found(Platform::Transcripts, &t);
            d.cells.extend(exists(path, &["cell_boundaries.parquet", "cell_boundaries.csv.gz"]));
            Some(d)
        } else {
            None
        }
    } else {
        let name = lower_name(path);
        if name.ends_with(".gef") {
            match gef::has_expression(path)? {
                true => Some(found(Platform::StereoGef, path)),
                false => None,
            }
        } else if table::is_table(&name) {
            match table::kind(path)? {
                table::Kind::Gem => Some(found(Platform::StereoGem, path)),
                table::Kind::Transcripts => Some(found(Platform::Transcripts, path)),
                table::Kind::Unknown(_) => None,
            }
        } else if name.ends_with("matrix.mtx.gz") || name.ends_with("matrix.mtx") {
            path.parent().filter(|p| mtx::find(p).is_some()).map(|p| found(Platform::SpotMatrix, p))
        } else {
            None
        }
    };
    if let Some(d) = &mut hit {
        if path.is_dir() {
            d.sample = stem(&path.canonicalize().unwrap_or_else(|_| path.to_owned()));
        }
        return Ok(d.clone());
    }
    bail!(Problem::new(
        "unrecognized_input",
        format!("{}: {}", tr("认不出这是哪种表达数据", "not a recognized expression dataset"), path.display()),
        tr(
            "支持：.gem(.gz)、含 bin1 的 .gef、Visium HD 输出目录、matrix.mtx + barcodes_pos 目录、含 gene/x/y 列的 csv 或 parquet",
            "supported: .gem(.gz); .gef with bin1; a Visium HD output folder; a folder with matrix.mtx + barcodes_pos; csv or parquet with gene/x/y columns",
        ),
    ))
}

/// 完整导入。先写临时文件，全部成功后才改名，所以失败或取消不会留下半个文件。
pub fn run(job: &Job, progress: &Progress) -> Result<Notes> {
    let found = detect(&job.input)?;
    if job.output.exists() && !job.overwrite {
        bail!(Problem::new(
            "output_exists",
            format!("{}: {}", tr("输出文件已存在", "output already exists"), job.output.display()),
            tr("换一个文件名，或允许覆盖", "choose another path or pass --overwrite"),
        ));
    }
    for path in job.images.iter().chain(&job.cells).map(|l| &l.path).chain(job.metadata.iter().map(|m| &m.path)) {
        check_exists(path)?;
    }
    for (what, v) in [("pitch_um", job.pitch_um), ("unit_um", job.unit_um)] {
        if !(v > 0.0 && v.is_finite()) {
            bail!(Problem::new("invalid_value", format!("{what} = {v}"), tr("必须是正数", "must be a positive number")));
        }
    }
    check_names(&job.images, &[])?;
    check_names(&job.cells, &[])?;
    let mut partial = job.output.clone().into_os_string();
    partial.push(".partial");
    let partial = Partial(PathBuf::from(partial));
    let sample = job.sample.clone().unwrap_or_else(|| found.sample.clone());

    let mut notes = Notes::new();
    let pixel = match found.platform {
        Platform::StereoGem => table::import_gem(&found.path, &partial.0, &sample, progress, &mut notes)?,
        Platform::StereoGef => gef::import(&found.path, &partial.0, &sample, progress)?,
        Platform::VisiumHd => visium_hd::import(&found.path, &partial.0, &sample, progress)?,
        Platform::SpotMatrix => mtx::import(&found.path, &partial.0, &sample, job.pitch_um, progress, &mut notes)?,
        Platform::Transcripts => {
            table::import_transcripts(&found.path, &partial.0, &sample, job.unit_um, progress, &mut notes)?
        }
    };
    let file = H5File::open_rw(&partial.0)?;
    if let Some(p) = pixel {
        isov_core::set_pixel_transform(&file, p)?;
    }
    add_to(&file, pixel, &job.images, &job.cells, &job.metadata, progress, &mut notes)?;
    file.close()?;
    std::fs::rename(&partial.0, &job.output)
        .with_context(|| format!("{} {}", tr("无法写入", "cannot write"), job.output.display()))?;
    Ok(notes)
}

/// 给已有的 iSOV 文件追加图像、细胞边界或细胞 metadata。在副本上操作，成功后替换，原文件不会损坏。
pub fn add_layers(path: &Path, images: &[Layer], cells: &[Layer], metadata: &[Metadata], progress: &Progress) -> Result<Notes> {
    for path in images.iter().chain(cells).map(|l| &l.path).chain(metadata.iter().map(|m| &m.path)) {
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
    let mut notes = Notes::new();
    let file = H5File::open_rw(&partial.0)?;
    add_to(&file, pixel, images, cells, metadata, progress, &mut notes)?;
    file.close()?;
    std::fs::rename(&partial.0, path)?;
    Ok(notes)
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
    for (i, layer) in layers.iter().enumerate() {
        let name = layer.name();
        if name.is_empty() || name.contains(['/', '\0']) || name == "." || name == ".." {
            bail!(Problem::new(
                "invalid_layer_name",
                format!("{}: {name:?}", tr("图层名称无效", "invalid layer name")),
                tr("名称不能为空，也不能含有斜杠", "the name must not be empty or contain a slash"),
            ));
        }
        if existing.contains(&name) || layers[..i].iter().any(|l| l.name() == name) {
            bail!(Problem::new(
                "duplicate_layer",
                format!("{}: {name}", tr("已经有同名图层", "a layer with this name already exists")),
                tr("换一个名称，例如分割软件的名字", "give it another name, such as the segmentation program; on the command line: --cells Cellpose=mask.tif"),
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
    notes: &mut Notes,
) -> Result<()> {
    let place = |layer: &Layer| -> Option<Affine> {
        layer.placement.map(|p| Affine::scale_offset(p.um_per_px, p.offset_um)).or(pixel)
    };
    let need = |layer: &Layer| {
        place(layer).ok_or_else(|| {
            Problem::new(
                "missing_pixel_size",
                format!("{}: {}", tr("不知道像素大小", "unknown pixel size"), layer.path.display()),
                tr("请填写每像素多少微米", "pass the pixel size, e.g. --um-per-px 0.2125"),
            )
        })
    };
    for layer in images {
        image::import(file, &layer.path, &layer.name(), need(layer)?, progress)
            .with_context(|| layer.path.display().to_string())?;
    }
    for layer in cells {
        let name = lower_name(&layer.path);
        let mut out = isov_core::SegmentationWriter::new();
        let context = || layer.path.display().to_string();
        progress.report(tr("读取细胞边界", "Reading cell boundaries"), 0.0)?;
        if name.ends_with(".gef") {
            gef::import_cells(&layer.path, &mut out, progress)
        } else if [".geojson", ".json"].iter().any(|e| name.strip_suffix(".gz").unwrap_or(&name).ends_with(e)) {
            need(layer).map_err(Into::into).and_then(|t| polygons::import_geojson(&layer.path, t, &mut out, progress))
        } else if table::is_table(&name) {
            // 顶点表约定为微米，除非显式给出像素大小。
            let t = layer.placement.map_or(Affine::scale_offset(1.0, [0.0; 2]), |p| Affine::scale_offset(p.um_per_px, p.offset_um));
            table::import_vertices(&layer.path, t, &mut out, progress)
        } else {
            need(layer).map_err(Into::into).and_then(|t| mask::import(&layer.path, t, &mut out, progress))
        }
        .with_context(context)?;
        if out.skipped() > 0 {
            notes.push(format!(
                "{}: {} {}",
                layer.name(),
                tr("跳过了无效的细胞轮廓，数量", "invalid cell outlines skipped:"),
                out.skipped()
            ));
        }
        out.write(file, &layer.name()).with_context(context)?;
        let source = layer.path.file_name().unwrap_or_default().to_string_lossy();
        isov_core::set_segmentation_source(file, &layer.name(), &source)?;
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
        let layer = m.layer.clone().or_else(|| cells.last().map(Layer::name)).or_else(|| known.first().cloned());
        let Some(layer) = layer.filter(|l| known.contains(l)) else {
            bail!(Problem::new(
                "layer_not_found",
                tr("没有可以对应 metadata 的细胞边界", "there is no cell boundary layer for the metadata"),
                match known.is_empty() {
                    true => tr("metadata 按细胞编号对应，请同时添加细胞边界", "metadata is matched by cell id; add cell boundaries too").to_owned(),
                    false => format!("{} {}", tr("已有的边界图层：", "available boundary layers:"), known.join(", ")),
                },
            ))
        };
        metadata::import(file, &m.path, &layer, progress, notes).with_context(|| m.path.display().to_string())?;
    }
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
