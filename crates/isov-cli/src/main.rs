//! `isov`：给 agent 和脚本使用的命令行。
//!
//! 约定：stdout 只有一份 JSON 结果（或显式要求的 TSV）；进度和错误以单行 JSON 写到 stderr；
//! 从不交互提问；退出码稳定。

mod render;

use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::sync::Mutex;
use std::time::{Duration, Instant};

use anyhow::{Result, bail};
use clap::{Args, Parser, Subcommand, ValueEnum};
use isov_core::metadata::{Coloring, Legend, Values};
use isov_core::{Geometry, Problem, Progress, IsovFile};
use isov_import::{Job, Layer, Metadata, Placement};
use serde_json::{Value, json};

const AFTER_HELP: &str = "\
OUTPUT
  stdout  one JSON object per command (or TSV with `query --format tsv`)
  stderr  one JSON object per line: {\"progress\":{stage,fraction}}, {\"error\":{code,message,hint}}

EXIT CODES
  0 success   1 internal or I/O failure   2 invalid arguments   3 problem with the input (read error.hint)

COORDINATES
  All coordinates are micrometers; x points right, y points down. Boxes are X0,Y0,X1,Y1.

EMPTY AREAS
  `capture_spots` in `info` and `query` says why an area may be empty. null: the platform gives no
  list of capture spots, so the reason is unknown. All zero: no capture spot there. Otherwise the
  spots exist, inside or outside tissue, and a missing record means nothing was detected.

TYPICAL SESSION
  isov info raw_data/                          what is this, and how do I import it?
  isov import raw_data/ -o s.isov --image dapi.tif --cells mask.tif
  isov info s.isov                           extent, layers, gene count, how the file was made
  isov validate s.isov                       does it follow the format? for files written by other programs
  isov genes s.isov --search CD3             find gene names
  isov render s.isov --genes CD3D,TRAC,EPCAM --center 5200,3100 --size 80 -o roi.png
  isov query  s.isov --genes CD3D --bbox 5160,3060,5240,3140
  isov cells  s.isov --bbox 5160,3060,5240,3140 --vertices
  isov render s.isov --markers 'T cell:CD3D,CD3E,TRAC' --markers 'Epithelium:EPCAM,KRT8' -o sets.png
  isov add s.isov --metadata obs.csv         cell types, clusters, total UMIs, ... by cell_id
  isov add s.isov --metadata annotated.h5ad  the same from the obs table of an AnnData file
  isov add s.isov --cells Cellpose=a/mask.tif --cells StarDist=b/mask.tif
                                             boundaries of several programs, each a named layer
  isov render s.isov --cells StarDist --cells-style both --cells-color '#FFFF00' -o cells.png
  isov render s.isov --color-by cell_type --rotate 30 -o types.png
  isov render --view isov-view.json -o view.png
                                             what a person saved with `Save view…` in isov-viewer

To let a person judge the same place:
  isov-viewer s.isov --genes CD3D,TRAC,EPCAM --center 5200,3100 --size 80
  isov-viewer isov-view.json                 or a saved view; you can also write one yourself";

#[derive(Parser)]
#[command(name = "isov", version, about = "Read high-resolution spatial transcriptomics data of any platform, without loading it into memory, to check cell segmentation", after_help = AFTER_HELP)]
struct Cli {
    /// Do not report progress on stderr
    #[arg(long, global = true)]
    quiet: bool,
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Describe an iSOV file, or identify raw platform data and print the import command
    Info { path: PathBuf },
    /// Check an iSOV file against the format specification, reading every record. Exit code 3 if it is invalid
    Validate { file: PathBuf },
    /// Convert raw platform data into one iSOV file
    Import(ImportArgs),
    /// Add stain images, cell boundaries or cell metadata to an existing iSOV file
    Add(AddArgs),
    /// List genes by total UMI
    Genes {
        file: PathBuf,
        /// Case-insensitive substring of the gene name or id
        #[arg(long)]
        search: Option<String>,
        #[arg(long, default_value_t = 50)]
        limit: usize,
    },
    /// Expression records of some genes inside a box
    Query(QueryArgs),
    /// Cells whose outline touches a box
    Cells(CellsArgs),
    /// Draw expression, stain and cell boundaries of a region into a PNG
    Render(render::RenderArgs),
}

#[derive(Args)]
struct LayerArgs {
    /// Stain image (TIFF, PNG, JPEG); repeatable. The layer is named after the file unless NAME= is given
    #[arg(long = "image", value_name = "[NAME=]PATH")]
    images: Vec<String>,
    /// Cell boundaries (mask TIFF/PNG, GeoJSON, cellbin.gef, vertex CSV/Parquet, MERFISH GeoParquet or Atera cells.zarr.zip);
    /// repeatable, e.g. one per segmentation program. Named after the file unless NAME= is given
    #[arg(long = "cells", value_name = "[NAME=]PATH")]
    cells: Vec<String>,
    /// Pixel size of the given images and masks. Omit to use the platform registration
    #[arg(long, value_name = "UM")]
    um_per_px: Option<f64>,
    /// Position of the top-left pixel; requires --um-per-px
    #[arg(long, value_name = "X,Y", value_parser = numbers::<2>, requires = "um_per_px", allow_hyphen_values = true)]
    offset_um: Option<[f64; 2]>,
    /// One row per cell (csv, tsv, parquet) with a cell_id column, or an AnnData .h5ad file, of which
    /// obs is read; repeatable. Columns become
    /// continuous or categorical metadata; a column of the same name is replaced
    #[arg(long = "metadata", value_name = "PATH")]
    metadata: Vec<PathBuf>,
    /// Boundary layer the metadata describes; defaults to the last --cells, else the first layer in the file
    #[arg(long, value_name = "NAME", requires = "metadata")]
    metadata_layer: Option<String>,
}

impl LayerArgs {
    fn metadata(&self) -> Vec<Metadata> {
        self.metadata.iter().map(|p| Metadata { path: p.clone(), layer: self.metadata_layer.clone() }).collect()
    }

    fn layers(&self) -> (Vec<Layer>, Vec<Layer>) {
        let placement = self.um_per_px.map(|um_per_px| Placement { um_per_px, offset_um: self.offset_um.unwrap_or_default() });
        let make = |v: &[String]| v.iter().map(|s| Layer { placement, ..named(s) }).collect();
        (make(&self.images), make(&self.cells))
    }
}

/// `名称=路径` 或单独的路径。路径本身可能含有等号，所以先看整段是不是一个文件。
fn named(s: &str) -> Layer {
    match s.split_once('=') {
        Some((name, path)) if !name.contains(['/', '\\']) && !Path::new(s).exists() => {
            Layer { name: Some(name.to_owned()), ..Layer::new(path.into()) }
        }
        _ => Layer::new(s.into()),
    }
}

#[derive(Args)]
struct ImportArgs {
    /// .gem(.gz), .gef, Visium or Atera output folder, matrix folder, transcript CSV/Parquet or folder
    input: PathBuf,
    #[arg(short, long)]
    output: PathBuf,
    #[command(flatten)]
    layers: LayerArgs,
    /// Sample name stored in the file
    #[arg(long)]
    sample: Option<String>,
    /// Center-to-center spot distance. Matrix folders only; positions there carry no unit
    #[arg(long, value_name = "UM")]
    pitch_um: Option<f64>,
    /// Micrometers per transcript or cell center coordinate unit. Overrides the detected CosMx pixel size
    #[arg(long, value_name = "UM")]
    unit_um: Option<f64>,
    /// Also index individual molecules with IDs, assignments and metadata (transcript tables and Atera)
    #[arg(long)]
    transcript_metadata: bool,
    /// Replace the output if it exists
    #[arg(long)]
    overwrite: bool,
}

#[derive(Args)]
struct AddArgs {
    file: PathBuf,
    #[command(flatten)]
    layers: LayerArgs,
}

#[derive(Clone, Copy, ValueEnum)]
enum Format {
    Json,
    Tsv,
}

#[derive(Args)]
struct QueryArgs {
    file: PathBuf,
    /// Comma-separated gene names or ids
    #[arg(long, value_delimiter = ',', required = true)]
    genes: Vec<String>,
    /// X0,Y0,X1,Y1 in micrometers; defaults to the whole slide
    #[arg(long, value_parser = numbers::<4>, allow_hyphen_values = true)]
    bbox: Option<[f64; 4]>,
    /// 0 = native resolution; each level merges 2 × 2 spots
    #[arg(long, default_value_t = 0)]
    level: u32,
    /// Maximum rows returned; the total is always reported (JSON only)
    #[arg(long, default_value_t = 2000)]
    limit: usize,
    #[arg(long, value_enum, default_value_t = Format::Json)]
    format: Format,
}

#[derive(Args)]
struct CellsArgs {
    file: PathBuf,
    #[arg(long, value_parser = numbers::<4>, allow_hyphen_values = true)]
    bbox: [f64; 4],
    /// Boundary layer; defaults to the first one
    #[arg(long)]
    layer: Option<String>,
    /// Include the outline of every cell
    #[arg(long)]
    vertices: bool,
    #[arg(long, default_value_t = 500)]
    limit: usize,
}

pub fn numbers<const N: usize>(s: &str) -> Result<[f64; N], String> {
    let v = s.split(',').map(|p| p.trim().parse::<f64>().map_err(|e| format!("{p:?}: {e}"))).collect::<Result<Vec<_>, _>>()?;
    if v.iter().any(|x| !x.is_finite()) {
        return Err("numbers must be finite".into());
    }
    v.try_into().map_err(|v: Vec<f64>| format!("expected {N} comma-separated numbers, got {}", v.len()))
}

fn main() -> ExitCode {
    // 错误码和字段名供程序判断，文字固定用英文，不随系统语言变化。
    isov_core::lang::set_chinese(false);
    let cli = match Cli::try_parse() {
        Ok(cli) => cli,
        Err(e) if e.use_stderr() => {
            let text = e.to_string();
            let message = text.lines().next().unwrap_or_default().trim_start_matches("error: ").to_owned();
            fail("invalid_arguments", &message, text.split_once('\n').map_or("", |t| t.1).trim());
            return ExitCode::from(2);
        }
        Err(e) => {
            print!("{e}");
            return ExitCode::SUCCESS;
        }
    };
    match run(cli) {
        Ok(()) => ExitCode::SUCCESS,
        // 下游（如 head）提前关闭管道不是错误。
        Err(e) if e.downcast_ref::<std::io::Error>().is_some_and(|e| e.kind() == std::io::ErrorKind::BrokenPipe) => {
            ExitCode::SUCCESS
        }
        Err(e) => match e.downcast_ref::<Problem>() {
            Some(p) => {
                fail(p.code, &format!("{e:#}"), &p.hint);
                ExitCode::from(3)
            }
            None => {
                fail("failed", &format!("{e:#}"), "");
                ExitCode::from(1)
            }
        },
    }
}

fn fail(code: &str, message: &str, hint: &str) {
    let mut error = json!({ "code": code, "message": message });
    if !hint.is_empty() {
        error["hint"] = hint.into();
    }
    eprintln!("{}", json!({ "error": error }));
}

fn emit(v: Value) -> Result<()> {
    let mut out = std::io::stdout().lock();
    writeln!(out, "{v}")?;
    Ok(())
}

/// 每秒最多一行进度；阶段变化时立即报告。
fn progress(quiet: bool) -> Progress {
    if quiet {
        return Progress::none();
    }
    let last = Mutex::new((Instant::now() - Duration::from_secs(9), String::new()));
    Progress::new(move |stage, fraction| {
        let mut last = last.lock().unwrap();
        if last.1 != stage || last.0.elapsed() > Duration::from_secs(1) {
            *last = (Instant::now(), stage.to_owned());
            eprintln!("{}", json!({ "progress": { "stage": stage, "fraction": (fraction * 100.0).round() / 100.0 } }));
        }
        true
    })
}

fn run(cli: Cli) -> Result<()> {
    let progress = progress(cli.quiet);
    match cli.command {
        Command::Info { path } => emit(info(&path)?),
        Command::Validate { file } => validate(&file, &progress),
        Command::Import(a) => {
            let ((images, cells), metadata) = (a.layers.layers(), a.layers.metadata());
            let mut job = Job::new(a.input, a.output.clone());
            job.transcript_metadata = a.transcript_metadata;
            (job.images, job.cells, job.metadata, job.sample) = (images, cells, metadata, a.sample);
            (job.pitch_um, job.unit_um, job.overwrite) = (a.pitch_um, a.unit_um, a.overwrite);
            let notes = isov_import::run(&job, &progress)?;
            done(&a.output, notes)
        }
        Command::Add(a) => {
            let ((images, cells), metadata) = (a.layers.layers(), a.layers.metadata());
            if images.is_empty() && cells.is_empty() && metadata.is_empty() {
                bail!(Problem::new("nothing_to_add", "no layer given", "pass --image, --cells or --metadata"));
            }
            let notes = isov_import::add_layers(&a.file, &images, &cells, &metadata, &progress)?;
            done(&a.file, notes)
        }
        Command::Genes { file, search, limit } => genes(&file, search.as_deref(), limit),
        Command::Query(a) => query(&a),
        Command::Cells(a) => cells(&a),
        Command::Render(a) => emit(render::run(&a)?),
    }
}

fn done(path: &Path, notes: Vec<String>) -> Result<()> {
    let mut v = describe(path)?;
    v["notes"] = notes.into();
    emit(v)
}

fn info(path: &Path) -> Result<Value> {
    if path.is_file() {
        match IsovFile::open(path) {
            Ok(_) => return describe(path),
            Err(e) if e.downcast_ref::<Problem>().is_some_and(|p| p.code == "not_isov") => {}
            Err(e) => return Err(e),
        }
    }
    let d = isov_import::detect(path)?;
    let mut argv = vec!["isov".to_owned(), "import".into(), path.display().to_string(), "-o".into(), format!("{}.isov", d.sample)];
    if d.platform.needs_pitch() {
        argv.extend(["--pitch-um".into(), d.pitch_um.to_string()]);
    }
    if let Some(unit) = d.cosmx_unit_um {
        argv.extend(["--unit-um".into(), unit.to_string()]);
    }
    for image in &d.images {
        argv.extend(["--image".into(), image.display().to_string()]);
    }
    for c in &d.cells {
        argv.extend(["--cells".into(), c.display().to_string()]);
    }
    if let (Some(meta), Some(first)) = (&d.metadata, d.cells.first()) {
        argv.extend(["--metadata".into(), meta.display().to_string(), "--metadata-layer".into(), isov_import::stem(first)]);
    }
    let mut v = json!({
        "kind": "raw",
        "platform": d.platform.id(),
        "description": d.label(),
        "expression": d.path,
        "images_found": d.images,
        "metadata_found": d.metadata,
        "cells_found": d.cells,
        "import_command": argv,
    });
    if let Some(check) = d.warning {
        v["check"] = check.into();
    } else if d.platform.needs_pitch() {
        v["check"] = format!("verify the center-to-center spacing: --pitch-um {}", d.pitch_um).into();
    }
    Ok(v)
}

fn validate(path: &Path, progress: &Progress) -> Result<()> {
    let report = isov_core::validate::validate(path, progress)?;
    let mut v = json!({ "kind": "validation", "path": path, "valid": report.is_valid() });
    v.as_object_mut().unwrap().extend(serde_json::to_value(&report)?.as_object().cloned().unwrap_or_default());
    emit(v)?;
    if !report.is_valid() {
        bail!(Problem::new(
            "invalid_file",
            format!("{} does not follow the iSOV format: {} kinds of errors", path.display(), report.errors.len()),
            "see `errors` on stdout; the format is described in docs/FORMAT.md",
        ));
    }
    Ok(())
}

fn describe(path: &Path) -> Result<Value> {
    let f = IsovFile::open(path)?;
    let g = f.geometry;
    let box_um = extent(&f);
    let images: Vec<Value> = f
        .images
        .iter()
        .map(|i| json!({ "name": i.name, "size_px": [i.width, i.height], "channels": i.channels, "pixel_to_um": i.transform.0 }))
        .collect();
    let cells = f
        .segmentations
        .iter()
        .map(|n| {
            let s = f.segmentation(n)?;
            let metadata = f.metadata_names(n)?.iter().map(|c| summary(&f, n, c)).collect::<Result<Vec<_>>>()?;
            Ok(json!({
                "name": n,
                "source": f.segmentation_source(n),
                "cells": s.n_cells(),
                "median_diameter_um": round(s.median_diameter_um),
                "metadata": metadata,
            }))
        })
        .collect::<Result<Vec<_>>>()?;
    Ok(json!({
        "kind": "isov",
        "path": path,
        "format_version": f.version,
        "sample": f.sample,
        "platform": f.platform,
        "bbox_um": box_um.map(round),
        "spot": { "shape": g.spot_shape.as_str(), "size_um": g.spot_um, "grid_um": g.unit_um },
        "genes": f.genes.len(),
        "records": f.n_records,
        "total_umi": f.total_count,
        "exon_umi": f.exon_count,
        "transcripts": f.transcripts.as_ref().map(|t| json!({"rows": t.count(), "columns": t.columns})),
        "capture_spots": f.capture.as_ref().map(|c| capture([c.in_tissue, c.outside_tissue, c.tissue_unknown])),
        "images": images,
        "cells": cells,
        "provenance": f.provenance()?,
    }))
}

/// 一列 metadata 的概况：数值列给出颜色两端的值，分类列给出每类的细胞数。
fn summary(f: &IsovFile, layer: &str, name: &str) -> Result<Value> {
    let c = Coloring::new(f.metadata(layer, name)?);
    let mut v = json!({ "name": name, "missing": c.missing });
    match c.legend {
        Legend::Range(r) => {
            v["kind"] = "continuous".into();
            v["p2_p98"] = json!(r);
        }
        Legend::Labels(l) => {
            v["kind"] = "category".into();
            v["categories"] = l.into_iter().map(|(l, n)| json!([l, n])).collect();
        }
    }
    Ok(v)
}

fn capture([tissue, outside, unknown]: [u64; 3]) -> Value {
    json!({ "in_tissue": tissue, "outside_tissue": outside, "tissue_unknown": unknown })
}

pub fn round(v: f64) -> f64 {
    (v * 1000.0).round() / 1000.0
}

pub fn extent(f: &IsovFile) -> [f64; 4] {
    let [x, y] = f.geometry.origin_um;
    let [w, h] = f.size_um();
    [x, y, x + w, y + h]
}

pub fn find_gene(f: &IsovFile, name: &str) -> Result<u32> {
    if let Some(g) = f.find_gene(name) {
        return Ok(g);
    }
    let q = name.trim().to_uppercase();
    let prefix: String = q.chars().take(3).collect();
    let mut near: Vec<_> = f.genes.iter().filter(|g| g.name.to_uppercase().starts_with(&prefix)).collect();
    near.sort_by_key(|g| std::cmp::Reverse(g.total));
    let hint = if near.is_empty() {
        "list genes with `isov genes FILE --search TEXT`".to_owned()
    } else {
        format!("similar names: {}", near.iter().take(8).map(|g| g.name.as_str()).collect::<Vec<_>>().join(", "))
    };
    bail!(Problem::new("gene_not_found", format!("gene {name:?} is not in this file"), hint))
}

pub fn find_layer<'a>(names: &'a [String], wanted: Option<&str>, what: &str) -> Result<&'a String> {
    let found = match wanted {
        Some(w) => names.iter().find(|n| *n == w),
        None => names.first(),
    };
    match found {
        Some(n) => Ok(n),
        None if names.is_empty() => bail!(Problem::new(
            "layer_not_found",
            format!("the file has no {what} layer"),
            format!("add one with `isov add FILE --{what} PATH`"),
        )),
        None => bail!(Problem::new(
            "layer_not_found",
            format!("no {what} layer named {:?}", wanted.unwrap_or_default()),
            format!("available: {}", names.join(", ")),
        )),
    }
}

pub fn check_box(b: [f64; 4]) -> Result<[f64; 4]> {
    if b[2] > b[0] && b[3] > b[1] {
        return Ok(b);
    }
    bail!(Problem::new("invalid_box", format!("empty box {b:?}"), "use X0,Y0,X1,Y1 with X1 > X0 and Y1 > Y0"))
}

/// 与盒子相交的四叉树节点。
pub fn nodes(f: &IsovFile, level: u32, b: [f64; 4]) -> Vec<(u32, u32)> {
    let g = &f.geometry;
    let side = g.unit_um * g.tile_size as f64 * (1u64 << level) as f64;
    let last = [f.width, f.height].map(|n| ((n - 1) / g.tile_size) >> level);
    let range = |k: usize| {
        let at = |v: f64| ((v - g.origin_um[k]) / side).floor();
        (at(b[k]).max(0.0) as u32, at(b[k + 2]).min(last[k] as f64))
    };
    let ((x0, x1), (y0, y1)) = (range(0), range(1));
    if x1 < 0.0 || y1 < 0.0 {
        return Vec::new();
    }
    (y0..=y1 as u32).flat_map(|y| (x0..=x1 as u32).map(move |x| (x, y))).collect()
}

/// 节点内一格的中心，微米。
pub fn center(g: &Geometry, level: u32, node: (u32, u32), bin: (u16, u16)) -> [f64; 2] {
    let size = (1u64 << level) as f64;
    let at = |n: u32, b: u16, o: f64| o + ((n as f64 * g.tile_size as f64 + b as f64 + 0.5) * size) * g.unit_um;
    [at(node.0, bin.0, g.origin_um[0]), at(node.1, bin.1, g.origin_um[1])]
}

fn genes(path: &Path, search: Option<&str>, limit: usize) -> Result<()> {
    let f = IsovFile::open(path)?;
    let q = search.unwrap_or_default().to_uppercase();
    let mut hits: Vec<_> =
        f.genes.iter().filter(|g| g.name.to_uppercase().contains(&q) || g.id.to_uppercase().contains(&q)).collect();
    hits.sort_by_key(|g| std::cmp::Reverse(g.total));
    let rows: Vec<Value> = hits.iter().take(limit).map(|g| json!([g.name, g.id, g.total])).collect();
    emit(json!({
        "matches": hits.len(),
        "truncated": hits.len() > limit,
        "columns": ["name", "id", "total_umi"],
        "rows": rows,
    }))
}

fn query(a: &QueryArgs) -> Result<()> {
    let f = IsovFile::open(&a.file)?;
    let b = check_box(a.bbox.unwrap_or_else(|| extent(&f)))?;
    if a.level > f.top_level() {
        bail!(Problem::new("invalid_level", format!("level {}", a.level), format!("this file has levels 0 to {}", f.top_level())));
    }
    let genes = a.genes.iter().map(|g| find_gene(&f, g)).collect::<Result<Vec<_>>>()?;
    let mut out = std::io::BufWriter::new(std::io::stdout().lock());
    let tsv = matches!(a.format, Format::Tsv);
    if tsv {
        writeln!(out, "gene\tx_um\ty_um\tumi")?;
    }
    let (mut rows, mut total) = (Vec::new(), 0u64);
    let mut per_gene = serde_json::Map::new();
    for &g in &genes {
        let name = &f.genes[g as usize].name;
        let index = f.gene_index(g)?;
        let mut umi = 0u64;
        for node in nodes(&f, a.level, b) {
            for bin in f.bins(&index, a.level, node.0, node.1)? {
                let [x, y] = center(&f.geometry, a.level, node, (bin.x, bin.y));
                if x < b[0] || x >= b[2] || y < b[1] || y >= b[3] {
                    continue;
                }
                (total, umi) = (total + 1, umi + bin.count as u64);
                if tsv {
                    writeln!(out, "{name}\t{}\t{}\t{}", round(x), round(y), bin.count)?;
                } else if rows.len() < a.limit {
                    rows.push(json!([name, round(x), round(y), bin.count]));
                }
            }
        }
        per_gene.insert(name.clone(), umi.into());
    }
    if !tsv {
        let v = json!({
            "bbox_um": b.map(round),
            "bin_um": f.geometry.unit_um * (1u64 << a.level) as f64,
            "umi_by_gene": per_gene,
            "capture_spots": f.capture_in(b)?.map(capture),
            "total_rows": total,
            "truncated": total > rows.len() as u64,
            "columns": ["gene", "x_um", "y_um", "umi"],
            "rows": rows,
        });
        writeln!(out, "{v}")?;
    }
    out.flush()?;
    Ok(())
}

/// 一个细胞：在图层里的序号、编号、轮廓。
pub struct Found {
    pub index: u64,
    pub id: String,
    pub points: Vec<[f32; 2]>,
}

/// 盒子附近的细胞。
pub fn cells_in(f: &IsovFile, layer: &str, b: [f64; 4]) -> Result<Vec<Found>> {
    let s = f.segmentation(layer)?;
    let mut out = Vec::new();
    for y in s.tile_range(0, 1, b[1], b[3]) {
        for x in s.tile_range(0, 0, b[0], b[2]) {
            let batch = s.cells(0, x, y)?;
            for (i, w) in batch.start.windows(2).enumerate() {
                let pts = &batch.vertices[w[0] as usize..w[1] as usize];
                let hit = |k: usize| {
                    let lo = pts.iter().map(|p| p[k]).fold(f32::MAX, f32::min) as f64;
                    let hi = pts.iter().map(|p| p[k]).fold(f32::MIN, f32::max) as f64;
                    hi >= b[k] && lo <= b[k + 2]
                };
                if hit(0) && hit(1) {
                    let index = batch.first_cell + i as u64;
                    out.push(Found { index, id: s.cell_id(index)?, points: pts.to_vec() });
                }
            }
        }
    }
    Ok(out)
}

fn cells(a: &CellsArgs) -> Result<()> {
    let f = IsovFile::open(&a.file)?;
    let b = check_box(a.bbox)?;
    let layer = find_layer(&f.segmentations, a.layer.as_deref(), "cells")?;
    let found = cells_in(&f, layer, b)?;
    let names = f.metadata_names(layer)?;
    let metadata = names.iter().map(|n| f.metadata(layer, n)).collect::<Result<Vec<_>>>()?;
    let rows: Vec<Value> = found
        .iter()
        .take(a.limit)
        .map(|Found { index, id, points: pts }| {
            let mid = |k: usize| round(pts.iter().map(|p| p[k] as f64).sum::<f64>() / pts.len() as f64);
            let mut row = vec![json!(id), json!(mid(0)), json!(mid(1))];
            if a.vertices {
                row.push(json!(pts.iter().map(|p| [round(p[0] as f64), round(p[1] as f64)]).collect::<Vec<_>>()));
            }
            row.extend(metadata.iter().map(|m| match m {
                Values::Continuous(v) => json!(round(v[*index as usize] as f64)),
                _ => json!(m.text(*index as usize)),
            }));
            Value::Array(row)
        })
        .collect();
    let mut columns = vec!["cell_id", "x_um", "y_um"];
    if a.vertices {
        columns.push("vertices_um");
    }
    columns.extend(names.iter().map(String::as_str));
    emit(json!({
        "layer": layer,
        "total_rows": found.len(),
        "truncated": found.len() > rows.len(),
        "columns": columns,
        "rows": rows,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn layer_names() {
        let dir = std::env::temp_dir().join(format!("isov-cli-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let odd = dir.join("a=b.tif");
        std::fs::write(&odd, "").unwrap();
        let odd = odd.to_str().unwrap();
        let get = |s: &str| (named(s).name, named(s).path);
        assert_eq!(get("Cellpose 3=out/mask.tif"), (Some("Cellpose 3".into()), "out/mask.tif".into()));
        assert_eq!(get("out/mask.tif"), (None, "out/mask.tif".into()));
        assert_eq!(get(odd), (None, odd.into()));
        assert_eq!(get("run/k=3/mask.tif"), (None, "run/k=3/mask.tif".into()));
        assert_eq!(get(&format!("X={odd}")), (Some("X".into()), odd.into()));
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
