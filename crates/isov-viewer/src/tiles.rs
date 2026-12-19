//! 瓦片的后台加载与有上限的缓存。
//!
//! 界面每帧提交“当前视野需要哪些瓦片”。新列表直接替换旧列表，
//! 所以移动或缩放后，已经离开视野的请求自动作废。

use std::collections::{HashMap, HashSet};
use std::sync::{Arc, Condvar, Mutex};

use anyhow::{Context, Result};
use crossbeam_channel::{Receiver, Sender};
use eframe::egui;
use isov_core::metadata::{Coloring, MISSING};
use isov_core::{GeneIndex, GeneSet, IsovFile, Segmentation, read::CellBatch};

use crate::gpu::{CellVertex, Gpu, Shape};
use crate::review::Review;

/// 瓦片缓存上限。
const CACHE_BYTES: usize = 256 << 20;
pub const IMAGE_TILE: u32 = 512;
pub const DENSITY_TILE: u32 = 256;

/// 用哪一列 metadata 给细胞着色。
#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub struct Column {
    pub layer: u32,
    pub index: u32,
    /// 用户要求把数值当分类看，或反过来。
    pub flipped: bool,
}

/// 细胞内部填什么颜色。
#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub enum Paint {
    /// 这个边界图层的细胞都是同一个颜色。
    Solid(u32),
    By(Column),
}

impl Paint {
    pub fn layer(self) -> u32 {
        match self {
            Self::Solid(layer) | Self::By(Column { layer, .. }) => layer,
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub enum Source {
    /// 基因组合的编号，见 [`Tiles::genes`]。
    Genes(u32),
    Transcripts(Review),
    Density,
    Image(u32),
    Cells(u32),
    /// 填色的细胞多边形，瓦片划分与 `Cells` 相同。
    Fill(Paint),
    /// 全部细胞的中心，只有一块。
    Dots(Paint),
}

#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub struct Key {
    pub source: Source,
    pub level: u32,
    pub x: u32,
    pub y: u32,
}

pub struct Tile {
    /// 没有内容的瓦片也要缓存，避免反复读取。
    pub shape: Option<Shape>,
    pub size: [u32; 2],
    pub cells: Option<CellBatch>,
    pub molecules: Option<isov_core::transcripts::TranscriptTile>,
    bytes: usize,
}

struct Entry {
    tile: Arc<Tile>,
    used: u64,
}

enum Loaded {
    Tile(Key, Result<Tile>),
    Index(u32, Result<GeneIndex>),
    Cells(u32, Result<Segmentation>),
    Coloring(Column, Result<Coloring>),
}

#[derive(Default)]
struct Queue {
    genes: Vec<u32>,
    layers: Vec<u32>,
    columns: Vec<Column>,
    /// 按优先级从低到高，从末尾取。
    tiles: Vec<Job>,
    busy: HashSet<Key>,
    closed: bool,
}

struct Job {
    key: Key,
    genes: Option<Arc<GeneSet>>,
    cells: Option<Arc<Segmentation>>,
    coloring: Option<Arc<Coloring>>,
}

struct Shared {
    file: IsovFile,
    /// 每个边界图层的 metadata 列名。
    columns: Vec<Vec<String>>,
    /// 每个边界图层导入时的文件名。
    sources: Vec<Option<String>>,
    gpu: Arc<Gpu>,
    density_full: f32,
    queue: Mutex<Queue>,
    wake: Condvar,
}

pub struct Tiles {
    shared: Arc<Shared>,
    results: Receiver<Loaded>,
    cache: HashMap<Key, Entry>,
    bytes: usize,
    frame: u64,
    missing: Vec<Key>,
    indexes: HashMap<u32, Option<Arc<GeneIndex>>>,
    sets: HashMap<Vec<u32>, (u32, Option<Arc<GeneSet>>)>,
    cells: HashMap<u32, Option<Arc<Segmentation>>>,
    colorings: HashMap<Column, Option<Arc<Coloring>>>,
    pub error: Option<String>,
}

impl Drop for Tiles {
    fn drop(&mut self) {
        self.shared.queue.lock().unwrap().closed = true;
        self.shared.wake.notify_all();
    }
}

impl Tiles {
    pub fn new(file: IsovFile, gpu: Arc<Gpu>, ctx: &egui::Context) -> Result<Self> {
        let density_full = density_scale(&file)?;
        let columns = file.segmentations.iter().map(|s| file.metadata_names(s)).collect::<Result<_>>()?;
        let sources = file.segmentations.iter().map(|s| file.segmentation_source(s)).collect();
        let shared = Arc::new(Shared { file, columns, sources, gpu, density_full, queue: Default::default(), wake: Condvar::new() });
        let (send, results) = crossbeam_channel::unbounded();
        let n = std::thread::available_parallelism().map_or(4, |n| n.get()).clamp(2, 8);
        for _ in 0..n {
            let (shared, send, ctx) = (shared.clone(), send.clone(), ctx.clone());
            std::thread::spawn(move || work(&shared, &send, &ctx));
        }
        Ok(Self {
            shared,
            results,
            cache: HashMap::new(),
            bytes: 0,
            frame: 0,
            missing: Vec::new(),
            indexes: HashMap::new(),
            sets: HashMap::new(),
            cells: HashMap::new(),
            colorings: HashMap::new(),
            error: None,
        })
    }

    pub fn gpu(&self) -> &Gpu {
        &self.shared.gpu
    }

    pub fn file(&self) -> &IsovFile {
        &self.shared.file
    }

    /// 一个边界图层的 metadata 列名。
    pub fn columns(&self, layer: u32) -> &[String] {
        &self.shared.columns[layer as usize]
    }

    /// 每个边界图层导入时的文件名。
    pub fn sources(&self) -> &[Option<String>] {
        &self.shared.sources
    }

    /// 收取已完成的结果。每帧开始时调用一次。
    pub fn begin_frame(&mut self) {
        self.frame += 1;
        self.missing.clear();
        while let Ok(r) = self.results.try_recv() {
            let failed = match r {
                Loaded::Tile(key, r) => {
                    self.shared.queue.lock().unwrap().busy.remove(&key);
                    // 失败也放一个空瓦片，否则会无限重试。
                    let (tile, err) = match r {
                        Ok(t) => (t, None),
                        Err(e) => (Tile { shape: None, size: [0; 2], cells: None, molecules: None, bytes: 64 }, Some(e)),
                    };
                    self.bytes += tile.bytes;
                    let entry = Entry { tile: Arc::new(tile), used: self.frame };
                    if let Some(old) = self.cache.insert(key, entry) {
                        self.bytes -= old.tile.bytes;
                    }
                    err
                }
                Loaded::Index(g, r) => match r {
                    Ok(i) => {
                        self.indexes.insert(g, Some(Arc::new(i)));
                        None
                    }
                    Err(e) => Some(e),
                },
                Loaded::Cells(i, r) => match r {
                    Ok(s) => {
                        self.cells.insert(i, Some(Arc::new(s)));
                        None
                    }
                    Err(e) => Some(e),
                },
                Loaded::Coloring(c, r) => match r {
                    Ok(v) => {
                        self.colorings.insert(c, Some(Arc::new(v)));
                        None
                    }
                    Err(e) => Some(e),
                },
            };
            if let Some(e) = failed {
                self.error = Some(format!("{e:#}"));
            }
        }
    }

    /// 一组基因合成的图层：编号和索引。索引还没读完时返回 `None`。
    pub fn genes(&mut self, genes: &[u32]) -> Option<(u32, Arc<GeneSet>)> {
        let next = self.sets.len() as u32;
        let (id, set) = self.sets.get(genes).cloned().unwrap_or((next, None));
        if let Some(set) = set {
            return Some((id, set));
        }
        // 先全部请求一遍，不要读完一个才请求下一个。
        let indexes: Vec<_> = genes.iter().map(|&g| self.index(g)).collect();
        let set = indexes.into_iter().collect::<Option<Vec<_>>>().map(|v| Arc::new(GeneSet(v)));
        self.sets.insert(genes.to_vec(), (id, set.clone()));
        set.map(|s| (id, s))
    }

    /// 基因的 tile 索引，第一次调用时开始后台读取。
    fn index(&mut self, gene: u32) -> Option<Arc<GeneIndex>> {
        if let Some(i) = self.indexes.get(&gene) {
            return i.clone();
        }
        self.indexes.insert(gene, None);
        self.shared.queue.lock().unwrap().genes.push(gene);
        self.shared.wake.notify_one();
        None
    }

    pub fn segmentation(&mut self, layer: u32) -> Option<Arc<Segmentation>> {
        if let Some(s) = self.cells.get(&layer) {
            return s.clone();
        }
        self.cells.insert(layer, None);
        self.shared.queue.lock().unwrap().layers.push(layer);
        self.shared.wake.notify_one();
        None
    }

    /// 一列 metadata 的着色，第一次调用时开始后台读取。
    pub fn coloring(&mut self, column: Column) -> Option<Arc<Coloring>> {
        if let Some(c) = self.colorings.get(&column) {
            return c.clone();
        }
        self.colorings.insert(column, None);
        self.shared.queue.lock().unwrap().columns.push(column);
        self.shared.wake.notify_one();
        None
    }

    /// 只查已经读好的着色。
    pub fn loaded_coloring(&self, column: Column) -> Option<&Coloring> {
        self.colorings.get(&column)?.as_deref()
    }

    /// 取一个瓦片；不在缓存里就排队读取。先请求的优先。
    pub fn get(&mut self, key: Key) -> Option<Arc<Tile>> {
        let hit = self.peek(key);
        if hit.is_none() {
            self.missing.push(key);
        }
        hit
    }

    /// 只查缓存，不触发读取。
    pub fn peek(&mut self, key: Key) -> Option<Arc<Tile>> {
        let e = self.cache.get_mut(&key)?;
        e.used = self.frame;
        Some(e.tile.clone())
    }

    /// 提交本帧缺少的瓦片，并把缓存压到上限以内。
    pub fn end_frame(&mut self) {
        let jobs: Vec<Job> = self
            .missing
            .iter()
            .rev()
            .map(|&key| Job {
                key,
                genes: match key.source {
                    Source::Genes(id) => self.sets.values().find(|s| s.0 == id).and_then(|s| s.1.clone()),
                    _ => None,
                },
                cells: match key.source {
                    Source::Cells(layer) => self.cells.get(&layer).cloned().flatten(),
                    Source::Fill(paint) => self.cells.get(&paint.layer()).cloned().flatten(),
                    _ => None,
                },
                coloring: match key.source {
                    Source::Fill(Paint::By(c)) | Source::Dots(Paint::By(c)) => self.colorings.get(&c).cloned().flatten(),
                    _ => None,
                },
            })
            .collect();
        self.shared.queue.lock().unwrap().tiles = jobs;
        self.shared.wake.notify_all();

        if self.bytes > CACHE_BYTES {
            let mut old: Vec<(u64, Key)> =
                self.cache.iter().filter(|(_, e)| e.used < self.frame).map(|(k, e)| (e.used, *k)).collect();
            old.sort_unstable_by_key(|o| o.0);
            for (_, key) in old {
                // 多清一些，避免每帧都在上限附近反复清理。
                if self.bytes < CACHE_BYTES / 4 * 3 {
                    break;
                }
                self.bytes -= self.cache.remove(&key).map_or(0, |e| e.tile.bytes);
            }
        }
    }

    pub fn idle(&self) -> bool {
        self.missing.is_empty()
            && self.indexes.values().all(Option::is_some)
            && self.cells.values().all(Option::is_some)
            && self.colorings.values().all(Option::is_some)
    }
}

/// 总表达图的亮度上限，取最粗一层的 95 分位再折算到每个格点。
fn density_scale(file: &IsovFile) -> Result<f32> {
    let top = file.density_levels - 1;
    let mut v = file.density_tile(top, 0, 0, DENSITY_TILE)?.data;
    v.retain(|&c| c > 0);
    if v.is_empty() {
        return Ok(1.0);
    }
    let k = v.len() * 95 / 100;
    let per_bin = *v.select_nth_unstable(k).1 as f32;
    Ok(per_bin / 4f32.powi(top as i32))
}

fn work(shared: &Shared, send: &Sender<Loaded>, ctx: &egui::Context) {
    loop {
        let mut q = shared.queue.lock().unwrap();
        let out = loop {
            if q.closed {
                return;
            }
            if let Some(g) = q.genes.pop() {
                drop(q);
                break Loaded::Index(g, shared.file.gene_index(g));
            }
            if let Some(i) = q.layers.pop() {
                drop(q);
                break Loaded::Cells(i, shared.file.segmentation(&shared.file.segmentations[i as usize]));
            }
            if let Some(c) = q.columns.pop() {
                drop(q);
                break Loaded::Coloring(c, color(shared, c));
            }
            if let Some(job) = q.tiles.pop() {
                if !q.busy.insert(job.key) {
                    continue;
                }
                drop(q);
                break Loaded::Tile(job.key, load(shared, &job));
            }
            q = shared.wake.wait(q).unwrap();
        };
        if send.send(out).is_err() {
            return;
        }
        ctx.request_repaint();
    }
}

fn color(shared: &Shared, c: Column) -> Result<Coloring> {
    let layer = &shared.file.segmentations[c.layer as usize];
    let values = shared.file.metadata(layer, &shared.columns[c.layer as usize][c.index as usize])?;
    let other = if c.flipped { values.flipped() } else { None };
    Ok(Coloring::new(other.unwrap_or(values)))
}

fn load(shared: &Shared, job: &Job) -> Result<Tile> {
    let (file, gpu, k) = (&shared.file, &shared.gpu, job.key);
    // 每个细胞在色表里的位置。填成同一个颜色时都是 0。
    let slots = |paint: Paint| match paint {
        Paint::Solid(_) => Ok(None),
        Paint::By(_) => job.coloring.as_ref().map(|c| Some(&c.slots)).context("coloring"),
    };
    Ok(match k.source {
        Source::Transcripts(review) => {
            let index = file.transcripts.as_ref().context("transcripts")?;
            let molecules = index.tile(k.x, k.y)?;
            let mut bytes = 64;
            let shape = molecules.as_ref().map(|t| {
                let at = |axis: usize, value: f64| {
                    let g = file.geometry;
                    (value - g.origin_um[axis] - [k.x, k.y][axis] as f64 * g.tile_size as f64 * g.unit_um) as f32
                };
                let points = (0..t.genes.len()).map(|i| CellVertex {
                    at: [at(0, t.x[i]), at(1, t.y[i])],
                    slot: review.slot(t, i, &index.columns[review.column]),
                }).collect::<Vec<_>>();
                bytes += t.bytes() + size_of_val(&points[..]);
                gpu.upload_dots(&points)
            });
            Tile { bytes, shape, size: [0; 2], cells: None, molecules }
        }
        Source::Genes(_) => {
            let bins = file.set_bins(job.genes.as_ref().context("index")?, k.level, k.x, k.y)?;
            Tile {
                bytes: 64 + size_of_val(&bins[..]),
                shape: (!bins.is_empty()).then(|| gpu.upload_bins(&bins)),
                size: [file.geometry.tile_size; 2],
                cells: None,
                molecules: None,
            }
        }
        Source::Density => {
            let r = file.density_tile(k.level, k.x, k.y, DENSITY_TILE)?;
            let full = (shared.density_full * 4f32.powi(k.level as i32)).max(2.0);
            let data: Vec<u8> = r.data.iter().map(|&c| ((c as f32 / full).min(1.0).sqrt() * 255.0) as u8).collect();
            Tile {
                bytes: data.len(),
                shape: Some(gpu.upload_texture(r.width, r.height, 1, &data)),
                size: [r.width, r.height],
                cells: None,
                molecules: None,
            }
        }
        Source::Image(i) => {
            let info = &file.images[i as usize];
            let r = file.image_tile(info, k.level, k.x, k.y, IMAGE_TILE)?;
            let (channels, data) = if info.channels == 3 {
                (4, r.data.as_chunks::<3>().0.iter().flat_map(|p| [p[0], p[1], p[2], 255]).collect())
            } else {
                (1, r.data)
            };
            Tile {
                bytes: data.len(),
                shape: Some(gpu.upload_texture(r.width, r.height, channels, &data)),
                size: [r.width, r.height],
                cells: None,
                molecules: None,
            }
        }
        Source::Cells(_) => {
            let seg = job.cells.as_ref().context("segmentation")?;
            let batch = seg.cells(k.level, k.x, k.y)?;
            // 顶点相对于节点左上角，避免大坐标在 f32 里损失精度。
            let o = seg.tile_corner(k.level, k.x, k.y).map(|v| v as f32);
            let mut lines = Vec::with_capacity(batch.vertices.len());
            for w in batch.start.windows(2) {
                let pts = &batch.vertices[w[0] as usize..w[1] as usize];
                for (i, a) in pts.iter().enumerate() {
                    let b = pts[(i + 1) % pts.len()];
                    lines.push([a[0] - o[0], a[1] - o[1], b[0] - o[0], b[1] - o[1]]);
                }
            }
            Tile {
                bytes: 64 + lines.len() * 16 + batch.vertices.len() * 8,
                shape: (!lines.is_empty()).then(|| gpu.upload_segments(&lines)),
                size: [0; 2],
                cells: Some(batch),
                molecules: None,
            }
        }
        Source::Fill(paint) => {
            let (seg, slots) = (job.cells.as_ref().context("segmentation")?, slots(paint)?);
            let batch = seg.cells(k.level, k.x, k.y)?;
            let o = seg.tile_corner(k.level, k.x, k.y).map(|v| v as f32);
            let (mut cut, mut triangles, mut out) = (earcut::Earcut::new(), Vec::<u32>::new(), Vec::new());
            for (i, w) in batch.start.windows(2).enumerate() {
                let slot = slots.map_or(0, |s| s[batch.first_cell as usize + i]);
                if slot == MISSING {
                    continue;
                }
                let pts = &batch.vertices[w[0] as usize..w[1] as usize];
                let local = |p: [f32; 2]| [p[0] - o[0], p[1] - o[1]];
                cut.earcut(pts.iter().map(|&p| local(p)), &[], &mut triangles);
                out.extend(triangles.iter().map(|&t| CellVertex { at: local(pts[t as usize]), slot: slot as u32 }));
            }
            Tile {
                bytes: 64 + size_of_val(&out[..]),
                shape: (!out.is_empty()).then(|| gpu.upload_fill(&out)),
                size: [0; 2],
                cells: None,
                molecules: None,
            }
        }
        Source::Dots(paint) => {
            let slots = slots(paint)?;
            let centers = file.cell_centers(&file.segmentations[paint.layer() as usize])?;
            let cells = centers.into_iter().enumerate().map(|(i, at)| (at, slots.map_or(0, |s| s[i])));
            let out: Vec<CellVertex> =
                cells.filter(|(_, s)| *s != MISSING).map(|(at, s)| CellVertex { at, slot: s as u32 }).collect();
            Tile {
                bytes: 64 + size_of_val(&out[..]),
                shape: (!out.is_empty()).then(|| gpu.upload_dots(&out)),
                size: [0; 2],
                cells: None,
                molecules: None,
            }
        }
    })
}
