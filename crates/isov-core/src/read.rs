//! 按需读取。打开文件只读元数据和基因目录，其余数据在查询时才从磁盘取。
//!
//! `IsovFile` 可以在多个线程间共享，并发读取不会互相阻塞。

use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use anyhow::{Context, Result, bail, ensure};
use rust_hdf5::{DatatypeMessage, H5Dataset, H5File};

use crate::{Affine, Capture, Geometry, Problem, SpotShape, lang::tr, metadata, morton};

/// 一次最多解压的记录数，限制单个查询的内存。
const READ_BLOCK: u64 = 1 << 20;

#[derive(Clone, Debug)]
pub struct Gene {
    pub id: String,
    pub name: String,
    pub total: u64,
}

/// 聚合后的一格。坐标相对于所在节点，单位是该层级的格子。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(C)]
pub struct Bin {
    pub x: u16,
    pub y: u16,
    pub count: u32,
}

/// 单个基因的 tile 索引。
pub struct GeneIndex {
    pub gene: u32,
    tiles: Vec<u32>,
    /// 每个块的起始记录，末尾多一项。
    start: Vec<u64>,
    /// 较密集的 tile 里每个格点的平均 UMI，用于确定颜色范围。
    pub dense_umi_per_unit: f64,
}

impl GeneIndex {
    /// 节点对应的块区间。
    fn blocks(&self, level: u32, x: u32, y: u32) -> std::ops::Range<usize> {
        let (a, b) = morton::node_range(level, x, y);
        self.tiles.partition_point(|&t| (t as u64) < a)..self.tiles.partition_point(|&t| (t as u64) < b)
    }

    pub fn records_in(&self, level: u32, x: u32, y: u32) -> u64 {
        let r = self.blocks(level, x, y);
        self.start[r.end] - self.start[r.start]
    }
}

/// 合起来当作一个图层看的基因：单个基因，或代表同一类细胞的一组 marker。
pub struct GeneSet(pub Vec<Arc<GeneIndex>>);

impl GeneSet {
    pub fn records_in(&self, level: u32, x: u32, y: u32) -> u64 {
        self.0.iter().map(|i| i.records_in(level, x, y)).sum()
    }

    pub fn dense_umi_per_unit(&self) -> f64 {
        self.0.iter().map(|i| i.dense_umi_per_unit).sum()
    }
}

#[derive(Clone, Debug)]
pub struct ImageInfo {
    pub name: String,
    pub width: u32,
    pub height: u32,
    pub channels: u32,
    pub n_levels: u32,
    pub transform: Affine,
    pub window: [f64; 2],
}

/// 一块栅格，行优先，通道交错。
pub struct Raster<T> {
    pub width: u32,
    pub height: u32,
    pub data: Vec<T>,
}

/// 一个分割图层。常驻内存的只有每个细胞 12 字节的索引。
pub struct Segmentation {
    pub name: String,
    pub tile_um: f64,
    /// 分割索引的原点，与存储的绝对顶点坐标无关。
    pub tile_origin_um: [f64; 2],
    pub max_radius_um: f64,
    pub median_diameter_um: f64,
    tiles: Vec<u32>,
    ptr: Vec<u64>,
    vertices: H5Dataset,
    ids: H5Dataset,
}

/// 一个节点内的细胞边界。
pub struct CellBatch {
    pub first_cell: u64,
    /// 每个细胞在 `vertices` 中的起点，末尾多一项。
    pub start: Vec<u32>,
    pub vertices: Vec<[f32; 2]>,
}

impl Segmentation {
    /// 包含可能与视野相交的轮廓中心的节点范围。
    pub fn tile_range(&self, level: u32, axis: usize, lo: f64, hi: f64) -> std::ops::RangeInclusive<u32> {
        let side = self.tile_um * (1u64 << level) as f64;
        let max = (65535u32 >> level) as f64;
        let at = |v: f64| ((v - self.tile_origin_um[axis]) / side).floor().clamp(0.0, max) as u32;
        at(lo - self.max_radius_um)..=at(hi + self.max_radius_um)
    }

    pub fn tile_corner(&self, level: u32, x: u32, y: u32) -> [f64; 2] {
        let side = self.tile_um * (1u64 << level) as f64;
        [0, 1].map(|k| self.tile_origin_um[k] + [x, y][k] as f64 * side)
    }

    pub fn n_cells(&self) -> usize {
        self.tiles.len()
    }

    /// 读取中心落在该四叉树节点内的细胞。
    pub fn cells(&self, level: u32, x: u32, y: u32) -> Result<CellBatch> {
        let (a, b) = morton::node_range(level, x, y);
        let lo = self.tiles.partition_point(|&t| (t as u64) < a);
        let hi = self.tiles.partition_point(|&t| (t as u64) < b);
        let (v0, v1) = (self.ptr[lo], self.ptr[hi]);
        let flat = if v1 > v0 { self.vertices.read_slice::<f32>(&[v0, 0], &[v1 - v0, 2])? } else { Vec::new() };
        Ok(CellBatch {
            first_cell: lo as u64,
            start: self.ptr[lo..=hi].iter().map(|p| (p - v0) as u32).collect(),
            vertices: flat.chunks_exact(2).map(|p| [p[0], p[1]]).collect(),
        })
    }

    pub fn cell_id(&self, cell: u64) -> Result<String> {
        Ok(self.ids.read_strings_slice(&[cell], &[1])?.pop().unwrap_or_default())
    }
}

/// 捕获点清单。只有平台提供了清单的文件才有。
pub struct CaptureLayer {
    pub in_tissue: u64,
    pub outside_tissue: u64,
    pub tissue_unknown: u64,
    tiles: Vec<u32>,
    start: Vec<u64>,
    pos: H5Dataset,
    state: H5Dataset,
}

impl CaptureLayer {
    pub fn total(&self) -> u64 {
        self.in_tissue + self.outside_tissue + self.tissue_unknown
    }

    /// 一个 tile 里的全部捕获点：tile 内位置和状态。
    fn tile(&self, tx: u32, ty: u32) -> Result<Vec<(u32, Capture)>> {
        let Ok(i) = self.tiles.binary_search(&morton::encode(tx, ty)) else { return Ok(Vec::new()) };
        let (a, n) = (self.start[i], self.start[i + 1] - self.start[i]);
        let pos = self.pos.read_numeric_slice_as::<u32>(&[a], &[n])?;
        let state = self.state.read_slice::<u8>(&[a], &[n])?;
        pos.into_iter().zip(state).map(|(p, s)| Ok((p, Capture::from_u8(s).context("capture/state")?))).collect()
    }
}

pub struct IsovFile {
    path: PathBuf,
    file: H5File,
    /// 文件的格式版本，例如 `1.0`。
    pub version: String,
    pub platform: String,
    pub sample: String,
    pub geometry: Geometry,
    pub width: u32,
    pub height: u32,
    pub n_records: u64,
    pub total_count: u64,
    /// 其中落在外显子上的 UMI。`None` 表示原始数据没有给出，不是零。
    pub exon_count: Option<u64>,
    pub genes: Vec<Gene>,
    pub images: Vec<ImageInfo>,
    pub segmentations: Vec<String>,
    pub transcripts: Option<crate::transcripts::TranscriptIndex>,
    /// `None` 表示平台没有给出捕获点清单，空白处无法判断原因。
    pub capture: Option<CaptureLayer>,
    /// 全分辨率图像像素到微米的默认变换。
    pub pixel_transform: Option<Affine>,
    pub density_base: u32,
    pub density_levels: u32,
    by_name: HashMap<String, u32>,
    record_ptr: Vec<u64>,
    block_ptr: Vec<u64>,
    pos: H5Dataset,
    count: H5Dataset,
    block_tile: H5Dataset,
    block_n: H5Dataset,
    density: Vec<H5Dataset>,
}

impl IsovFile {
    pub fn open(path: &Path) -> Result<Self> {
        Self::from_h5(path, open_h5(path)?).with_context(|| cannot_open(path))
    }

    fn from_h5(path: &Path, file: H5File) -> Result<Self> {
        let text = |k: &str| file.attr_string(k);
        let version = text("version")?;
        ensure!(
            version.split('.').next() == Some("1"),
            "{} {version}",
            tr("文件由更新的软件生成，格式版本", "the file was written by a newer version, format")
        );
        let root = file.root_group();
        let num = |k: &str| -> Result<f64> { first(&root.attr(k)?.read_numeric_as::<f64>()?) };
        let int = |k: &str| -> Result<u64> { first(&root.attr(k)?.read_numeric_as::<u64>()?) };
        let origin = root.attr("origin_um")?.read_numeric_as::<f64>()?;
        ensure!(origin.len() == 2, "origin_um");
        let shape = text("spot_shape")?;
        let geometry = Geometry {
            unit_um: num("unit_um")?,
            origin_um: [origin[0], origin[1]],
            tile_size: int("tile_size")? as u32,
            spot_shape: SpotShape::parse(&shape).with_context(|| format!("spot_shape {shape}"))?,
            spot_um: num("spot_um")?,
        };
        ensure!(geometry.unit_um > 0.0 && geometry.tile_size.is_power_of_two(), "invalid geometry");

        let ids = file.dataset("genes/id")?.read_strings()?;
        let names = file.dataset("genes/name")?.read_strings()?;
        let totals = file.dataset("genes/total")?.read_raw::<u64>()?;
        let record_ptr = file.dataset("genes/record_ptr")?.read_raw::<u64>()?;
        let block_ptr = file.dataset("genes/block_ptr")?.read_raw::<u64>()?;
        let n = ids.len();
        ensure!(
            names.len() == n && totals.len() == n && record_ptr.len() == n + 1 && block_ptr.len() == n + 1,
            "gene tables disagree"
        );
        let genes: Vec<Gene> =
            ids.into_iter().zip(names).zip(totals).map(|((id, name), total)| Gene { id, name, total }).collect();
        // 名称和 ID 都能查；同名时取表达量最高的一个。
        let mut by_name: HashMap<String, u32> = HashMap::new();
        for (i, g) in genes.iter().enumerate() {
            for key in [&g.name, &g.id] {
                let slot = by_name.entry(key.to_uppercase()).or_insert(i as u32);
                if genes[*slot as usize].total < g.total {
                    *slot = i as u32;
                }
            }
        }

        let groups = root.group_names()?;
        let mut images = Vec::new();
        if groups.iter().any(|g| g == "images") {
            let parent = root.group("images")?;
            for name in parent.group_names()? {
                let g = parent.group(&name)?;
                let t = g.attr("transform")?.read_numeric_as::<f64>()?;
                let w = g.attr("window")?.read_numeric_as::<f64>()?;
                let shape = file.dataset(&format!("images/{name}/level_0"))?.shape()?;
                images.push(ImageInfo {
                    width: first(&g.attr("width")?.read_numeric_as::<u32>()?)?,
                    height: first(&g.attr("height")?.read_numeric_as::<u32>()?)?,
                    n_levels: first(&g.attr("n_levels")?.read_numeric_as::<u32>()?)?,
                    channels: shape.get(2).copied().unwrap_or(1) as u32,
                    transform: Affine(t.try_into().ok().context("transform")?),
                    window: w.try_into().ok().context("window")?,
                    name,
                });
            }
        }
        let segmentations = if groups.iter().any(|g| g == "segmentations") {
            root.group("segmentations")?.group_names()?
        } else {
            Vec::new()
        };
        let transcripts = groups
            .iter()
            .any(|g| g == "transcripts")
            .then(|| {
                crate::transcripts::TranscriptIndex::open(
                    &file,
                    genes.len(),
                    geometry.tile_size as f64 * geometry.unit_um,
                    geometry.origin_um,
                )
            })
            .transpose()?;
        let capture = if groups.iter().any(|g| g == "capture") {
            let g = root.group("capture")?;
            let num = |k: &str| -> Result<u64> { first(&g.attr(k)?.read_numeric_as::<u64>()?) };
            let tiles = file.dataset("capture/tile")?.read_raw::<u32>()?;
            let mut start = vec![0u64];
            for n in file.dataset("capture/n")?.read_raw::<u32>()? {
                start.push(start.last().unwrap() + n as u64);
            }
            let layer = CaptureLayer {
                in_tissue: num("n_in_tissue")?,
                outside_tissue: num("n_outside_tissue")?,
                tissue_unknown: num("n_tissue_unknown")?,
                pos: file.dataset("capture/pos")?,
                state: file.dataset("capture/state")?,
                tiles,
                start,
            };
            ensure!(
                layer.start.len() == layer.tiles.len() + 1 && layer.start.last() == Some(&layer.total()),
                "capture index is inconsistent"
            );
            Some(layer)
        } else {
            None
        };
        let dg = root.group("density")?;
        let density_base = first(&dg.attr("base_level")?.read_numeric_as::<u32>()?)?;
        let density_levels = first(&dg.attr("n_levels")?.read_numeric_as::<u32>()?)?;
        let density = (0..density_levels)
            .map(|l| Ok(file.dataset(&format!("density/level_{}", density_base + l))?))
            .collect::<Result<_>>()?;

        let exon_count = if root.group("genes")?.dataset_names()?.iter().any(|d| d == "exon_total") {
            Some(file.dataset("genes/exon_total")?.read_raw::<u64>()?.iter().sum())
        } else {
            None
        };
        let pixel_transform = match root.attr("pixel_transform") {
            Ok(a) => Some(Affine(a.read_numeric_as::<f64>()?.try_into().ok().context("pixel_transform")?)),
            Err(_) => None,
        };

        Ok(Self {
            pixel_transform,
            capture,
            version,
            platform: text("platform")?,
            sample: text("sample")?,
            width: int("width")? as u32,
            height: int("height")? as u32,
            n_records: int("n_records")?,
            total_count: int("total_count")?,
            exon_count,
            pos: file.dataset("records/pos")?,
            count: file.dataset("records/count")?,
            block_tile: file.dataset("blocks/tile")?,
            block_n: file.dataset("blocks/n")?,
            path: path.to_owned(),
            geometry,
            genes,
            images,
            segmentations,
            transcripts,
            density_base,
            density_levels,
            by_name,
            record_ptr,
            block_ptr,
            density,
            file,
        })
    }

    pub fn path(&self) -> &Path {
        &self.path
    }

    /// 这个文件是怎么来的：每次写入一条，从早到晚。1.0 的文件没有。
    pub fn provenance(&self) -> Result<Vec<serde_json::Value>> {
        crate::provenance::read(&self.file)
    }

    pub fn size_um(&self) -> [f64; 2] {
        [self.width as f64 * self.geometry.unit_um, self.height as f64 * self.geometry.unit_um]
    }

    pub fn find_gene(&self, name: &str) -> Option<u32> {
        self.by_name.get(&name.trim().to_uppercase()).copied()
    }

    pub fn gene_records(&self, gene: u32) -> u64 {
        self.record_ptr[gene as usize + 1] - self.record_ptr[gene as usize]
    }

    /// 覆盖整张切片所需的最高四叉树层级。
    pub fn top_level(&self) -> u32 {
        let tiles = self.width.max(self.height).div_ceil(self.geometry.tile_size);
        tiles.next_power_of_two().trailing_zeros()
    }

    pub fn gene_index(&self, gene: u32) -> Result<GeneIndex> {
        let g = gene as usize;
        ensure!(g < self.genes.len(), "unknown gene {gene}");
        let (a, b) = (self.block_ptr[g], self.block_ptr[g + 1]);
        let (tiles, n) = if b > a {
            (self.block_tile.read_slice::<u32>(&[a], &[b - a])?, self.block_n.read_slice::<u32>(&[a], &[b - a])?)
        } else {
            (Vec::new(), Vec::new())
        };
        let mut start = vec![self.record_ptr[g]];
        for c in &n {
            start.push(start.last().unwrap() + *c as u64);
        }
        ensure!(*start.last().unwrap() == self.record_ptr[g + 1], "index and records disagree for gene {gene}");

        let mut sorted = n;
        let dense = if sorted.is_empty() {
            0
        } else {
            let k = (sorted.len() * 95 / 100).min(sorted.len() - 1);
            *sorted.select_nth_unstable(k).1
        };
        let records = (self.record_ptr[g + 1] - self.record_ptr[g]).max(1);
        let mean = self.genes[g].total as f64 / records as f64;
        let area = (self.geometry.tile_size as f64).powi(2);
        Ok(GeneIndex { gene, tiles, start, dense_umi_per_unit: dense as f64 * mean / area })
    }

    /// 读取一个基因在四叉树节点内的表达，聚合到该层级的格子。
    ///
    /// 层级 0 就是原始分辨率。每个节点固定 `tile_size × tile_size` 格，只返回非零格。
    pub fn bins(&self, index: &GeneIndex, level: u32, x: u32, y: u32) -> Result<Vec<Bin>> {
        let t = self.geometry.tile_size;
        let blocks = index.blocks(level, x, y);
        let (r0, r1) = (index.start[blocks.start], index.start[blocks.end]);
        if r0 == r1 {
            return Ok(Vec::new());
        }
        // 记录很少时排序合并，否则用稠密网格累加。
        let dense = (r1 - r0) as usize > (t as usize * t as usize) / 16;
        let mut grid = if dense { vec![0u32; t as usize * t as usize] } else { Vec::new() };
        let mut list: Vec<(u32, u32)> = Vec::with_capacity(if dense { 0 } else { (r1 - r0) as usize });

        let mask = (1u32 << level) - 1;
        let mut block = blocks.start;
        let mut at = r0;
        while at < r1 {
            let n = READ_BLOCK.min(r1 - at);
            let pos = self.pos.read_numeric_slice_as::<u32>(&[at], &[n])?;
            let count = self.count.read_slice::<u8>(&[at], &[n])?;
            let mut i = 0usize;
            while i < n as usize {
                while index.start[block + 1] <= at + i as u64 {
                    block += 1;
                }
                let end = ((index.start[block + 1] - at).min(n)) as usize;
                let (tx, ty) = morton::decode(index.tiles[block]);
                let (ox, oy) = ((tx & mask) * t, (ty & mask) * t);
                for (p, c) in pos[i..end].iter().zip(&count[i..end]) {
                    let cell = ((oy + p / t) >> level) * t + ((ox + p % t) >> level);
                    if dense {
                        grid[cell as usize] += *c as u32;
                    } else {
                        list.push((cell, *c as u32));
                    }
                }
                i = end;
            }
            at += n;
        }
        let bin = |cell: u32, count: u32| Bin { x: (cell % t) as u16, y: (cell / t) as u16, count };
        if dense {
            return Ok(grid.iter().enumerate().filter(|(_, c)| **c > 0).map(|(i, c)| bin(i as u32, *c)).collect());
        }
        list.sort_unstable_by_key(|e| e.0);
        let mut out: Vec<Bin> = Vec::with_capacity(list.len());
        let mut last = u32::MAX;
        for (cell, c) in list {
            if cell == last {
                out.last_mut().unwrap().count += c;
            } else {
                out.push(bin(cell, c));
                last = cell;
            }
        }
        Ok(out)
    }

    /// 与 [`Self::bins`] 相同，但把一组基因在同一格里的 UMI 加在一起。
    pub fn set_bins(&self, set: &GeneSet, level: u32, x: u32, y: u32) -> Result<Vec<Bin>> {
        if let [one] = &set.0[..] {
            return self.bins(one, level, x, y);
        }
        let mut all = Vec::new();
        for index in &set.0 {
            all.extend(self.bins(index, level, x, y)?);
        }
        all.sort_unstable_by_key(|b| (b.y, b.x));
        all.dedup_by(|b, a| {
            let same = (a.x, a.y) == (b.x, b.y);
            if same {
                a.count += b.count;
            }
            same
        });
        Ok(all)
    }

    /// 中心落在盒子（微米）里的捕获点数：组织内、组织外、平台未说明。没有清单时返回 `None`。
    pub fn capture_in(&self, b: [f64; 4]) -> Result<Option<[u64; 3]>> {
        let Some(c) = &self.capture else { return Ok(None) };
        let g = &self.geometry;
        let size = self.size_um();
        if (0..2).all(|k| b[k] <= g.origin_um[k] && b[k + 2] >= g.origin_um[k] + size[k]) {
            return Ok(Some([c.in_tissue, c.outside_tissue, c.tissue_unknown]));
        }
        let mut out = [0; 3];
        for (i, &tile) in c.tiles.iter().enumerate() {
            let (tx, ty) = morton::decode(tile);
            let side = g.tile_size as f64 * g.unit_um;
            let lo = [g.origin_um[0] + tx as f64 * side, g.origin_um[1] + ty as f64 * side];
            if c.start[i + 1] == c.start[i] || lo[0] >= b[2] || lo[1] >= b[3] || lo[0] + side <= b[0] || lo[1] + side <= b[1] {
                continue;
            }
            for (p, s) in c.tile(tx, ty)? {
                let at = [p % g.tile_size, p / g.tile_size].map(|v| (v as f64 + 0.5) * g.unit_um);
                let (x, y) = (lo[0] + at[0], lo[1] + at[1]);
                if x >= b[0] && x < b[2] && y >= b[1] && y < b[3] {
                    out[match s {
                        Capture::InTissue => 0,
                        Capture::OutsideTissue => 1,
                        Capture::TissueUnknown => 2,
                    }] += 1;
                }
            }
        }
        Ok(Some(out))
    }

    /// 一个位置（微米）落在哪个捕获点上。外层 `None` 表示没有清单，内层 `None` 表示那里没有捕获点。
    pub fn capture_at(&self, um: [f64; 2]) -> Result<Option<Option<Capture>>> {
        let Some(c) = &self.capture else { return Ok(None) };
        let g = &self.geometry;
        let p = [0, 1].map(|k| (um[k] - g.origin_um[k]) / g.unit_um);
        let half = g.spot_um / g.unit_um / 2.0;
        // 捕获点可能跨过 tile 边界。
        let range = |k: usize| {
            let at = |v: f64| (v.max(0.0) as u32) / g.tile_size;
            at(p[k] - half - 0.5)..=at(p[k] + half + 0.5)
        };
        if p.iter().any(|v| *v < -half) {
            return Ok(Some(None));
        }
        for ty in range(1) {
            for tx in range(0) {
                for (q, s) in c.tile(tx, ty)? {
                    let x = (tx * g.tile_size + q % g.tile_size) as f64 + 0.5 - p[0];
                    let y = (ty * g.tile_size + q / g.tile_size) as f64 + 0.5 - p[1];
                    let inside = match g.spot_shape {
                        SpotShape::Square => x.abs() <= half && y.abs() <= half,
                        _ => x.hypot(y) <= half,
                    };
                    if inside {
                        return Ok(Some(Some(s)));
                    }
                }
            }
        }
        Ok(Some(None))
    }

    /// 总表达图的一块。`level` 从 0 开始数，0 对应文件里最精细的一层。
    pub fn density_tile(&self, level: u32, tx: u32, ty: u32, side: u32) -> Result<Raster<u32>> {
        let ds = self.density.get(level as usize).context("density level")?;
        read_raster(ds, tx, ty, side, |s, c| Ok(ds.read_slice::<u32>(s, c)?))
    }

    pub fn density_size(&self, level: u32) -> Result<[u32; 2]> {
        let s = self.density.get(level as usize).context("density level")?.shape()?;
        Ok([s[1] as u32, s[0] as u32])
    }

    /// 图像的一块，按显示窗口映射到 8 位。
    pub fn image_tile(&self, image: &ImageInfo, level: u32, tx: u32, ty: u32, side: u32) -> Result<Raster<u8>> {
        let ds = self.file.dataset(&format!("images/{}/level_{level}", image.name))?;
        match ds.datatype()? {
            DatatypeMessage::FixedPoint { size: 1, .. } if image.window == [0.0, 255.0] => {
                read_raster(&ds, tx, ty, side, |s, c| Ok(ds.read_slice::<u8>(s, c)?))
            }
            DatatypeMessage::FixedPoint { .. } => {
                let raw = read_raster(&ds, tx, ty, side, |s, c| Ok(ds.read_numeric_slice_as::<u16>(s, c)?))?;
                let [lo, hi] = image.window.map(|v| v as f32);
                let k = 255.0 / (hi - lo).max(1e-6);
                let data = raw.data.iter().map(|&v| ((v as f32 - lo) * k).clamp(0.0, 255.0) as u8).collect();
                Ok(Raster { width: raw.width, height: raw.height, data })
            }
            _ => bail!("unsupported image datatype"),
        }
    }

    pub fn segmentation(&self, name: &str) -> Result<Segmentation> {
        let base = format!("segmentations/{name}");
        let g = self.file.root_group().group(&base)?;
        let num = |k: &str| -> Result<f64> { first(&g.attr(k)?.read_numeric_as::<f64>()?) };
        let tiles = self.file.dataset(&format!("{base}/tile"))?.read_raw::<u32>()?;
        let ptr = self.file.dataset(&format!("{base}/vertex_ptr"))?.read_raw::<u64>()?;
        ensure!(ptr.len() == tiles.len() + 1, "segmentation index is inconsistent");
        let tile_origin_um = if g.attr_names()?.iter().any(|n| n == "tile_origin_um") {
            let origin = g.attr("tile_origin_um")?.read_numeric_as::<f64>()?;
            ensure!(origin.len() == 2 && origin.iter().all(|v| v.is_finite()), "invalid tile_origin_um");
            [origin[0], origin[1]]
        } else {
            [0.0; 2]
        };
        Ok(Segmentation {
            name: name.to_owned(),
            tile_origin_um,
            tile_um: num("tile_um")?,
            max_radius_um: num("max_radius_um")?,
            median_diameter_um: num("median_diameter_um")?,
            vertices: self.file.dataset(&format!("{base}/vertices"))?,
            ids: self.file.dataset(&format!("{base}/cell_id"))?,
            tiles,
            ptr,
        })
    }

    /// 一个边界图层上有哪些 metadata 列。
    pub fn metadata_names(&self, layer: &str) -> Result<Vec<String>> {
        metadata::names(&self.file, layer)
    }

    pub fn metadata(&self, layer: &str, name: &str) -> Result<metadata::Values> {
        metadata::read(&self.file, layer, name)
    }

    /// 一套细胞边界导入时的文件名。较早的文件没有记录。
    pub fn segmentation_source(&self, layer: &str) -> Option<String> {
        self.file.root_group().group(&format!("segmentations/{layer}")).ok()?.attr_string("source").ok()
    }

    /// 每个细胞的中心，微米。文件里只有带 metadata 的图层存了中心，其余的由顶点算出。
    pub fn cell_centers(&self, layer: &str) -> Result<Vec<[f32; 2]>> {
        let base = format!("segmentations/{layer}");
        let stored = self.file.root_group().group(&base)?.dataset_names()?.iter().any(|d| d == "center");
        let flat = match stored {
            true => self.file.dataset(&format!("{base}/center"))?.read_raw::<f32>()?,
            false => metadata::centers(&self.file, &base)?,
        };
        Ok(flat.as_chunks::<2>().0.to_vec())
    }
}

fn cannot_open(path: &Path) -> String {
    format!("{} {}", tr("无法打开", "cannot open"), path.display())
}

/// 打开 HDF5，并确认它自称是 iSOV。
pub(crate) fn open_h5(path: &Path) -> Result<H5File> {
    let context = || cannot_open(path);
    // 不加锁：文件常放在网络盘或移动硬盘上，那里的锁可能不可用。
    if !path.exists() {
        bail!(Problem::new("file_not_found", context(), tr("检查路径", "check the path")));
    }
    if path.is_dir() || !is_hdf5(path)? {
        bail!(not_isov());
    }
    let file = H5File::options().best_effort_locking().open(path).with_context(context)?;
    if !file.attr_string("format").is_ok_and(|f| f == "iSOV") {
        bail!(not_isov());
    }
    Ok(file)
}

fn not_isov() -> Problem {
    Problem::new(
        "not_isov",
        tr("这不是 iSOV 文件", "not an iSOV file"),
        tr("如果是平台的原始数据，请先导入", "if this is raw platform data, convert it first with `isov import`"),
    )
}

fn is_hdf5(path: &Path) -> Result<bool> {
    let mut magic = Vec::new();
    std::io::Read::read_to_end(&mut std::io::Read::take(std::fs::File::open(path)?, 8), &mut magic)?;
    Ok(magic == b"\x89HDF\r\n\x1a\n")
}

fn first<T: Copy>(v: &[T]) -> Result<T> {
    v.first().copied().context("empty attribute")
}

fn read_raster<T>(
    ds: &H5Dataset,
    tx: u32,
    ty: u32,
    side: u32,
    read: impl Fn(&[u64], &[u64]) -> Result<Vec<T>>,
) -> Result<Raster<T>> {
    let shape = ds.shape()?;
    let (x0, y0) = (tx as u64 * side as u64, ty as u64 * side as u64);
    ensure!(x0 < shape[1] && y0 < shape[0], "tile outside the raster");
    let (w, h) = ((side as u64).min(shape[1] - x0), (side as u64).min(shape[0] - y0));
    let (mut start, mut count) = (vec![y0, x0], vec![h, w]);
    if let Some(&ch) = shape.get(2) {
        start.push(0);
        count.push(ch);
    }
    Ok(Raster { width: w as u32, height: h as u32, data: read(&start, &count)? })
}
