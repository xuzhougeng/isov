//! 写入原始表达。导入方按任意顺序推送记录，这里用外排序整理成规范要求的顺序。
//!
//! 内存上限由排序缓冲区决定（默认约 400 MB），与数据总量无关。

use std::cmp::Reverse;
use std::collections::BinaryHeap;
use std::fs::File;
use std::io::{BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, ensure};
use rayon::prelude::*;
use rust_hdf5::{DatatypeMessage, H5Dataset, H5File, H5Type};

use crate::pyramid::{PyramidSpec, PyramidWriter, Reduce};
use crate::{Capture, Geometry, Progress, VERSION, lang::tr, morton};

const DEFAULT_SORT_RECORDS: usize = 24_000_000;
const RECORD_CHUNK: u64 = 65_536;
const FLUSH_RECORDS: usize = 32 * RECORD_CHUNK as usize;
const DENSITY_CHUNK: usize = 256;
/// 密度图最精细一层的最大边长。
const DENSITY_MAX_SIDE: u32 = 32_768;
/// 捕获点与表达走同一个外排序。用最大的基因编号，排在所有基因之后；count 存状态。
const CAPTURE: u32 = u32::MAX;

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct Rec {
    /// 高 32 位是基因，低 32 位是 tile 的 Morton 编码。
    key: u64,
    pos: u32,
    /// 记录外显子时低 16 位是 UMI、高 16 位是其中的外显子 UMI，见 [`pack`]。
    count: u32,
}

/// 外显子计数和 UMI 放在同一个 u32 里，排序缓冲区不必变大。
fn pack(count: u32, exon: u32) -> u32 {
    exon << 16 | count
}

impl Rec {
    const SIZE: usize = 16;

    fn write(&self, out: &mut impl Write) -> std::io::Result<()> {
        let mut b = [0u8; Self::SIZE];
        b[..8].copy_from_slice(&self.key.to_le_bytes());
        b[8..12].copy_from_slice(&self.pos.to_le_bytes());
        b[12..].copy_from_slice(&self.count.to_le_bytes());
        out.write_all(&b)
    }

    fn read(input: &mut impl Read) -> std::io::Result<Self> {
        let mut b = [0u8; Self::SIZE];
        input.read_exact(&mut b)?;
        Ok(Self {
            key: u64::from_le_bytes(b[..8].try_into().unwrap()),
            pos: u32::from_le_bytes(b[8..12].try_into().unwrap()),
            count: u32::from_le_bytes(b[12..].try_into().unwrap()),
        })
    }
}

struct Run {
    file: File,
    len: u64,
}

pub struct Builder {
    path: PathBuf,
    platform: String,
    sample: String,
    geometry: Geometry,
    genes: Vec<(String, String)>,
    buf: Vec<Rec>,
    sort_records: usize,
    runs: Vec<Run>,
    exon: bool,
    max_x: u32,
    max_y: u32,
    any: bool,
}

impl Builder {
    pub fn new(path: &Path, platform: &str, sample: &str, geometry: Geometry) -> Result<Self> {
        let t = geometry.tile_size;
        ensure!(t.is_power_of_two() && t <= 4096, "tile_size must be a power of two, at most 4096");
        ensure!(geometry.unit_um > 0.0 && geometry.unit_um.is_finite(), "unit_um must be positive");
        Ok(Self {
            path: path.to_owned(),
            platform: platform.to_owned(),
            sample: sample.to_owned(),
            geometry,
            genes: Vec::new(),
            buf: Vec::new(),
            sort_records: DEFAULT_SORT_RECORDS,
            runs: Vec::new(),
            exon: false,
            max_x: 0,
            max_y: 0,
            any: false,
        })
    }

    /// 排序缓冲区能容纳的记录数，每条 16 字节。
    pub fn sort_records(mut self, n: usize) -> Self {
        self.sort_records = n.max(1024);
        self
    }

    /// 同时保存每条记录里有多少 UMI 落在外显子上。要在推送记录之前调用，之后用 [`Self::push_exon`]。
    pub fn with_exon(mut self) -> Self {
        assert!(!self.any, "with_exon must come before the first record");
        self.exon = true;
        self
    }

    /// 登记一个基因，返回它的编号。去重由调用方负责。
    pub fn add_gene(&mut self, id: &str, name: &str) -> u32 {
        self.genes.push((id.to_owned(), name.to_owned()));
        (self.genes.len() - 1) as u32
    }

    pub fn push(&mut self, gene: u32, x: u32, y: u32, count: u32) -> Result<()> {
        if count == 0 {
            return Ok(());
        }
        ensure!((gene as usize) < self.genes.len(), "unknown gene {gene}");
        ensure!(!self.exon, "this file records exon counts: use push_exon");
        self.any = true;
        self.add(gene, x, y, count)
    }

    /// `count` 个 UMI，其中 `exon` 个落在外显子上。
    pub fn push_exon(&mut self, gene: u32, x: u32, y: u32, mut count: u32, mut exon: u32) -> Result<()> {
        ensure!(self.exon, "call with_exon first");
        ensure!((gene as usize) < self.genes.len(), "unknown gene {gene}");
        ensure!(exon <= count, "{exon} exon UMIs among {count}");
        while count > 0 {
            let (c, e) = (count.min(0xFFFF), exon.min(0xFFFF));
            self.any = true;
            self.add(gene, x, y, pack(c, e))?;
            (count, exon) = (count - c, exon - e);
        }
        Ok(())
    }

    /// 登记一个捕获点，不论那里有没有测到表达。平台没有给出捕获点清单时不要调用。
    pub fn push_capture(&mut self, x: u32, y: u32, state: Capture) -> Result<()> {
        self.add(CAPTURE, x, y, state as u32)
    }

    fn add(&mut self, gene: u32, x: u32, y: u32, count: u32) -> Result<()> {
        let t = self.geometry.tile_size;
        let (tx, ty) = (x / t, y / t);
        ensure!(tx <= 0xFFFF && ty <= 0xFFFF, "{}: ({x}, {y})", tr("坐标超出范围", "coordinate out of range"));
        (self.max_x, self.max_y) = (self.max_x.max(x), self.max_y.max(y));
        let key = (gene as u64) << 32 | morton::encode(tx, ty) as u64;
        self.buf.push(Rec { key, pos: (y % t) * t + x % t, count });
        if self.buf.len() >= self.sort_records {
            self.spill()?;
        }
        Ok(())
    }

    fn temp_dir(&self) -> &Path {
        self.path.parent().filter(|p| !p.as_os_str().is_empty()).unwrap_or(Path::new("."))
    }

    fn sort(&mut self) {
        self.buf.par_sort_unstable_by_key(|r| (r.key, r.pos));
        // 同一位置的重复记录先在内存里合并，减少落盘。
        let packed = self.exon;
        self.buf.dedup_by(|b, a| {
            let same = (a.key, a.pos) == (b.key, b.pos);
            if same && is_capture(a.key) {
                return true;
            }
            // 外显子数不超过 UMI 数，低位不溢出则高位也不会。
            let fits = !packed || (a.count & 0xFFFF) + (b.count & 0xFFFF) <= 0xFFFF;
            match a.count.checked_add(b.count) {
                Some(sum) if same && fits => {
                    a.count = sum;
                    true
                }
                _ => false,
            }
        });
    }

    fn spill(&mut self) -> Result<()> {
        self.sort();
        let mut out = BufWriter::with_capacity(1 << 20, tempfile::tempfile_in(self.temp_dir())?);
        for r in &self.buf {
            r.write(&mut out).with_context(|| tr("写临时文件失败，磁盘空间可能不足", "failed to write a temporary file; the disk may be full"))?;
        }
        let file = out.into_inner().map_err(|e| e.into_error())?;
        self.runs.push(Run { file, len: self.buf.len() as u64 });
        self.buf.clear();
        Ok(())
    }

    /// 排序、建索引、写文件。
    pub fn finish(mut self, progress: &Progress) -> Result<()> {
        ensure!(self.any, "{}", tr("没有读到任何表达记录", "no expression records found"));
        progress.report(tr("排序", "Sorting"), 0.0)?;
        if self.runs.is_empty() {
            self.sort();
        } else if !self.buf.is_empty() {
            self.spill()?;
            self.buf = Vec::new();
        }
        let file = H5File::create(&self.path)?;
        let mut sink = Sink::new(&file, &self)?;
        if self.runs.is_empty() {
            let buf = std::mem::take(&mut self.buf);
            let total = buf.len() as u64;
            for (i, r) in buf.into_iter().enumerate() {
                sink.push(r)?;
                if i % (1 << 20) == 0 {
                    progress.report(tr("写入表达", "Writing expression"), i as f32 / total as f32)?;
                }
            }
        } else {
            self.merge(&mut sink, progress)?;
        }
        sink.finish(&self, &file, progress)?;
        file.close()?;
        Ok(())
    }

    fn merge(&mut self, sink: &mut Sink, progress: &Progress) -> Result<()> {
        let total: u64 = self.runs.iter().map(|r| r.len).sum();
        let mut left: Vec<u64> = self.runs.iter().map(|r| r.len).collect();
        let mut readers = Vec::new();
        for run in self.runs.drain(..) {
            let mut f = run.file;
            f.seek(SeekFrom::Start(0))?;
            readers.push(BufReader::with_capacity(1 << 20, f));
        }
        let mut heap = BinaryHeap::with_capacity(readers.len());
        for (i, r) in readers.iter_mut().enumerate() {
            heap.push(Reverse((Rec::read(r)?, i)));
            left[i] -= 1;
        }
        let mut done = 0u64;
        while let Some(mut top) = heap.peek_mut() {
            let Reverse((rec, i)) = *top;
            if left[i] > 0 {
                left[i] -= 1;
                *top = Reverse((Rec::read(&mut readers[i])?, i));
            } else {
                std::collections::binary_heap::PeekMut::pop(top);
            }
            sink.push(rec)?;
            if done.is_multiple_of(1 << 20) {
                progress.report(tr("写入表达", "Writing expression"), done as f32 / total as f32)?;
            }
            done += 1;
        }
        Ok(())
    }
}

/// 可增长的一维数据集，分批写入。
pub(crate) struct Column<T> {
    ds: H5Dataset,
    buf: Vec<T>,
}

impl<T: H5Type> Column<T> {
    pub(crate) fn create(file: &H5File, name: &str) -> Result<Self> {
        let ds = file
            .new_dataset::<T>()
            .shape([0u64])
            .max_shape(&[None])
            .chunk(&[RECORD_CHUNK])
            .shuffle_deflate(4)
            .create(name)?;
        Ok(Self { ds, buf: Vec::new() })
    }

    pub(crate) fn extend(&mut self, values: &[T]) -> Result<()> where T: Copy {
        self.buf.extend_from_slice(values);
        if self.buf.len() >= FLUSH_RECORDS {
            self.flush()?;
        }
        Ok(())
    }

    pub(crate) fn push(&mut self, v: T) -> Result<()> {
        self.buf.push(v);
        if self.buf.len() >= FLUSH_RECORDS {
            self.flush()?;
        }
        Ok(())
    }

    fn flush(&mut self) -> Result<()> {
        if !self.buf.is_empty() {
            self.ds.append(&self.buf)?;
            self.buf.clear();
        }
        Ok(())
    }

    pub(crate) fn finish(mut self) -> Result<()> {
        self.flush()?;
        self.ds.flush()?;
        Ok(())
    }
}

enum PosColumn {
    Small(Column<u16>),
    Large(Column<u32>),
}

impl PosColumn {
    fn create(file: &H5File, name: &str, tile_size: u32) -> Result<Self> {
        Ok(if tile_size <= 256 { Self::Small(Column::create(file, name)?) } else { Self::Large(Column::create(file, name)?) })
    }

    fn push(&mut self, pos: u32) -> Result<()> {
        match self {
            Self::Small(c) => c.push(pos as u16),
            Self::Large(c) => c.push(pos),
        }
    }

    fn finish(self) -> Result<()> {
        match self {
            Self::Small(c) => c.finish(),
            Self::Large(c) => c.finish(),
        }
    }
}

fn is_capture(key: u64) -> bool {
    (key >> 32) as u32 == CAPTURE
}

/// 捕获点清单。布局与一个基因的表达相同。
struct CaptureSink {
    pos: PosColumn,
    state: Column<u8>,
    tiles: Vec<u32>,
    n: Vec<u32>,
    /// 按状态计数，下标是 [`Capture`] 的值。
    totals: [u64; 4],
}

impl CaptureSink {
    fn new(file: &H5File, tile_size: u32) -> Result<Self> {
        file.create_group("capture")?;
        Ok(Self {
            pos: PosColumn::create(file, "capture/pos", tile_size)?,
            state: Column::create(file, "capture/state")?,
            tiles: Vec::new(),
            n: Vec::new(),
            totals: [0; 4],
        })
    }

    fn push(&mut self, tile: u32, pos: u32, state: u8) -> Result<()> {
        if self.tiles.last() != Some(&tile) {
            self.tiles.push(tile);
            self.n.push(0);
        }
        *self.n.last_mut().unwrap() += 1;
        self.totals[state as usize] += 1;
        self.pos.push(pos)?;
        self.state.push(state)
    }

    fn finish(self, file: &H5File) -> Result<()> {
        self.pos.finish()?;
        self.state.finish()?;
        write_array(file, "capture/tile", &self.tiles)?;
        write_array(file, "capture/n", &self.n)?;
        let g = file.root_group().group("capture")?;
        for (k, s) in [
            ("n_outside_tissue", Capture::OutsideTissue),
            ("n_in_tissue", Capture::InTissue),
            ("n_tissue_unknown", Capture::TissueUnknown),
        ] {
            g.set_attr_numeric(k, &self.totals[s as usize])?;
        }
        Ok(())
    }
}

/// 接收已排序的记录，合并重复项并写出各列、索引和密度图的中间文件。
struct Sink<'a> {
    file: &'a H5File,
    pos: PosColumn,
    count: Column<u8>,
    exon: Option<Column<u8>>,
    tile: Column<u32>,
    n: Column<u32>,
    /// 正在累加的位置：键、tile 内位置、UMI、外显子 UMI。
    pending: Option<(u64, u32, u64, u64)>,
    block: Option<(u64, u32)>,
    n_records: u64,
    n_blocks: u64,
    /// 每个基因的 (UMI 总数, 记录数, 块数)。
    per_gene: Vec<(u64, u64, u64)>,
    exon_total: Vec<u64>,
    tile_size: u32,
    density: DensitySpool,
    capture: Option<CaptureSink>,
}

impl<'a> Sink<'a> {
    fn new(file: &'a H5File, b: &Builder) -> Result<Self> {
        for g in ["genes", "blocks", "records", "density"] {
            file.create_group(g)?;
        }
        Ok(Self {
            pos: PosColumn::create(file, "records/pos", b.geometry.tile_size)?,
            file,
            capture: None,
            count: Column::create(file, "records/count")?,
            exon: b.exon.then(|| Column::create(file, "records/exon")).transpose()?,
            exon_total: vec![0; if b.exon { b.genes.len() } else { 0 }],
            tile: Column::create(file, "blocks/tile")?,
            n: Column::create(file, "blocks/n")?,
            pending: None,
            block: None,
            n_records: 0,
            n_blocks: 0,
            per_gene: vec![(0, 0, 0); b.genes.len()],
            tile_size: b.geometry.tile_size,
            density: DensitySpool::new(b.max_x + 1, b.max_y + 1, b.temp_dir())?,
        })
    }

    fn push(&mut self, r: Rec) -> Result<()> {
        let (count, exon) = match self.exon {
            Some(_) if !is_capture(r.key) => (r.count & 0xFFFF, r.count >> 16),
            _ => (r.count, 0),
        };
        match &mut self.pending {
            Some((key, pos, sum, exons)) if (*key, *pos) == (r.key, r.pos) => {
                if !is_capture(r.key) {
                    *sum += count as u64;
                    *exons += exon as u64;
                }
            }
            _ => {
                self.emit()?;
                self.pending = Some((r.key, r.pos, count as u64, exon as u64));
            }
        }
        Ok(())
    }

    fn emit(&mut self) -> Result<()> {
        let Some((key, pos, total, exon)) = self.pending.take() else { return Ok(()) };
        if is_capture(key) {
            if self.capture.is_none() {
                self.capture = Some(CaptureSink::new(&self.file, self.tile_size)?);
            }
            return self.capture.as_mut().unwrap().push(key as u32, pos, total as u8);
        }
        let (tx, ty) = morton::decode(key as u32);
        let t = self.tile_size;
        let (x, y) = (tx * t + pos % t, ty * t + pos / t);
        let (mut left, mut exon_left) = (total, exon);
        let mut records = 0;
        while left > 0 {
            let c = left.min(255) as u8;
            self.pos.push(pos)?;
            self.count.push(c)?;
            if let Some(column) = &mut self.exon {
                let e = exon_left.min(c as u64);
                column.push(e as u8)?;
                exon_left -= e;
            }
            self.density.push(x, y, c)?;
            left -= c as u64;
            records += 1;
        }
        self.n_records += records as u64;
        let g = &mut self.per_gene[(key >> 32) as usize];
        g.0 += total;
        g.1 += records as u64;
        if let Some(sum) = self.exon_total.get_mut((key >> 32) as usize) {
            *sum += exon;
        }
        match &mut self.block {
            Some((k, n)) if *k == key => *n += records,
            _ => {
                self.end_block()?;
                self.block = Some((key, records));
            }
        }
        Ok(())
    }

    fn end_block(&mut self) -> Result<()> {
        if let Some((key, n)) = self.block.take() {
            self.tile.push(key as u32)?;
            self.n.push(n)?;
            self.n_blocks += 1;
            self.per_gene[(key >> 32) as usize].2 += 1;
        }
        Ok(())
    }

    fn finish(mut self, b: &Builder, file: &H5File, progress: &Progress) -> Result<()> {
        self.emit()?;
        self.end_block()?;
        self.pos.finish()?;
        if let Some(c) = self.capture {
            c.finish(file)?;
        }
        self.count.finish()?;
        if let Some(c) = self.exon {
            c.finish()?;
            write_array(file, "genes/exon_total", &self.exon_total)?;
        }
        self.tile.finish()?;
        self.n.finish()?;

        let ids: Vec<&str> = b.genes.iter().map(|g| g.0.as_str()).collect();
        let names: Vec<&str> = b.genes.iter().map(|g| g.1.as_str()).collect();
        write_strings(file, "genes/id", &ids)?;
        write_strings(file, "genes/name", &names)?;
        let totals: Vec<u64> = self.per_gene.iter().map(|g| g.0).collect();
        write_array(file, "genes/total", &totals)?;
        write_array(file, "genes/record_ptr", &cumulative(self.per_gene.iter().map(|g| g.1)))?;
        write_array(file, "genes/block_ptr", &cumulative(self.per_gene.iter().map(|g| g.2)))?;

        self.density.write(file, progress)?;

        let g = &b.geometry;
        file.set_attr_string("format", "iSOV")?;
        file.set_attr_string("version", VERSION)?;
        file.set_attr_string("platform", &b.platform)?;
        file.set_attr_string("sample", &b.sample)?;
        file.set_attr_string("spot_shape", g.spot_shape.as_str())?;
        file.set_attr_numeric("spot_um", &g.spot_um)?;
        file.set_attr_numeric("unit_um", &g.unit_um)?;
        file.set_attr_array_numeric("origin_um", &g.origin_um)?;
        file.set_attr_numeric("tile_size", &g.tile_size)?;
        file.set_attr_numeric("width", &(b.max_x + 1))?;
        file.set_attr_numeric("height", &(b.max_y + 1))?;
        file.set_attr_numeric("n_records", &self.n_records)?;
        file.set_attr_numeric("total_count", &totals.iter().sum::<u64>())?;
        Ok(())
    }
}

fn cumulative(counts: impl Iterator<Item = u64>) -> Vec<u64> {
    let mut out = vec![0];
    for c in counts {
        out.push(out.last().unwrap() + c);
    }
    out
}

pub(crate) fn write_array<T: H5Type>(file: &H5File, name: &str, data: &[T]) -> Result<()> {
    let n = data.len() as u64;
    let ds = file.new_dataset::<T>().shape([n]).chunk(&[n.clamp(1, RECORD_CHUNK)]).shuffle_deflate(4).create(name)?;
    ds.write_raw(data)?;
    Ok(())
}

/// 定长字符串：压缩效果好，也能按区间读取。
pub(crate) fn write_strings(file: &H5File, name: &str, data: &[&str]) -> Result<()> {
    let width = data.iter().map(|s| s.len()).max().unwrap_or(0).max(1);
    let mut bytes = vec![0u8; width * data.len()];
    for (slot, s) in bytes.chunks_mut(width).zip(data) {
        slot[..s.len()].copy_from_slice(s.as_bytes());
    }
    let n = data.len() as u64;
    let ds = file
        .new_dataset::<u8>()
        .datatype(DatatypeMessage::fixed_string_utf8(width as u32))
        .shape([n])
        .chunk(&[n.clamp(1, 16_384)])
        .deflate(4)
        .create(name)?;
    ds.write_raw_bytes(&bytes)?;
    Ok(())
}

/// 全部基因的密度图需要按空间顺序写，而记录按基因顺序到达。
/// 先按行带分到临时文件，再逐带累加，内存只需要一条带。
struct DensitySpool {
    base_level: u32,
    width: usize,
    height: usize,
    bands: Vec<BufWriter<File>>,
}

impl DensitySpool {
    fn new(width: u32, height: u32, dir: &Path) -> Result<Self> {
        let mut base_level = 0;
        while width.max(height).div_ceil(1 << base_level) > DENSITY_MAX_SIDE {
            base_level += 1;
        }
        let (w, h) = (width.div_ceil(1 << base_level) as usize, height.div_ceil(1 << base_level) as usize);
        let bands = (0..h.div_ceil(DENSITY_CHUNK))
            .map(|_| Ok(BufWriter::with_capacity(1 << 16, tempfile::tempfile_in(dir)?)))
            .collect::<Result<_>>()?;
        Ok(Self { base_level, width: w, height: h, bands })
    }

    /// 列号 16 位、带内行号 8 位、计数 8 位，正好 4 字节。
    fn push(&mut self, x: u32, y: u32, count: u8) -> Result<()> {
        let (dx, dy) = (x >> self.base_level, y >> self.base_level);
        let row = dy % DENSITY_CHUNK as u32;
        let packed = dx << 16 | row << 8 | count as u32;
        self.bands[dy as usize / DENSITY_CHUNK].write_all(&packed.to_le_bytes())?;
        Ok(())
    }

    fn write(self, file: &H5File, progress: &Progress) -> Result<()> {
        let spec = PyramidSpec {
            group: "density",
            first_level: self.base_level,
            width: self.width,
            height: self.height,
            channels: 1,
            chunk: DENSITY_CHUNK,
            reduce: Reduce::Sum,
        };
        let mut out = PyramidWriter::<u32>::create(file, spec)?;
        let n_levels = out.n_levels() as u32;
        let n_bands = self.bands.len();
        for (i, band) in self.bands.into_iter().enumerate() {
            progress.report(tr("生成总表达图", "Building the density map"), i as f32 / n_bands as f32)?;
            let mut f = band.into_inner().map_err(|e| e.into_error())?;
            f.seek(SeekFrom::Start(0))?;
            let rows = DENSITY_CHUNK.min(self.height - i * DENSITY_CHUNK);
            let mut grid = vec![0u32; rows * self.width];
            let mut block = vec![0u8; 1 << 20];
            loop {
                let mut got = 0;
                while got < block.len() {
                    match f.read(&mut block[got..])? {
                        0 => break,
                        n => got += n,
                    }
                }
                for b in block[..got].chunks_exact(4) {
                    let v = u32::from_le_bytes(b.try_into().unwrap());
                    let cell = &mut grid[(v >> 8 & 0xFF) as usize * self.width + (v >> 16) as usize];
                    *cell = cell.saturating_add(v & 0xFF);
                }
                if got < block.len() {
                    break;
                }
            }
            out.push_rows(&grid)?;
        }
        out.finish()?;
        let group = file.root_group().group("density")?;
        group.set_attr_numeric("base_level", &self.base_level)?;
        group.set_attr_numeric("n_levels", &n_levels)?;
        Ok(())
    }
}
