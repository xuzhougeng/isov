//! 逐项核对一个文件是否符合 `docs/FORMAT.md`。写入方用它检查自己的输出，不必依赖 iSOV 的写入代码。
//!
//! 和 [`crate::IsovFile::open`] 不同：打开时遇到第一个问题就停下，这里尽量全部列出；
//! 打开时不读表达，这里读完每一条记录，核对排序、索引和各处的总数。内存占用与文件大小无关
//! （细胞索引除外，它本来就常驻内存）。
//!
//! 只核对文件自身是否一致，不判断数据对不对。不解码图像像素。

use std::path::Path;

use anyhow::Result;
use rust_hdf5::{ByteOrder, DatatypeMessage, H5Dataset, H5File, H5Group};
use serde::Serialize;

use crate::{Affine, Cancelled, Capture, Progress, SpotShape, VERSION, metadata, morton, provenance, read};

/// 每次读取的元素数。各列用同样的块，缓冲区的边界自然对齐。
const BLOCK: u64 = 1 << 20;
/// 坐标以 f32 存储，芯片边缘处的精度约 0.01 µm。
const EPS_UM: f64 = 0.02;

/// 一类问题。同一处的同类问题只列一次，`count` 是出现次数。
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Finding {
    /// 稳定的代码，供程序判断。
    pub code: &'static str,
    /// 在文件里的哪个位置。
    pub at: String,
    /// 第一次出现时的说明。
    pub message: String,
    pub count: u64,
}

#[derive(Debug, Default, Serialize)]
pub struct Checked {
    pub records: u64,
    pub capture_spots: u64,
    pub cells: u64,
    pub transcripts: u64,
}

#[derive(Debug, Default, Serialize)]
pub struct Report {
    pub version: String,
    /// 违反规范，读取方可能出错或读到错误的数据。
    pub errors: Vec<Finding>,
    /// 符合规范，但使用前应当知道。
    pub warnings: Vec<Finding>,
    pub checked: Checked,
}

impl Report {
    pub fn is_valid(&self) -> bool {
        self.errors.is_empty()
    }

    fn error(&mut self, code: &'static str, at: &str, message: impl FnOnce() -> String) {
        add(&mut self.errors, code, at, message);
    }

    fn warn(&mut self, code: &'static str, at: &str, message: impl FnOnce() -> String) {
        add(&mut self.warnings, code, at, message);
    }
}

fn add(list: &mut Vec<Finding>, code: &'static str, at: &str, message: impl FnOnce() -> String) {
    match list.iter_mut().find(|f| f.code == code && f.at == at) {
        Some(f) => f.count += 1,
        None => list.push(Finding { code, at: at.to_owned(), message: message(), count: 1 }),
    }
}

/// 核对整个文件。文件打不开、或根本不是 iSOV 时返回错误，其余问题都在 [`Report`] 里。
pub fn validate(path: &Path, progress: &Progress) -> Result<Report> {
    let file = read::open_h5(path)?;
    let mut c = Check { file: &file, report: Report::default(), progress };
    c.run()?;
    let mut report = c.report;
    // 最后真正打开一次：上面的检查若有遗漏，不能说文件是好的。
    if report.is_valid()
        && let Err(e) = crate::IsovFile::open(path)
    {
        report.error("cannot_open", "/", || format!("{e:#}"));
    }
    Ok(report)
}

#[derive(Clone, Copy, PartialEq)]
enum Type {
    U8,
    U16,
    U32,
    U64,
    F32,
    F64,
}

impl Type {
    fn name(self) -> &'static str {
        match self {
            Self::U8 => "u8",
            Self::U16 => "u16",
            Self::U32 => "u32",
            Self::U64 => "u64",
            Self::F32 => "f32",
            Self::F64 => "f64",
        }
    }

    fn of(t: &DatatypeMessage) -> Option<Self> {
        // 大端的数会被按小端解释成别的值，而不是读取失败。
        if let DatatypeMessage::FixedPoint { byte_order, size, .. } | DatatypeMessage::FloatingPoint { byte_order, size, .. } = t
            && *size > 1
            && *byte_order != ByteOrder::LittleEndian
        {
            return None;
        }
        Some(match t {
            DatatypeMessage::FixedPoint { size: 1, signed: false, .. } => Self::U8,
            DatatypeMessage::FixedPoint { size: 2, signed: false, .. } => Self::U16,
            DatatypeMessage::FixedPoint { size: 4, signed: false, .. } => Self::U32,
            DatatypeMessage::FixedPoint { size: 8, signed: false, .. } => Self::U64,
            DatatypeMessage::FloatingPoint { size: 4, .. } => Self::F32,
            DatatypeMessage::FloatingPoint { size: 8, .. } => Self::F64,
            _ => return None,
        })
    }
}

/// 从头到尾顺序读取的一列整数。
struct Stream {
    ds: H5Dataset,
    at: u64,
    buf: Vec<u32>,
    len: u64,
}

impl Stream {
    fn new(ds: H5Dataset, len: u64) -> Self {
        Self { ds, at: 0, buf: Vec::new(), len }
    }

    /// 从 `i` 开始、不超过 `n` 个连续的值；到块边界为止，所以可能更短。
    fn slice(&mut self, i: u64, n: u64) -> Result<&[u32]> {
        let start = i / BLOCK * BLOCK;
        if self.buf.is_empty() || self.at != start {
            self.buf = self.ds.read_numeric_slice_as::<u32>(&[start], &[BLOCK.min(self.len - start)])?;
            self.at = start;
        }
        let a = (i - start) as usize;
        Ok(&self.buf[a..(a + n as usize).min(self.buf.len())])
    }

    fn get(&mut self, i: u64) -> Result<u32> {
        Ok(self.slice(i, 1)?[0])
    }
}

struct Shape {
    tile: u32,
    width: u32,
    height: u32,
    unit_um: f64,
    origin_um: [f64; 2],
}

struct Check<'a> {
    file: &'a H5File,
    report: Report,
    progress: &'a Progress,
}

impl Check<'_> {
    fn run(&mut self) -> Result<()> {
        let root = self.file.root_group();
        self.report.version = self.file.attr_string("version").unwrap_or_default();
        let version = self.report.version.clone();
        let mut parts = version.split('.').map(|p| p.parse::<u32>());
        match (parts.next(), parts.next(), parts.next()) {
            (Some(Ok(1)), Some(Ok(minor)), None) => {
                let known: u32 = VERSION.split('.').nth(1).and_then(|v| v.parse().ok()).unwrap_or(0);
                if minor > known {
                    self.report.warn("newer_version", "/@version", || {
                        format!("version {version} is newer than {VERSION}; parts added since are not checked")
                    });
                }
            }
            (Some(Ok(major)), ..) if major != 1 => {
                // 主版本不同就是另一种格式，逐项核对没有意义。
                self.report.error("unsupported_version", "/@version", || format!("version {version}, expected 1.x"));
                return Ok(());
            }
            _ => self.report.error("bad_value", "/@version", || format!("{version:?} is not MAJOR.MINOR")),
        }
        for key in ["platform", "sample"] {
            self.text(&root, "/", key);
        }
        let groups = root.group_names()?;
        let has = |name: &str| groups.iter().any(|g| g == name);
        for name in ["genes", "blocks", "records", "density"] {
            if !has(name) {
                self.report.error("missing", &format!("/{name}"), || "required group".into());
            }
        }
        if let Ok(a) = root.attr_names()
            && a.iter().any(|k| k == "pixel_transform")
        {
            self.transform(&root, "/", "pixel_transform");
        }
        let shape = self.geometry(&root);
        if let Some(shape) = &shape
            && ["genes", "blocks", "records", "density"].iter().all(|g| has(g))
        {
            let done = self.expression(&root, shape);
            self.survive("/records", done)?;
            if has("capture") {
                let done = self.capture(shape);
                self.survive("/capture", done)?;
            }
            if has("transcripts") {
                let done = self.transcripts(shape);
                self.survive("/transcripts", done)?;
            }
        }
        if has("images") {
            for name in root.group("images")?.group_names()? {
                let done = self.image(&name);
                self.survive(&format!("/images/{name}"), done)?;
            }
        }
        if has("segmentations") {
            for name in root.group("segmentations")?.group_names()? {
                let done = self.segmentation(&name);
                self.survive(&format!("/segmentations/{name}"), done)?;
            }
        }
        let done = self.provenance(has(provenance::GROUP));
        self.survive("/provenance", done)
    }

    /// 一部分读不出来（例如压缩块损坏）不妨碍检查其余部分。取消则立即停止。
    fn survive(&mut self, at: &str, done: Result<()>) -> Result<()> {
        match done {
            Err(e) if e.is::<Cancelled>() => Err(e),
            Err(e) => {
                self.report.error("unreadable", at, || format!("{e:#}"));
                Ok(())
            }
            Ok(()) => Ok(()),
        }
    }

    fn geometry(&mut self, root: &H5Group) -> Option<Shape> {
        if let Some(s) = self.text(root, "/", "spot_shape")
            && SpotShape::parse(&s).is_none()
        {
            self.report.error("bad_value", "/@spot_shape", || format!("{s:?}, expected square, circle or point"));
        }
        if let Some([v]) = self.numbers::<1>(root, "/", "spot_um")
            && v < 0.0
        {
            self.report.error("bad_value", "/@spot_um", || format!("{v} is negative"));
        }
        let unit = self.numbers::<1>(root, "/", "unit_um");
        let origin = self.numbers::<2>(root, "/", "origin_um");
        let [tile, width, height] = ["tile_size", "width", "height"].map(|k| self.whole(root, "/", k));
        let mut ok = true;
        if let Some([v]) = unit
            && v <= 0.0
        {
            self.report.error("bad_value", "/@unit_um", || format!("{v} is not positive"));
            ok = false;
        }
        if let Some(t) = tile
            && !(t.is_power_of_two() && t <= 4096)
        {
            self.report.error("bad_value", "/@tile_size", || format!("{t} is not a power of two up to 4096"));
            ok = false;
        }
        for (key, v) in [("width", width), ("height", height)] {
            // tile 坐标各占 16 位。
            let limit = tile.map_or(u32::MAX as u64, |t| t << 16).min(u32::MAX as u64);
            if let Some(v) = v
                && !(1..=limit).contains(&v)
            {
                self.report.error("bad_value", &format!("/@{key}"), || format!("{v} is not in 1..={limit}"));
                ok = false;
            }
        }
        let ([unit_um], origin_um, tile, width, height) = (unit?, origin?, tile?, width?, height?);
        ok.then_some(Shape { tile: tile as u32, width: width as u32, height: height as u32, unit_um, origin_um })
    }

    /// 基因目录、索引、记录和总表达图。
    fn expression(&mut self, root: &H5Group, s: &Shape) -> Result<()> {
        let ids = self.strings("genes/id");
        let names = self.strings("genes/name");
        let n = ids.as_ref().map(|v| v.len() as u64);
        if let (Some(n), Some(names)) = (n, &names) {
            self.length("genes/name", names.len() as u64, n);
        }
        if let Some(ids) = &ids {
            let mut seen = std::collections::HashSet::new();
            for id in ids.iter().filter(|id| !seen.insert(id.as_str())) {
                self.report.warn("duplicate_gene", "/genes/id", || format!("{id:?} is listed more than once"));
            }
        }
        let pos_type = if s.tile <= 256 { Type::U16 } else { Type::U32 };
        let pos = self.column("records/pos", pos_type, None);
        let len = pos.as_ref().map(|(_, n)| *n);
        let count = self.column("records/count", Type::U8, len);
        let exon = self.optional("records", "exon").then(|| self.column("records/exon", Type::U8, len));
        let exon_total = self.optional("genes", "exon_total").then(|| self.array("genes/exon_total", n));
        if exon.is_some() != exon_total.is_some() {
            let (at, other) = if exon.is_some() { ("/genes/exon_total", "records/exon") } else { ("/records/exon", "genes/exon_total") };
            self.report.error("missing", at, || format!("required because {other} is present"));
        }
        let tiles = self.column("blocks/tile", Type::U32, None);
        let blocks = tiles.as_ref().map(|(_, n)| *n);
        let sizes = self.column("blocks/n", Type::U32, blocks);
        let totals = self.array("genes/total", n);
        let record_ptr = self.pointer("genes/record_ptr", n, len);
        let block_ptr = self.pointer("genes/block_ptr", n, blocks);
        if let (Some(want), Some(len)) = (self.whole(root, "/", "n_records"), len) {
            self.total("/@n_records", want, len);
        }
        let total_count = self.whole(root, "/", "total_count");
        if let (Some(want), Some(totals)) = (total_count, &totals) {
            self.total("/@total_count", want, totals.iter().sum());
        }
        // 下面要靠索引找到每条记录，索引本身有错就没有可靠的结论。
        let (Some((pos, _)), Some((count, _)), Some((tiles, _)), Some((sizes, _))) = (pos, count, tiles, sizes) else {
            return Ok(());
        };
        let (Some(totals), Some(record_ptr), Some(block_ptr), Some(len)) = (totals, record_ptr, block_ptr, len) else {
            return Ok(());
        };
        let exon = match (exon.flatten(), exon_total.flatten()) {
            (Some((ds, _)), Some(t)) => Some((Stream::new(ds, len), t)),
            _ => None,
        };
        let density = self.density(s, total_count)?;
        let sums = self.records(s, Records {
            pos: Stream::new(pos, len),
            count: Stream::new(count, len),
            exon,
            tiles: Stream::new(tiles, *block_ptr.last().unwrap_or(&0)),
            sizes: Stream::new(sizes, *block_ptr.last().unwrap_or(&0)),
            totals,
            record_ptr,
            block_ptr,
            base: density.as_ref().map_or(0, |d| d.base),
        })?;
        self.report.checked.records = len;
        if let Some(d) = density
            && !d.saturated
            && (d.rows != sums.rows[..d.rows.len()] || d.columns != sums.columns[..d.columns.len()])
        {
            self.report.error("bad_total", "/density", || "row and column sums differ from the records".into());
        }
        Ok(())
    }

    fn records(&mut self, s: &Shape, mut r: Records) -> Result<Sums> {
        let mut sums = Sums {
            columns: vec![0; (s.width as usize).div_ceil(1 << r.base)],
            rows: vec![0; (s.height as usize).div_ceil(1 << r.base)],
        };
        let (shift, mask, area) = (s.tile.trailing_zeros(), s.tile - 1, s.tile * s.tile);
        let mut done = 0u64;
        for g in 0..r.totals.len() {
            let (mut at, end) = (r.record_ptr[g], r.record_ptr[g + 1]);
            let (mut total, mut exons) = (0u64, 0u64);
            let mut previous = None;
            let mut fits = true;
            for b in r.block_ptr[g]..r.block_ptr[g + 1] {
                let (tile, n) = (r.tiles.get(b)?, r.sizes.get(b)? as u64);
                if previous.is_some_and(|p| p >= tile) {
                    self.report.error("bad_order", "/blocks/tile", || {
                        format!("tiles of gene {g} are not in ascending Morton order at block {b}")
                    });
                }
                previous = Some(tile);
                if n == 0 {
                    self.report.error("bad_value", "/blocks/n", || format!("block {b} is empty; list only non-empty blocks"));
                }
                if at + n > end {
                    fits = false;
                    break;
                }
                let (tx, ty) = morton::decode(tile);
                let (x0, y0) = ((tx as u64) << shift, (ty as u64) << shift);
                let stop = at + n;
                let mut last = 0u32;
                while at < stop {
                    let pos = r.pos.slice(at, stop - at)?;
                    let count = r.count.slice(at, stop - at)?;
                    let exon = match &mut r.exon {
                        Some((e, _)) => e.slice(at, stop - at)?,
                        None => &[],
                    };
                    for (i, (&p, &c)) in pos.iter().zip(count).enumerate() {
                        let (x, y) = (x0 + (p & mask) as u64, y0 + (p >> shift) as u64);
                        if p >= area || x >= s.width as u64 || y >= s.height as u64 {
                            self.report.error("out_of_bounds", "/records/pos", || {
                                format!("record {} is at ({x}, {y}), outside {} × {}", at + i as u64, s.width, s.height)
                            });
                            continue;
                        }
                        if p < last {
                            self.report.error("bad_order", "/records/pos", || {
                                format!("record {} is before its predecessor in the same block", at + i as u64)
                            });
                        }
                        last = p;
                        if c == 0 {
                            self.report.error("bad_value", "/records/count", || format!("record {} is zero", at + i as u64));
                        }
                        total += c as u64;
                        sums.columns[(x >> r.base) as usize] += c as u64;
                        sums.rows[(y >> r.base) as usize] += c as u64;
                        if let Some(&e) = exon.get(i) {
                            exons += e as u64;
                            if e > c {
                                self.report.error("bad_value", "/records/exon", || {
                                    format!("record {} has {e} exon UMIs among {c}", at + i as u64)
                                });
                            }
                        }
                    }
                    let read = pos.len() as u64;
                    at += read;
                    done += read;
                    if at.is_multiple_of(BLOCK) {
                        self.progress.report("Checking records", done as f32 / r.pos.len.max(1) as f32)?;
                    }
                }
            }
            if at != end || !fits {
                self.report.error("bad_index", "/blocks/n", || {
                    format!("blocks of gene {g} do not add up to its {} records", end - r.record_ptr[g])
                });
                continue;
            }
            if total != r.totals[g] {
                let want = r.totals[g];
                self.report.error("bad_total", "/genes/total", || format!("gene {g}: {want} stated, {total} in the records"));
            }
            if let Some((_, t)) = &r.exon
                && t[g] != exons
            {
                let want = t[g];
                self.report.error("bad_total", "/genes/exon_total", || format!("gene {g}: {want} stated, {exons} in the records"));
            }
        }
        Ok(sums)
    }

    fn density(&mut self, s: &Shape, total: Option<u64>) -> Result<Option<Density>> {
        let g = self.file.root_group().group("density")?;
        let (Some(base), Some(levels)) = (self.whole(&g, "/density", "base_level"), self.whole(&g, "/density", "n_levels"))
        else {
            return Ok(None);
        };
        if base > 31 || levels == 0 || levels > 32 {
            self.report.error("bad_value", "/density", || format!("base_level {base}, n_levels {levels}"));
            return Ok(None);
        }
        let (mut w, mut h) = ((s.width as u64).div_ceil(1 << base), (s.height as u64).div_ceil(1 << base));
        let mut out = None;
        for l in base..base + levels {
            let name = format!("density/level_{l}");
            let Some(ds) = self.raster(&name, &[Type::U32], [h, w], &[1])? else { return Ok(None) };
            let mut d = Density { base: base as u32, rows: vec![0; h as usize], columns: vec![0; w as usize], saturated: false };
            for y in (0..h).step_by(256) {
                self.progress.report("Checking the density map", y as f32 / h as f32)?;
                let n = 256.min(h - y);
                for (i, row) in ds.read_slice::<u32>(&[y, 0], &[n, w])?.chunks_exact(w as usize).enumerate() {
                    for (column, &v) in d.columns.iter_mut().zip(row) {
                        *column += v as u64;
                        d.rows[y as usize + i] += v as u64;
                        d.saturated |= v == u32::MAX;
                    }
                }
            }
            let sum: u64 = d.rows.iter().sum();
            if let Some(total) = total
                && !d.saturated
            {
                self.total(&format!("/{name}"), total, sum);
            }
            out.get_or_insert(d);
            (w, h) = (w.div_ceil(2), h.div_ceil(2));
        }
        Ok(out)
    }

    fn capture(&mut self, s: &Shape) -> Result<()> {
        let g = self.file.root_group().group("capture")?;
        let stated = ["n_outside_tissue", "n_in_tissue", "n_tissue_unknown"].map(|k| self.whole(&g, "/capture", k));
        let pos = self.column("capture/pos", if s.tile <= 256 { Type::U16 } else { Type::U32 }, None);
        let len = pos.as_ref().map(|(_, n)| *n);
        let state = self.column("capture/state", Type::U8, len);
        let tiles = self.array32("capture/tile", None);
        let sizes = self.array32("capture/n", tiles.as_ref().map(|t| t.len() as u64));
        let (Some((pos, len)), Some((state, _)), Some(tiles), Some(sizes)) = (pos, state, tiles, sizes) else { return Ok(()) };
        self.ascending("/capture/tile", &tiles);
        let sum: u64 = sizes.iter().map(|&n| n as u64).sum();
        if sum != len {
            self.report.error("bad_index", "/capture/n", || format!("adds up to {sum}, but there are {len} capture spots"));
            return Ok(());
        }
        let (mut pos, mut state) = (Stream::new(pos, len), Stream::new(state, len));
        let mut found = [0u64; 4];
        let mut at = 0;
        for (&tile, &n) in tiles.iter().zip(&sizes) {
            let (tx, ty) = morton::decode(tile);
            let stop = at + n as u64;
            let mut last = None;
            while at < stop {
                let p = pos.slice(at, stop - at)?;
                for (i, (&p, &v)) in p.iter().zip(state.slice(at, stop - at)?).enumerate() {
                    let (x, y) = (tx as u64 * s.tile as u64 + (p % s.tile) as u64, ty as u64 * s.tile as u64 + (p / s.tile) as u64);
                    if p >= s.tile * s.tile || x >= s.width as u64 || y >= s.height as u64 {
                        self.report.error("out_of_bounds", "/capture/pos", || format!("capture spot {} is at ({x}, {y})", at + i as u64));
                    }
                    if last.is_some_and(|l| l >= p) {
                        self.report.error("bad_order", "/capture/pos", || {
                            format!("capture spot {} is repeated or before its predecessor", at + i as u64)
                        });
                    }
                    last = Some(p);
                    match Capture::from_u8(v as u8) {
                        Some(_) => found[v as usize] += 1,
                        None => self.report.error("bad_value", "/capture/state", || format!("{v}, expected 1, 2 or 3")),
                    }
                }
                at += p.len() as u64;
            }
        }
        for ((key, want), found) in ["n_outside_tissue", "n_in_tissue", "n_tissue_unknown"].iter().zip(stated).zip(&found[1..]) {
            if let Some(want) = want {
                self.total(&format!("/capture/@{key}"), want, *found);
            }
        }
        self.report.checked.capture_spots = len;
        Ok(())
    }

    fn transcripts(&mut self, s: &Shape) -> Result<()> {
        let columns = self.strings("transcripts/columns");
        if let Some(c) = &columns
            && c.len() < 2
        {
            self.report.error("wrong_length", "/transcripts/columns", || format!("{} columns, at least 2 expected", c.len()));
        }
        let gene = self.column("transcripts/gene", Type::U32, None);
        let len = gene.as_ref().map(|(_, n)| *n);
        let x = self.column("transcripts/x_um", Type::F64, len);
        let y = self.column("transcripts/y_um", Type::F64, len);
        let text = self.column("transcripts/text", Type::U8, None);
        let bytes = text.as_ref().map(|(_, n)| *n);
        let tiles = self.array32("transcripts/tile", None);
        let n = tiles.as_ref().map(|t| t.len() as u64);
        let ptr = self.pointer("transcripts/ptr", n, len);
        let byte_ptr = self.pointer("transcripts/byte_ptr", n, bytes);
        let genes = self.file.dataset("genes/id").and_then(|d| d.shape()).map_or(0, |s| s[0]);
        let (Some(columns), Some((gene, len)), Some((x, _)), Some((y, _)), Some((text, _))) = (columns, gene, x, y, text) else {
            return Ok(());
        };
        let (Some(tiles), Some(ptr), Some(byte_ptr)) = (tiles, ptr, byte_ptr) else { return Ok(()) };
        self.ascending("/transcripts/tile", &tiles);
        let side = s.tile as f64 * s.unit_um;
        for (i, &tile) in tiles.iter().enumerate() {
            if i % 64 == 0 {
                self.progress.report("Checking transcripts", ptr[i] as f32 / len.max(1) as f32)?;
            }
            let (a, n) = (ptr[i], ptr[i + 1] - ptr[i]);
            let (b, m) = (byte_ptr[i], byte_ptr[i + 1] - byte_ptr[i]);
            if n == 0 || m == 0 {
                self.report.error("bad_index", "/transcripts/ptr", || format!("tile {tile} is empty; list only non-empty tiles"));
                continue;
            }
            for g in gene.read_slice::<u32>(&[a], &[n])? {
                if g as u64 >= genes {
                    self.report.error("out_of_bounds", "/transcripts/gene", || format!("gene {g} of {genes}"));
                }
            }
            let (tx, ty) = morton::decode(tile);
            for (k, (ds, t, name)) in [(&x, tx, "x_um"), (&y, ty, "y_um")].into_iter().enumerate() {
                let lo = s.origin_um[k] + t as f64 * side;
                for v in ds.read_slice::<f64>(&[a], &[n])? {
                    // 量化到格点时允许一格的误差。
                    if !(v >= lo - s.unit_um && v <= lo + side + s.unit_um) {
                        self.report.error("out_of_bounds", &format!("/transcripts/{name}"), || {
                            format!("{v} is outside its tile, {lo} to {}", lo + side)
                        });
                    }
                }
            }
            let raw = text.read_slice::<u8>(&[b], &[m])?;
            let fields = raw.iter().filter(|&&c| c == 0).count() as u64;
            if fields != n * columns.len() as u64 || raw.last() != Some(&0) {
                self.report.error("bad_index", "/transcripts/text", || {
                    format!("tile {tile}: {fields} fields for {n} rows of {} columns", columns.len())
                });
            }
            if std::str::from_utf8(&raw).is_err() {
                self.report.error("bad_value", "/transcripts/text", || format!("tile {tile} is not UTF-8"));
            }
        }
        self.report.checked.transcripts = len;
        Ok(())
    }

    fn image(&mut self, name: &str) -> Result<()> {
        let base = format!("images/{name}");
        let at = format!("/{base}");
        let g = self.file.root_group().group(&base)?;
        self.transform(&g, &at, "transform");
        if let Some([lo, hi]) = self.numbers::<2>(&g, &at, "window")
            && lo >= hi
        {
            // 纯色图像的窗口可以没有宽度，读取方照样能画。
            self.report.warn("empty_window", &format!("{at}/@window"), || format!("[{lo}, {hi}] has no width"));
        }
        let (w, h, n) = (self.whole(&g, &at, "width"), self.whole(&g, &at, "height"), self.whole(&g, &at, "n_levels"));
        let (Some(mut w), Some(mut h), Some(n)) = (w, h, n) else { return Ok(()) };
        if w == 0 || h == 0 || n == 0 || n > 32 {
            self.report.error("bad_value", &at, || format!("{w} × {h} pixels, {n} levels"));
            return Ok(());
        }
        for l in 0..n {
            self.raster(&format!("{base}/level_{l}"), &[Type::U8, Type::U16], [h, w], &[1, 3])?;
            (w, h) = (w.div_ceil(2), h.div_ceil(2));
        }
        Ok(())
    }

    fn segmentation(&mut self, name: &str) -> Result<()> {
        let base = format!("segmentations/{name}");
        let at = format!("/{base}");
        let g = self.file.root_group().group(&base)?;
        let ids = self.strings(&format!("{base}/cell_id"));
        let n = ids.as_ref().map(|v| v.len() as u64);
        if let Some(i) = ids.iter().flatten().position(|id| id.is_empty()) {
            self.report.error("bad_value", &format!("{at}/cell_id"), || format!("cell {i} has no id"));
        }
        if let (Some(want), Some(n)) = (self.whole(&g, &at, "n_cells"), n) {
            self.total(&format!("{at}/@n_cells"), want, n);
        }
        let tile_um = self.numbers::<1>(&g, &at, "tile_um");
        let radius = self.numbers::<1>(&g, &at, "max_radius_um");
        self.numbers::<1>(&g, &at, "median_diameter_um");
        let origin = match g.attr_names()?.iter().any(|k| k == "tile_origin_um") {
            true => self.numbers::<2>(&g, &at, "tile_origin_um"),
            false => Some([0.0; 2]),
        };
        if let Some([v]) = tile_um
            && v <= 0.0
        {
            self.report.error("bad_value", &format!("{at}/@tile_um"), || format!("{v} is not positive"));
            return Ok(());
        }
        let vertices = self.matrix(&format!("{base}/vertices"), None);
        let tiles = self.array32(&format!("{base}/tile"), n);
        let ptr = self.pointer(&format!("{base}/vertex_ptr"), n, vertices.as_ref().map(|v| v.1));
        let names = g.group_names()?;
        let datasets = g.dataset_names()?;
        let stored = datasets.iter().any(|d| d == "center").then(|| self.matrix(&format!("{base}/center"), n)).flatten();
        if names.iter().any(|d| d == "metadata") {
            if !datasets.iter().any(|d| d == "center") {
                self.report.error("missing", &format!("{at}/center"), || "required because the layer has metadata".into());
            }
            for column in g.group("metadata")?.group_names()? {
                self.metadata(&format!("{base}/metadata/{column}"), n)?;
            }
        }
        if let Some(t) = &tiles
            && let Some(i) = t.windows(2).position(|w| w[0] > w[1])
        {
            self.report.error("bad_order", &format!("{at}/tile"), || format!("cell {} is before its predecessor", i + 1));
        }
        let (Some((vertices, _)), Some(tiles), Some(ptr)) = (vertices, tiles, ptr) else { return Ok(()) };
        let (Some([side]), Some([radius]), Some(origin)) = (tile_um, radius, origin) else { return Ok(()) };
        let stored = match stored {
            Some((ds, _)) => Some(ds.read_raw::<f32>()?),
            None => None,
        };
        let mut i = 0;
        while i < tiles.len() {
            self.progress.report("Checking cell boundaries", i as f32 / tiles.len() as f32)?;
            // 一次读约一百万个顶点，至少一个细胞。
            let end = ptr.partition_point(|&p| p <= ptr[i] + BLOCK).saturating_sub(1).clamp(i + 1, tiles.len());
            let v = match ptr[end] - ptr[i] {
                0 => Vec::new(),
                n => vertices.read_slice::<f32>(&[ptr[i], 0], &[n, 2])?,
            };
            for c in i..end {
                let points = v[(ptr[c] - ptr[i]) as usize * 2..(ptr[c + 1] - ptr[i]) as usize * 2].as_chunks::<2>().0;
                if points.len() < 3 || points.iter().flatten().any(|v| !v.is_finite()) {
                    self.report.error("bad_value", &format!("{at}/vertices"), || {
                        format!("cell {c} is not a polygon of at least 3 finite vertices")
                    });
                    continue;
                }
                if points.first() == points.last() {
                    self.report.error("bad_value", &format!("{at}/vertices"), || format!("cell {c} repeats its first vertex at the end"));
                }
                let (tx, ty) = morton::decode(tiles[c]);
                for (k, t) in [tx, ty].into_iter().enumerate() {
                    let lo = points.iter().map(|p| p[k]).fold(f32::MAX, f32::min) as f64;
                    let hi = points.iter().map(|p| p[k]).fold(f32::MIN, f32::max) as f64;
                    let (mid, corner) = ((lo + hi) / 2.0, origin[k] + t as f64 * side);
                    if mid < corner - EPS_UM || mid > corner + side + EPS_UM {
                        self.report.error("bad_index", &format!("{at}/tile"), || {
                            format!("cell {c} is centered at {mid} µm, outside its tile, {corner} to {}", corner + side)
                        });
                    }
                    if (hi - lo) / 2.0 > radius + EPS_UM {
                        self.report.error("bad_value", &format!("{at}/@max_radius_um"), || {
                            format!("{radius}, but cell {c} extends {} µm from its center", (hi - lo) / 2.0)
                        });
                    }
                    if let Some(s) = &stored
                        && (s[2 * c + k].is_nan() || (s[2 * c + k] as f64 - mid).abs() > EPS_UM)
                    {
                        self.report.error("bad_value", &format!("{at}/center"), || {
                            format!("cell {c}: {} stated, {mid} from its vertices", s[2 * c + k])
                        });
                    }
                }
            }
            i = end;
        }
        self.report.checked.cells += tiles.len() as u64;
        Ok(())
    }

    fn metadata(&mut self, base: &str, n: Option<u64>) -> Result<()> {
        let at = format!("/{base}");
        let g = self.file.root_group().group(base)?;
        match self.text(&g, &at, "kind").as_deref() {
            Some("continuous") => {
                self.column(&format!("{base}/value"), Type::F32, n);
            }
            Some("category") => {
                let labels = self.strings(&format!("{base}/label"));
                let codes = self.column(&format!("{base}/code"), Type::U16, n);
                let (Some(labels), Some((codes, _))) = (labels, codes) else { return Ok(()) };
                if labels.len() > metadata::MAX_LABELS {
                    self.report.error("bad_value", &format!("{at}/label"), || format!("{} labels, at most 256 allowed", labels.len()));
                }
                for (i, c) in codes.read_raw::<u16>()?.into_iter().enumerate() {
                    if c != metadata::MISSING && c as usize >= labels.len() {
                        self.report.error("out_of_bounds", &format!("{at}/code"), || {
                            format!("cell {i} has label {c} of {}", labels.len())
                        });
                    }
                }
            }
            Some(k) => self.report.error("bad_value", &format!("{at}/@kind"), || format!("{k:?}, expected continuous or category")),
            None => {}
        }
        Ok(())
    }

    fn provenance(&mut self, present: bool) -> Result<()> {
        let mut imported = false;
        if present {
            for n in provenance::numbered(self.file)? {
                let at = format!("/{}/{n}", provenance::GROUP);
                match provenance::entry(self.file, n) {
                    Ok(v) => match v["action"].as_str() {
                        Some(a) => imported |= a == "import",
                        None => self.report.error("bad_value", &at, || "not a JSON object with an \"action\"".into()),
                    },
                    Err(e) => self.report.error("bad_value", &at, || format!("{e:#}")),
                }
            }
        }
        if !imported {
            self.report.warn("unknown_origin", "/provenance", || {
                "nothing says how the expression was imported or what was left out".into()
            });
        }
        Ok(())
    }

    // ---- 读取并核对类型和长度。有问题就登记并返回 `None`。

    fn text(&mut self, g: &H5Group, at: &str, key: &str) -> Option<String> {
        // 数字属性也能按文字读出一串字节，所以先看类型。
        let read = g.attr(key).and_then(|a| Ok((a.datatype()?, a.read_string()?)));
        match read {
            Ok((DatatypeMessage::FixedString { .. } | DatatypeMessage::VarLenString { .. }, v)) => Some(v),
            Ok(_) => {
                self.report.error("wrong_type", &attribute(at, key), || "expected a string".into());
                None
            }
            Err(e) => {
                self.attribute_problem(g, at, key, &e.to_string());
                None
            }
        }
    }

    fn numbers<const N: usize>(&mut self, g: &H5Group, at: &str, key: &str) -> Option<[f64; N]> {
        let read = g.attr(key).and_then(|a| a.read_numeric_as::<f64>());
        match read {
            Ok(v) if v.iter().any(|v| !v.is_finite()) => {
                self.report.error("bad_value", &attribute(at, key), || format!("{v:?} is not finite"));
                None
            }
            Ok(v) => {
                let n = v.len();
                let v = v.try_into().ok();
                if v.is_none() {
                    self.report.error("wrong_length", &attribute(at, key), || format!("{n} values, expected {N}"));
                }
                v
            }
            Err(e) => {
                self.attribute_problem(g, at, key, &e.to_string());
                None
            }
        }
    }

    fn whole(&mut self, g: &H5Group, at: &str, key: &str) -> Option<u64> {
        match g.attr(key).and_then(|a| a.read_numeric_as::<u64>()).as_deref() {
            Ok(&[v]) => Some(v),
            Ok(v) => {
                self.report.error("wrong_length", &attribute(at, key), || format!("{} values, expected 1", v.len()));
                None
            }
            Err(e) => {
                self.attribute_problem(g, at, key, &format!("expected a non-negative integer: {e}"));
                None
            }
        }
    }

    fn attribute_problem(&mut self, g: &H5Group, at: &str, key: &str, error: &str) {
        let present = g.attr_names().is_ok_and(|a| a.iter().any(|k| k == key));
        let code = if present { "wrong_type" } else { "missing" };
        self.report.error(code, &attribute(at, key), || if present { error.to_owned() } else { "required attribute".into() });
    }

    fn transform(&mut self, g: &H5Group, at: &str, key: &str) {
        if let Some(t) = self.numbers::<6>(g, at, key)
            && Affine(t).inverse().is_none()
        {
            self.report.error("bad_value", &attribute(at, key), || format!("{t:?} is not invertible"));
        }
    }

    fn optional(&self, group: &str, name: &str) -> bool {
        self.file.root_group().group(group).and_then(|g| g.dataset_names()).is_ok_and(|d| d.iter().any(|n| n == name))
    }

    fn dataset(&mut self, name: &str) -> Option<(H5Dataset, Vec<u64>)> {
        let found = self.file.dataset(name).and_then(|d| d.shape().map(|s| (d, s)));
        if let Err(e) = &found {
            let (group, leaf) = name.rsplit_once('/').unwrap_or(("", name));
            match self.optional(group, leaf) {
                true => self.report.error("unreadable", &format!("/{name}"), || e.to_string()),
                false => self.report.error("missing", &format!("/{name}"), || "required dataset".into()),
            }
        }
        found.ok()
    }

    fn typed(&mut self, name: &str, types: &[Type]) -> Option<(H5Dataset, Vec<u64>)> {
        let (ds, shape) = self.dataset(name)?;
        let found = ds.datatype().ok();
        if !found.as_ref().and_then(Type::of).is_some_and(|t| types.contains(&t)) {
            let want = types.iter().map(|t| t.name()).collect::<Vec<_>>().join(" or ");
            self.report.error("wrong_type", &format!("/{name}"), || format!("expected {want}, little-endian"));
            return None;
        }
        Some((ds, shape))
    }

    /// 一维数据集。`len` 是它应有的长度。
    fn column(&mut self, name: &str, kind: Type, len: Option<u64>) -> Option<(H5Dataset, u64)> {
        let (ds, shape) = self.typed(name, &[kind])?;
        let &[n] = shape.as_slice() else {
            self.report.error("wrong_length", &format!("/{name}"), || format!("shape {shape:?}, expected one dimension"));
            return None;
        };
        (len.is_none_or(|len| self.length(name, n, len))).then_some((ds, n))
    }

    /// `[n, 2]` 的 f32。
    fn matrix(&mut self, name: &str, len: Option<u64>) -> Option<(H5Dataset, u64)> {
        let (ds, shape) = self.typed(name, &[Type::F32])?;
        let &[n, 2] = shape.as_slice() else {
            self.report.error("wrong_length", &format!("/{name}"), || format!("shape {shape:?}, expected [n, 2]"));
            return None;
        };
        (len.is_none_or(|len| self.length(name, n, len))).then_some((ds, n))
    }

    fn raster(&mut self, name: &str, types: &[Type], size: [u64; 2], channels: &[u64]) -> Result<Option<H5Dataset>> {
        let Some((ds, shape)) = self.typed(name, types) else { return Ok(None) };
        let depth = match shape.as_slice() {
            [_, _] => 1,
            &[_, _, c] => c,
            _ => 0,
        };
        if shape.len() < 2 || shape[..2] != size || !channels.contains(&depth) {
            self.report.error("wrong_length", &format!("/{name}"), || format!("shape {shape:?}, expected {size:?}"));
            return Ok(None);
        }
        Ok(Some(ds))
    }

    fn length(&mut self, name: &str, found: u64, want: u64) -> bool {
        if found != want {
            self.report.error("wrong_length", &format!("/{name}"), || format!("{found} entries, expected {want}"));
        }
        found == want
    }

    fn strings(&mut self, name: &str) -> Option<Vec<String>> {
        let (ds, shape) = self.dataset(name)?;
        if shape.len() != 1 {
            self.report.error("wrong_length", &format!("/{name}"), || format!("shape {shape:?}, expected one dimension"));
            return None;
        }
        if shape == [0] {
            return Some(Vec::new());
        }
        ds.read_strings().map_err(|e| self.report.error("wrong_type", &format!("/{name}"), || e.to_string())).ok()
    }

    fn array(&mut self, name: &str, len: Option<u64>) -> Option<Vec<u64>> {
        let (ds, _) = self.column(name, Type::U64, len)?;
        self.values(name, ds.read_raw::<u64>().map_err(Into::into))
    }

    fn array32(&mut self, name: &str, len: Option<u64>) -> Option<Vec<u32>> {
        let (ds, _) = self.column(name, Type::U32, len)?;
        self.values(name, ds.read_raw::<u32>().map_err(Into::into))
    }

    fn values<T>(&mut self, name: &str, read: Result<Vec<T>>) -> Option<Vec<T>> {
        read.map_err(|e| self.report.error("unreadable", &format!("/{name}"), || format!("{e:#}"))).ok()
    }

    /// 区间边界：比条目多一项，从零开始，不减，最后等于被指向的长度。
    fn pointer(&mut self, name: &str, entries: Option<u64>, target: Option<u64>) -> Option<Vec<u64>> {
        let p = self.array(name, entries.map(|n| n + 1))?;
        let ok = p.first() == Some(&0) && p.windows(2).all(|w| w[0] <= w[1]) && target.is_none_or(|t| p.last() == Some(&t));
        if !ok {
            self.report.error("bad_index", &format!("/{name}"), || match target {
                Some(t) => format!("must start at 0, never decrease and end at {t}"),
                None => "must start at 0 and never decrease".into(),
            });
        }
        (ok && target.is_some() && entries.is_some()).then_some(p)
    }

    fn ascending(&mut self, at: &str, tiles: &[u32]) {
        if let Some(i) = tiles.windows(2).position(|w| w[0] >= w[1]) {
            self.report.error("bad_order", at, || format!("tile {} is repeated or before its predecessor", i + 1));
        }
    }

    fn total(&mut self, at: &str, stated: u64, found: u64) {
        if stated != found {
            self.report.error("bad_total", at, || format!("{stated} and {found} should be equal"));
        }
    }
}

fn attribute(at: &str, key: &str) -> String {
    format!("{}/@{key}", at.trim_end_matches('/'))
}

struct Records {
    pos: Stream,
    count: Stream,
    exon: Option<(Stream, Vec<u64>)>,
    tiles: Stream,
    sizes: Stream,
    totals: Vec<u64>,
    record_ptr: Vec<u64>,
    block_ptr: Vec<u64>,
    /// 总表达图最精细一层的层级，按它累加行和列。
    base: u32,
}

struct Sums {
    columns: Vec<u64>,
    rows: Vec<u64>,
}

struct Density {
    base: u32,
    columns: Vec<u64>,
    rows: Vec<u64>,
    /// 有格子到了 u32 的上限，和不再等于总数。
    saturated: bool,
}
