//! Optional, unmerged single-molecule observations. Spatial order lets a reviewer
//! inspect every gene in a small field without loading the whole slide.
use std::collections::{BTreeMap, HashMap};
use std::fs::File;
use std::io::{Read, Seek, SeekFrom, Write};
use std::path::Path;

use anyhow::{Context, Result, ensure};
use rust_hdf5::{H5Dataset, H5File};

use crate::build::{Column, write_array, write_strings};
use crate::{Progress, lang::tr, morton};

const BUFFER_BYTES: usize = 64 << 20;

#[derive(Default)]
struct Batch {
    points: Vec<(u32, [f64; 2])>,
    text: Vec<u8>,
}

/// Spool sorted runs by tile. Only the offsets of flushed runs remain in RAM.
pub struct TranscriptWriter {
    columns: Vec<String>,
    spool: File,
    pending: HashMap<u32, Batch>,
    bytes: usize,
    runs: BTreeMap<u32, Vec<(u64, usize, usize)>>,
}

impl TranscriptWriter {
    /// First column is the source transcript ID (or the original input row number).
    pub fn new(dir: &Path, columns: Vec<String>) -> Result<Self> {
        ensure!(columns.len() >= 2, "no transcript metadata");
        Ok(Self {
            columns,
            spool: tempfile::tempfile_in(dir)?,
            pending: HashMap::new(),
            bytes: 0,
            runs: BTreeMap::new(),
        })
    }

    pub fn push(&mut self, tile: u32, gene: u32, xy: [f64; 2], fields: &[&str]) -> Result<()> {
        ensure!(fields.len() == self.columns.len(), "wrong transcript column count");
        let batch = self.pending.entry(tile).or_default();
        batch.points.push((gene, xy));
        self.bytes += size_of::<(u32, [f64; 2])>();
        for field in fields {
            ensure!(!field.contains('\0'), "NUL in transcript metadata");
            batch.text.extend_from_slice(field.as_bytes());
            batch.text.push(0);
            self.bytes += field.len() + 1;
        }
        if self.bytes >= BUFFER_BYTES {
            self.spill()?;
        }
        Ok(())
    }

    fn spill(&mut self) -> Result<()> {
        let mut buf = Vec::new();
        let mut offset = self.spool.stream_position()?;
        for (tile, batch) in self.pending.drain() {
            buf.clear();
            self.runs
                .entry(tile)
                .or_default()
                .push((offset, batch.points.len(), batch.text.len()));
            for (gene, [x, y]) in batch.points {
                buf.extend(gene.to_le_bytes());
                buf.extend(x.to_le_bytes());
                buf.extend(y.to_le_bytes());
            }
            self.spool.write_all(&buf)?;
            self.spool.write_all(&batch.text)?;
            offset += (buf.len() + batch.text.len()) as u64;
        }
        self.bytes = 0;
        Ok(())
    }

    pub fn finish(mut self, file: &H5File, progress: &Progress) -> Result<()> {
        self.spill()?;
        file.create_group("transcripts")?;
        let mut gene = Column::<u32>::create(file, "transcripts/gene")?;
        let mut x = Column::<f64>::create(file, "transcripts/x_um")?;
        let mut y = Column::<f64>::create(file, "transcripts/y_um")?;
        let mut text = Column::<u8>::create(file, "transcripts/text")?;
        let mut buf = Vec::new();
        let mut tiles = Vec::new();
        let (mut ptr, mut byte_ptr) = (vec![0u64], vec![0u64]);
        let (mut rows, mut bytes) = (0u64, 0u64);
        let total = self.spool.stream_position()?.max(1);
        let stage = tr("写入转录本信息", "Writing transcript metadata");
        for (tile, runs) in self.runs {
            for (offset, n, len) in runs {
                progress.report(stage, (rows * 20 + bytes) as f32 / total as f32)?;
                self.spool.seek(SeekFrom::Start(offset))?;
                buf.resize(20 * n + len, 0);
                self.spool.read_exact(&mut buf)?;
                for row in buf[..20 * n].as_chunks::<20>().0 {
                    gene.push(u32::from_le_bytes(row[..4].try_into()?))?;
                    x.push(f64::from_le_bytes(row[4..12].try_into()?))?;
                    y.push(f64::from_le_bytes(row[12..].try_into()?))?;
                }
                text.extend(&buf[20 * n..])?;
                rows += n as u64;
                bytes += len as u64;
            }
            tiles.push(tile);
            ptr.push(rows);
            byte_ptr.push(bytes);
        }
        gene.finish()?;
        x.finish()?;
        y.finish()?;
        text.finish()?;
        write_array(file, "transcripts/tile", &tiles)?;
        write_array(file, "transcripts/ptr", &ptr)?;
        write_array(file, "transcripts/byte_ptr", &byte_ptr)?;
        let names: Vec<_> = self.columns.iter().map(String::as_str).collect();
        write_strings(file, "transcripts/columns", &names)?;
        progress.report(stage, 1.0)
    }
}

pub struct TranscriptIndex {
    pub columns: Vec<String>,
    tiles: Vec<u32>,
    ptr: Vec<u64>,
    byte_ptr: Vec<u64>,
    gene: H5Dataset,
    x: H5Dataset,
    y: H5Dataset,
    text: H5Dataset,
    genes: usize,
    tile_side_um: f64,
    origin_um: [f64; 2],
}

pub struct TranscriptTile {
    pub genes: Vec<u32>,
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    text: String,
    starts: Vec<usize>,
    width: usize,
    /// A small fixed spatial index used for hover queries. The 1024 x 1024
    /// transcript tile is divided into 16 x 16 bins.
    bin_ptr: [u32; 257],
    bin_order: Vec<u32>,
}

impl TranscriptTile {
    pub fn field(&self, row: usize, column: usize) -> &str {
        let i = row * self.width + column;
        &self.text[self.starts[i]..self.starts[i + 1] - 1]
    }

    pub fn bytes(&self) -> usize {
        self.text.len()
            + self.genes.len() * 20
            + self.starts.capacity() * size_of::<usize>()
            + self.bin_order.capacity() * size_of::<u32>()
            + self.bin_ptr.len() * size_of::<u32>()
    }

    /// Visit only the spatial bins that can intersect a hover radius.
    pub fn for_each_nearby(
        &self,
        origin: [f64; 2],
        side: f64,
        point: [f64; 2],
        radius: f64,
        mut visit: impl FnMut(usize),
    ) {
        const BINS: usize = 16;
        if side <= 0.0 || self.genes.is_empty() {
            return;
        }
        let at = |v: f64, base: f64| ((v - base) / side * BINS as f64).floor() as i32;
        let lo = [at(point[0] - radius, origin[0]), at(point[1] - radius, origin[1])];
        let hi = [at(point[0] + radius, origin[0]), at(point[1] + radius, origin[1])];
        let clamp = |v: i32| v.clamp(0, BINS as i32 - 1) as usize;
        let (x0, x1, y0, y1) = (clamp(lo[0]), clamp(hi[0]), clamp(lo[1]), clamp(hi[1]));
        for y in y0..=y1 {
            for x in x0..=x1 {
                let b = y * BINS + x;
                for &i in &self.bin_order[self.bin_ptr[b] as usize..self.bin_ptr[b + 1] as usize] {
                    visit(i as usize);
                }
            }
        }
    }
}

impl TranscriptIndex {
    pub(crate) fn open(file: &H5File, genes: usize, tile_side_um: f64, origin_um: [f64; 2]) -> Result<Self> {
        let ds = |name: &str| file.dataset(&format!("transcripts/{name}"));
        let columns = ds("columns")?.read_strings()?;
        let tiles = ds("tile")?.read_raw::<u32>()?;
        let ptr = ds("ptr")?.read_raw::<u64>()?;
        let byte_ptr = ds("byte_ptr")?.read_raw::<u64>()?;
        ensure!(
            columns.len() >= 2 && tiles.windows(2).all(|w| w[0] < w[1]),
            "invalid transcript index"
        );
        for p in [&ptr, &byte_ptr] {
            ensure!(
                p.len() == tiles.len() + 1 && p[0] == 0 && p.windows(2).all(|w| w[0] < w[1]),
                "invalid transcript offsets"
            );
        }
        let (gene, x, y, text) = (ds("gene")?, ds("x_um")?, ds("y_um")?, ds("text")?);
        for col in [&gene, &x, &y] {
            ensure!(col.shape()? == [ptr[tiles.len()]], "invalid transcript column length");
        }
        ensure!(
            text.shape()? == [byte_ptr[tiles.len()]],
            "invalid transcript text length"
        );
        ensure!(
            tile_side_um.is_finite() && tile_side_um > 0.0,
            "invalid transcript tile size"
        );
        Ok(Self {
            columns,
            tiles,
            ptr,
            byte_ptr,
            gene,
            x,
            y,
            text,
            genes,
            tile_side_um,
            origin_um,
        })
    }

    pub fn count(&self) -> u64 {
        self.ptr[self.tiles.len()]
    }

    pub fn tile(&self, tx: u32, ty: u32) -> Result<Option<TranscriptTile>> {
        ensure!(tx <= 65535 && ty <= 65535, "transcript tile out of bounds");
        let Ok(i) = self.tiles.binary_search(&morton::encode(tx, ty)) else {
            return Ok(None);
        };
        let start = self.ptr[i];
        let n = self.ptr[i + 1] - start;
        let byte = self.byte_ptr[i];
        let len = self.byte_ptr[i + 1] - byte;
        let text = String::from_utf8(self.text.read_slice::<u8>(&[byte], &[len])?)?;
        let mut starts = vec![0];
        starts.extend(text.match_indices('\0').map(|(i, _)| i + 1));
        let width = self.columns.len();
        let fields = usize::try_from(n)?
            .checked_mul(width)
            .context("transcript tile too large")?;
        ensure!(
            starts.len() - 1 == fields && starts.last() == Some(&text.len()),
            "invalid transcript fields"
        );
        let genes = self.gene.read_slice::<u32>(&[start], &[n])?;
        let x = self.x.read_slice(&[start], &[n])?;
        let y = self.y.read_slice(&[start], &[n])?;
        ensure!(
            genes.iter().all(|&g| (g as usize) < self.genes),
            "invalid transcript gene"
        );
        const BINS: usize = 16;
        let mut counts = [0u32; BINS * BINS];
        let side = self.tile_side_um;
        let origin = [
            self.origin_um[0] + tx as f64 * side,
            self.origin_um[1] + ty as f64 * side,
        ];
        let bin = |v: f64, axis: usize| {
            (((v - origin[axis]) / side * BINS as f64).floor() as i32).clamp(0, BINS as i32 - 1) as usize
        };
        for (&x, &y) in x.iter().zip(&y) {
            counts[bin(x, 0) + BINS * bin(y, 1)] += 1;
        }
        let mut bin_ptr = [0u32; BINS * BINS + 1];
        for i in 0..counts.len() {
            bin_ptr[i + 1] = bin_ptr[i] + counts[i];
        }
        let mut cursor = bin_ptr[..counts.len()].to_vec();
        let mut bin_order = vec![0u32; n as usize];
        for (i, (&x, &y)) in x.iter().zip(&y).enumerate() {
            let b = bin(x, 0) + BINS * bin(y, 1);
            bin_order[cursor[b] as usize] = i as u32;
            cursor[b] += 1;
        }
        Ok(Some(TranscriptTile {
            genes,
            x,
            y,
            text,
            starts,
            width,
            bin_ptr,
            bin_order,
        }))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn interleaved_spills_keep_text_aligned_by_tile() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let file = H5File::create(dir.path().join("transcripts.h5"))?;
        let mut w = TranscriptWriter::new(dir.path(), vec!["transcript_id".into(), "cell_id".into()])?;
        w.push(1, 0, [110., 1.], &["a", "one"])?;
        w.push(0, 1, [1., 2.], &["b", "two"])?;
        w.spill()?;
        w.push(1, 1, [113., 3.], &["c", ""])?;
        w.finish(&file, &Progress::none())?;
        let index = TranscriptIndex::open(&file, 2, 102.4, [0.0, 0.0])?;
        let tile = index.tile(1, 0)?.unwrap();
        assert_eq!(tile.genes, [0, 1]);
        assert_eq!(tile.x, [110., 113.]);
        assert_eq!((tile.field(0, 0), tile.field(1, 0), tile.field(1, 1)), ("a", "c", ""));
        assert_eq!(index.tile(0, 0)?.unwrap().field(0, 1), "two");
        Ok(())
    }

    #[test]
    fn spatial_index_visits_only_bins_near_hover_point() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let file = H5File::create(dir.path().join("transcripts.h5"))?;
        let mut w = TranscriptWriter::new(dir.path(), vec!["transcript_id".into(), "cell_id".into()])?;
        w.push(0, 0, [1., 1.], &["a", "one"])?;
        w.push(0, 1, [50., 50.], &["b", "two"])?;
        w.push(0, 2, [95., 95.], &["c", "three"])?;
        w.finish(&file, &Progress::none())?;

        let tile = TranscriptIndex::open(&file, 3, 100., [0.0, 0.0])?.tile(0, 0)?.unwrap();
        let mut seen = Vec::new();
        tile.for_each_nearby([0.0, 0.0], 100.0, [1.0, 1.0], 5.0, |i| seen.push(i));
        assert_eq!(seen, [0]);
        seen.clear();
        tile.for_each_nearby([0.0, 0.0], 100.0, [95.0, 95.0], 5.0, |i| seen.push(i));
        assert_eq!(seen, [2]);
        Ok(())
    }
}
