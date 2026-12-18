//! 按行流式写入的多分辨率栅格。内存只与宽度有关，与图像总大小无关。

use anyhow::{Result, ensure};
use rayon::prelude::*;
use rust_hdf5::{H5Dataset, H5File, H5Type};

pub trait Sample: H5Type + Default + Send + Sync {
    fn to_u64(self) -> u64;
    fn from_u64(v: u64) -> Self;
}

macro_rules! sample {
    ($($t:ty),*) => {$(impl Sample for $t {
        fn to_u64(self) -> u64 { self as u64 }
        fn from_u64(v: u64) -> Self { v.min(<$t>::MAX as u64) as $t }
    })*};
}
sample!(u8, u16, u32);

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Reduce {
    /// 计数：缩小后是覆盖区域的总和。
    Sum,
    /// 图像强度：缩小后是平均值。
    Mean,
}

struct Level<T> {
    ds: H5Dataset,
    width: usize,
    height: usize,
    written: usize,
    /// 还没凑满一行 chunk 的数据。
    buf: Vec<T>,
    /// 等待与下一行合并的单行。
    odd: Option<Vec<T>>,
}

pub struct PyramidWriter<T> {
    levels: Vec<Level<T>>,
    channels: usize,
    chunk: usize,
    reduce: Reduce,
}

pub struct PyramidSpec<'a> {
    pub group: &'a str,
    pub first_level: u32,
    pub width: usize,
    pub height: usize,
    pub channels: usize,
    pub chunk: usize,
    pub reduce: Reduce,
}

impl<T: Sample> PyramidWriter<T> {
    pub fn create(file: &H5File, spec: PyramidSpec) -> Result<Self> {
        ensure!(spec.width > 0 && spec.height > 0, "empty raster");
        let (mut w, mut h) = (spec.width, spec.height);
        let mut levels = Vec::new();
        loop {
            let name = format!("{}/level_{}", spec.group, spec.first_level as usize + levels.len());
            let (mut shape, mut chunk) = (vec![h as u64, w as u64], vec![spec.chunk.min(h) as u64, spec.chunk.min(w) as u64]);
            if spec.channels > 1 {
                shape.push(spec.channels as u64);
                chunk.push(spec.channels as u64);
            }
            let ds = file.new_dataset::<T>().shape(&shape).chunk(&chunk).shuffle_deflate(4).create(&name)?;
            levels.push(Level { ds, width: w, height: h, written: 0, buf: Vec::new(), odd: None });
            if w.max(h) <= spec.chunk {
                break;
            }
            (w, h) = (w.div_ceil(2), h.div_ceil(2));
        }
        Ok(Self { levels, channels: spec.channels, chunk: spec.chunk, reduce: spec.reduce })
    }

    pub fn n_levels(&self) -> usize {
        self.levels.len()
    }

    /// 追加若干完整的行，自上而下。
    pub fn push_rows(&mut self, rows: &[T]) -> Result<()> {
        self.push(0, rows)
    }

    fn push(&mut self, at: usize, rows: &[T]) -> Result<()> {
        let stride = self.levels[at].width * self.channels;
        ensure!(rows.len().is_multiple_of(stride), "partial row");
        // 分段处理，避免一次传入整张图时缓冲区翻倍。
        for part in rows.chunks(stride * self.chunk) {
            self.levels[at].buf.extend_from_slice(part);
            self.drain(at, false)?;
            if at + 1 < self.levels.len() {
                let mut pending = self.levels[at].odd.take().unwrap_or_default();
                pending.extend_from_slice(part);
                let n = pending.len() / stride;
                if n % 2 == 1 {
                    self.levels[at].odd = Some(pending.split_off((n - 1) * stride));
                }
                if !pending.is_empty() {
                    let half = self.halve(&pending, stride);
                    self.push(at + 1, &half)?;
                }
            }
        }
        Ok(())
    }

    /// 把成对的行缩小一半。`rows` 只有一行时按单行处理。
    fn halve(&self, rows: &[T], stride: usize) -> Vec<T> {
        let ch = self.channels;
        let out_w = (stride / ch).div_ceil(2);
        let n_rows = rows.len() / stride;
        let mut out = vec![T::default(); out_w * ch * n_rows.div_ceil(2)];
        out.par_chunks_mut(out_w * ch).enumerate().for_each(|(y, line)| {
            let a = &rows[2 * y * stride..(2 * y + 1) * stride];
            let b = rows.get((2 * y + 1) * stride..(2 * y + 2) * stride);
            for x in 0..out_w {
                for c in 0..ch {
                    let (i, j) = (2 * x * ch + c, (2 * x + 1) * ch + c);
                    let (mut sum, mut n) = (a[i].to_u64(), 1);
                    for v in [a.get(j), b.map(|b| &b[i]), b.and_then(|b| b.get(j))].into_iter().flatten() {
                        sum += v.to_u64();
                        n += 1;
                    }
                    line[x * ch + c] = T::from_u64(match self.reduce {
                        Reduce::Sum => sum,
                        Reduce::Mean => (sum + n / 2) / n,
                    });
                }
            }
        });
        out
    }

    fn drain(&mut self, at: usize, last: bool) -> Result<()> {
        let (ch, chunk) = (self.channels, self.chunk);
        let lv = &mut self.levels[at];
        let stride = lv.width * ch;
        loop {
            let have = lv.buf.len() / stride;
            let n = if have >= chunk { chunk } else if last { have } else { 0 };
            if n == 0 {
                return Ok(());
            }
            ensure!(lv.written + n <= lv.height, "more rows than declared");
            let (mut start, mut count) = (vec![lv.written as u64, 0], vec![n as u64, lv.width as u64]);
            if ch > 1 {
                start.push(0);
                count.push(ch as u64);
            }
            lv.ds.write_slice(&start, &count, &lv.buf[..n * stride])?;
            lv.buf.drain(..n * stride);
            lv.written += n;
        }
    }

    pub fn finish(mut self) -> Result<()> {
        for at in 0..self.levels.len() {
            self.drain(at, true)?;
            if let Some(odd) = self.levels[at].odd.take() {
                let half = self.halve(&odd, odd.len());
                self.push(at + 1, &half)?;
            }
            let lv = &self.levels[at];
            ensure!(lv.written == lv.height, "raster has {} of {} rows", lv.written, lv.height);
            lv.ds.flush()?;
        }
        Ok(())
    }
}
