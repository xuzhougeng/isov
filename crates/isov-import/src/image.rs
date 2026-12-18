//! 染色图。TIFF 按行带流式读取；PNG/JPEG 体积小，整张解码。

use std::fs::File;
use std::io::{BufReader, Read, Seek, SeekFrom};
use std::path::Path;

use anyhow::{Context, Result, bail, ensure};
use rust_hdf5::H5File;
use isov_core::lang::tr;
use isov_core::{Affine, Problem, Progress, create_image, pyramid::PyramidWriter, set_image_window};
use tiff::ColorType;
use tiff::decoder::{ChunkType, Decoder, DecodingResult, Limits};
use tiff::tags::Tag;

#[derive(Debug)]
pub enum Pixels {
    U8(Vec<u8>),
    U16(Vec<u16>),
    U32(Vec<u32>),
}

/// 自上而下逐带读取的图像。
pub struct Rows {
    pub width: usize,
    pub height: usize,
    /// 1 或 3，透明通道已去掉。
    pub channels: usize,
    source: Source,
}

enum Source {
    Tiff { dec: Box<Decoder<BufReader<File>>>, jp2: Option<Jpeg2000>, stored: usize, chunk_h: usize, next: usize },
    Whole(Option<Pixels>),
}

/// Xenium OME-TIFF 每块单独压缩。按块读原始码流，保留灰度分量的原始精度。
struct Jpeg2000 {
    offsets: Vec<u64>,
    sizes: Vec<u64>,
    bits: u8,
}

impl Jpeg2000 {
    fn open(dec: &mut Decoder<BufReader<File>>, color: ColorType) -> Result<Option<Self>> {
        if dec.find_tag_unsigned::<u16>(Tag::Compression)? != Some(34712) {
            return Ok(None);
        }
        let ColorType::Gray(bits @ (8 | 16)) = color else {
            bail!("JPEG 2000 TIFF: expected 8/16-bit grayscale");
        };
        let (offsets, sizes) = match dec.get_chunk_type() {
            ChunkType::Tile => (Tag::TileOffsets, Tag::TileByteCounts),
            ChunkType::Strip => (Tag::StripOffsets, Tag::StripByteCounts),
        };
        Ok(Some(Self { offsets: dec.get_tag_u64_vec(offsets)?, sizes: dec.get_tag_u64_vec(sizes)?, bits }))
    }

    fn read(&self, dec: &mut Decoder<BufReader<File>>, index: u32) -> Result<DecodingResult> {
        use hayro_jpeg2000::{DecodeSettings, DecoderContext, Image};

        let pos = *self.offsets.get(index as usize).context("missing JPEG 2000 offset")?;
        let len = *self.sizes.get(index as usize).context("missing JPEG 2000 length")?;
        let (cw, ch) = dec.chunk_dimensions();
        let (w, h) = dec.chunk_data_dimensions(index);
        let reader = dec.inner();
        let file_len = reader.get_ref().metadata()?.len();
        ensure!(pos.checked_add(len).is_some_and(|end| end <= file_len), "truncated JPEG 2000 chunk");
        ensure!(len <= 256 << 20, "JPEG 2000 chunk too large");
        reader.seek(SeekFrom::Start(pos))?;
        let mut bytes = vec![0; len as usize];
        reader.read_exact(&mut bytes)?;
        let img = Image::new(&bytes, &DecodeSettings::default())?;
        // 最后一块通常仍是完整瓦片，裁掉右侧与下方填充，不得改变行跨度。
        ensure!(
            (w..=cw).contains(&img.width()) && (h..=ch).contains(&img.height()) && img.original_bit_depth() == self.bits,
            "JPEG 2000 dimensions or bit depth disagree with TIFF"
        );
        let mut ctx = DecoderContext::default();
        let decoded = img.decode(&mut ctx)?;
        let [gray] = decoded.components() else { bail!("expected one JPEG 2000 component") };
        let stride = img.width() as usize;
        ensure!(gray.samples().len() == stride * img.height() as usize, "invalid JPEG 2000 sample count");
        let pixels = gray.samples().chunks_exact(stride).take(h as usize).flat_map(|row| &row[..w as usize]);
        Ok(if self.bits == 16 {
            DecodingResult::U16(pixels.map(|v| v.round() as u16).collect())
        } else {
            DecodingResult::U8(pixels.map(|v| v.round() as u8).collect())
        })
    }
}

impl Rows {
    pub fn open(path: &Path) -> Result<Self> {
        let name = crate::lower_name(path);
        if name.ends_with(".tif") || name.ends_with(".tiff") {
            return Self::open_tiff(path);
        }
        let img = image::ImageReader::open(path)?.with_guessed_format()?;
        let mut img = img;
        img.no_limits();
        let img = img.decode().map_err(|e| {
            Problem::new(
                "unsupported_image",
                format!("{}: {e}", tr("无法读取图像", "cannot read the image")),
                tr("支持 TIFF、PNG、JPEG、BMP", "supported: TIFF, PNG, JPEG, BMP"),
            )
        })?;
        let (width, height) = (img.width() as usize, img.height() as usize);
        let (channels, data) = match img {
            image::DynamicImage::ImageLuma8(i) => (1, Pixels::U8(i.into_raw())),
            image::DynamicImage::ImageLuma16(i) => (1, Pixels::U16(i.into_raw())),
            image::DynamicImage::ImageLumaA8(_) => (1, Pixels::U8(img.to_luma8().into_raw())),
            image::DynamicImage::ImageLumaA16(_) => (1, Pixels::U16(img.to_luma16().into_raw())),
            other => (3, Pixels::U8(other.into_rgb8().into_raw())),
        };
        Ok(Self { width, height, channels, source: Source::Whole(Some(data)) })
    }

    fn open_tiff(path: &Path) -> Result<Self> {
        let mut dec = Decoder::new(BufReader::with_capacity(1 << 20, File::open(path)?))?.with_limits(Limits::unlimited());
        let (w, h) = dec.dimensions()?;
        let color = dec.colortype()?;
        let stored = match color {
            ColorType::Gray(8 | 16 | 32) => 1,
            ColorType::RGB(8) | ColorType::YCbCr(8) => 3,
            ColorType::RGBA(8) => 4,
            other => bail!(Problem::new(
                "unsupported_image",
                format!("{}: {other:?}", tr("不支持的 TIFF 像素类型", "unsupported TIFF pixel type")),
                tr("请导出为 8/16 位灰度或 8 位 RGB 的 TIFF", "export it as 8/16-bit gray or 8-bit RGB TIFF"),
            )),
        };
        let chunk_h = dec.chunk_dimensions().1 as usize;
        let jp2 = Jpeg2000::open(&mut dec, color)?;
        Ok(Self {
            width: w as usize,
            height: h as usize,
            channels: stored.min(3),
            source: Source::Tiff { dec: Box::new(dec), jp2, stored, chunk_h, next: 0 },
        })
    }

    /// 下一带完整的行。
    pub fn next(&mut self) -> Result<Option<Pixels>> {
        let (w, h, ch) = (self.width, self.height, self.channels);
        let Source::Tiff { dec, jp2, stored, chunk_h, next } = &mut self.source else {
            let Source::Whole(p) = &mut self.source else { unreachable!() };
            return Ok(p.take());
        };
        if *next * *chunk_h >= h {
            return Ok(None);
        }
        let cw = dec.chunk_dimensions().0 as usize;
        let across = w.div_ceil(cw);
        let rows = (*chunk_h).min(h - *next * *chunk_h);
        let mut band: Option<Pixels> = None;
        for i in 0..across {
            let index = (*next * across + i) as u32;
            let (dw, dh) = dec.chunk_data_dimensions(index);
            let (dw, dh) = (dw as usize, dh as usize);
            let data = match jp2 {
                Some(jp2) => jp2.read(dec, index),
                None => dec.read_chunk(index).map_err(Into::into),
            }.with_context(|| format!("{} #{index}", tr("解码 TIFF 块失败", "cannot decode TIFF chunk")))?;
            macro_rules! place {
                ($v:expr, $kind:ident) => {{
                    let band = band.get_or_insert_with(|| Pixels::$kind(vec![0; rows * w * ch]));
                    let Pixels::$kind(out) = band else { bail!("mixed pixel types") };
                    ensure!($v.len() >= dw * dh * *stored, "short TIFF chunk");
                    for y in 0..dh.min(rows) {
                        let src = &$v[y * dw * *stored..][..dw * *stored];
                        let dst = &mut out[(y * w + i * cw) * ch..][..dw * ch];
                        if *stored == ch {
                            dst.copy_from_slice(src);
                        } else {
                            for (d, s) in dst.chunks_exact_mut(ch).zip(src.chunks_exact(*stored)) {
                                d.copy_from_slice(&s[..ch]);
                            }
                        }
                    }
                }};
            }
            match data {
                DecodingResult::U8(v) => place!(v, U8),
                DecodingResult::U16(v) => place!(v, U16),
                DecodingResult::U32(v) => place!(v, U32),
                _ => bail!(tr("不支持这种 TIFF 像素类型，请另存为 8 或 16 位整数", "unsupported TIFF sample format; save it as 8- or 16-bit integers")),
            }
        }
        *next += 1;
        Ok(band)
    }
}

/// 累积直方图求分位数，忽略纯 0 背景，否则大片空白会把对比度拉歪。
fn window(hist: &[u64]) -> [f64; 2] {
    let total: u64 = hist[1..].iter().sum();
    let at = |q: f64| {
        let mut seen = 0;
        for (v, n) in hist.iter().enumerate().skip(1) {
            seen += n;
            if seen as f64 >= q * total as f64 {
                return v as f64;
            }
        }
        (hist.len() - 1) as f64
    };
    if total == 0 {
        return [0.0, 255.0];
    }
    let (lo, hi) = (at(0.01), at(0.998));
    if hi > lo { [lo, hi] } else { [0.0, hi] }
}

pub fn import(file: &H5File, path: &Path, name: &str, transform: Affine, progress: &Progress) -> Result<()> {
    let mut rows = Rows::open(path)?;
    let size = [rows.width, rows.height];
    let ch = rows.channels;
    let stage = tr("处理图像", "Processing the image");
    let mut hist = vec![0u64; 65_536];
    let mut done = 0;

    enum Out {
        U8(PyramidWriter<u8>),
        U16(PyramidWriter<u16>),
    }
    let mut out: Option<Out> = None;
    while let Some(band) = rows.next()? {
        progress.report(stage, done as f32 / rows.height as f32)?;
        match band {
            Pixels::U8(v) => {
                done += v.len() / (rows.width * ch);
                if ch == 1 {
                    v.iter().for_each(|&p| hist[p as usize] += 1);
                }
                if out.is_none() {
                    out = Some(Out::U8(create_image(file, name, size, ch, transform)?));
                }
                let Some(Out::U8(w)) = &mut out else { bail!("mixed pixel types") };
                w.push_rows(&v)?;
            }
            Pixels::U16(v) => {
                done += v.len() / (rows.width * ch);
                v.iter().for_each(|&p| hist[p as usize] += 1);
                if out.is_none() {
                    out = Some(Out::U16(create_image(file, name, size, ch, transform)?));
                }
                let Some(Out::U16(w)) = &mut out else { bail!("mixed pixel types") };
                w.push_rows(&v)?;
            }
            Pixels::U32(_) => bail!(Problem::new(
                "unsupported_image",
                tr("32 位图像不是染色图", "a 32-bit image is not a stain image"),
                tr("如果这是分割 mask，请作为细胞边界导入", "if this is a segmentation mask, add it as cells instead"),
            )),
        }
    }
    match out.context("empty image")? {
        Out::U8(w) => w.finish()?,
        Out::U16(w) => w.finish()?,
    }
    set_image_window(file, name, if ch == 3 { [0.0, 255.0] } else { window(&hist) })
}
