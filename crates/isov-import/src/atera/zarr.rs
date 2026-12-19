//! The subset of Zarr v2 used by Atera v6. Read only named entries, never
//! extract archive paths. Each array retains just one band of rows.

use std::fs::File;
use std::io::Read;
use std::path::Path;

use anyhow::{Context, Result, ensure};
use blosc_decode::{DecodeLimits, decompress_with};
use half::f16;
use serde::{Deserialize, de::DeserializeOwned};
use zip::ZipArchive;

pub(super) struct Store(ZipArchive<File>);

impl Store {
    pub fn open(path: &Path) -> Result<Self> {
        Ok(Self(ZipArchive::new(File::open(path)?)?))
    }

    fn entry(&mut self, key: &str) -> Result<Vec<u8>> {
        let mut file = self
            .0
            .by_name(key)
            .with_context(|| format!("missing Atera entry {key}"))?;
        let size = file.size();
        ensure!(
            size <= 32 << 20 && file.compressed_size() == size,
            "invalid Atera entry {key}"
        );
        let mut data = Vec::with_capacity(size as usize);
        file.read_to_end(&mut data)?;
        ensure!(data.len() == size as usize, "truncated Atera entry {key}");
        Ok(data)
    }

    pub fn json<T: DeserializeOwned>(&mut self, key: &str) -> Result<T> {
        serde_json::from_slice(&self.entry(key)?).with_context(|| format!("invalid Atera {key}"))
    }
}

#[derive(Deserialize)]
struct Spec {
    zarr_format: u8,
    shape: Vec<usize>,
    chunks: Vec<usize>,
    dtype: String,
    order: String,
    compressor: serde_json::Value,
    filters: Option<serde_json::Value>,
    dimension_separator: Option<String>,
}

pub(super) trait Scalar: Copy + Default {
    const DTYPE: &'static str;
    fn read(bytes: &[u8]) -> Self;
}

macro_rules! scalar {
    ($ty:ty, $dtype:literal) => {
        impl Scalar for $ty {
            const DTYPE: &'static str = $dtype;
            fn read(bytes: &[u8]) -> Self {
                Self::from_le_bytes(bytes.try_into().unwrap())
            }
        }
    };
}
scalar!(f16, "<f2");
scalar!(f32, "<f4");
scalar!(u32, "<u4");
scalar!(i32, "<i4");
scalar!(u8, "|u1");

pub(super) struct Array<T> {
    key: String,
    pub rows: usize,
    pub cols: usize,
    chunk: [usize; 2],
    vector: bool,
    fortran: bool,
    band: Option<usize>,
    values: Vec<T>,
}

impl<T: Scalar> Array<T> {
    pub fn open(store: &mut Store, key: &str) -> Result<Self> {
        let spec: Spec = store.json(&format!("{key}/.zarray"))?;
        let dim = spec.shape.len();
        ensure!(
            spec.zarr_format == 2
                && matches!(dim, 1 | 2)
                && spec.chunks.len() == dim
                && spec.compressor["id"] == "blosc"
                && spec.filters.is_none()
                && spec.dimension_separator.as_deref().unwrap_or(".") == "."
                && matches!(spec.order.as_str(), "C" | "F")
                && (spec.dtype == T::DTYPE || (T::DTYPE == "|u1" && spec.dtype == "|b1")),
            "unsupported Atera encoding for {key}"
        );
        let rows = spec.shape[0];
        let cols = spec.shape.get(1).copied().unwrap_or(1);
        let chunk = [spec.chunks[0], spec.chunks.get(1).copied().unwrap_or(1)];
        ensure!(
            cols > 0
                && chunk[0] > 0
                && chunk[1] > 0
                && chunk[0]
                    .checked_mul(cols.max(chunk[1]))
                    .is_some_and(|n| n <= (32 << 20) / size_of::<T>()),
            "invalid Atera dimensions for {key}"
        );
        Ok(Self {
            key: key.into(),
            rows,
            cols,
            chunk,
            vector: dim == 1,
            fortran: spec.order == "F",
            band: None,
            values: Vec::new(),
        })
    }

    pub fn checked(store: &mut Store, key: &str, rows: usize, cols: usize) -> Result<Self> {
        let a = Self::open(store, key)?;
        ensure!(
            (a.rows, a.cols) == (rows, cols),
            "inconsistent Atera dimensions for {key}"
        );
        Ok(a)
    }

    pub fn row(&mut self, store: &mut Store, i: usize) -> Result<&[T]> {
        ensure!(i < self.rows, "row outside {}", self.key);
        let [h, w] = self.chunk;
        let band = i / h;
        if self.band != Some(band) {
            self.values.resize(h * self.cols, T::default());
            for block in 0..self.cols.div_ceil(w) {
                let mut key = format!("{}/{band}", self.key);
                if !self.vector {
                    key.push_str(&format!(".{block}"));
                }
                let bytes = h * w * size_of::<T>();
                let data = decompress_with(&store.entry(&key)?, DecodeLimits::new(bytes))
                    .with_context(|| format!("cannot decode {key}"))?;
                ensure!(data.len() == bytes, "wrong chunk length for {key}");
                // The last row and column chunks are padded to the declared size.
                for col in 0..w.min(self.cols - block * w) {
                    for row in 0..h {
                        let idx = if self.fortran { col * h + row } else { row * w + col };
                        let start = idx * size_of::<T>();
                        self.values[row * self.cols + block * w + col] = T::read(&data[start..start + size_of::<T>()]);
                    }
                }
            }
            self.band = Some(band);
        }
        let start = (i % h) * self.cols;
        Ok(&self.values[start..start + self.cols])
    }
}
