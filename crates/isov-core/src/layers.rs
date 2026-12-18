//! 图像和细胞边界。两者都可以在表达写完之后追加，互不影响。

use anyhow::{Result, ensure};
use rust_hdf5::H5File;

use crate::build::{write_array, write_strings};
use crate::pyramid::{PyramidSpec, PyramidWriter, Reduce, Sample};
use crate::{Affine, lang::tr, morton};

pub const IMAGE_CHUNK: usize = 512;

fn ensure_group(file: &H5File, parent: &str, name: &str) -> Result<()> {
    ensure!(
        !name.is_empty() && !name.contains(['/', '\0']) && name != "." && name != "..",
        "{}: {name:?}",
        tr("图层名称无效", "invalid layer name")
    );
    let root = file.root_group();
    if !root.group_names()?.iter().any(|g| g == parent) {
        file.create_group(parent)?;
    }
    let group = root.group(parent)?;
    ensure!(
        !group.group_names()?.iter().any(|g| g == name),
        "{}: {name}",
        tr("已经有同名图层", "a layer with this name already exists")
    );
    group.create_group(name)?;
    Ok(())
}

/// 新建图像图层，返回按行写入的金字塔。`channels` 为 1 或 3。
/// 写完像素后还要调用 [`set_image_window`]。
pub fn create_image<T: Sample>(
    file: &H5File,
    name: &str,
    size: [usize; 2],
    channels: usize,
    transform: Affine,
) -> Result<PyramidWriter<T>> {
    ensure!(channels == 1 || channels == 3, "channels must be 1 or 3");
    ensure!(transform.inverse().is_some(), "{}", tr("图像变换不可逆", "the image transform is not invertible"));
    ensure_group(file, "images", name)?;
    let path = format!("images/{name}");
    let writer = PyramidWriter::create(
        file,
        PyramidSpec {
            group: &path,
            first_level: 0,
            width: size[0],
            height: size[1],
            channels,
            chunk: IMAGE_CHUNK,
            reduce: Reduce::Mean,
        },
    )?;
    let group = file.root_group().group(&path)?;
    group.set_attr_array_numeric("transform", &transform.0)?;
    group.set_attr_numeric("width", &(size[0] as u32))?;
    group.set_attr_numeric("height", &(size[1] as u32))?;
    group.set_attr_numeric("n_levels", &(writer.n_levels() as u32))?;
    Ok(writer)
}

/// 显示时映射到黑和白的强度，不改变存储的像素。
pub fn set_image_window(file: &H5File, name: &str, window: [f64; 2]) -> Result<()> {
    file.root_group().group(&format!("images/{name}"))?.set_attr_array_numeric("window", &window)?;
    Ok(())
}

/// 记录全分辨率图像像素到微米的默认变换，供之后追加图层时使用。
pub fn set_pixel_transform(file: &H5File, transform: Affine) -> Result<()> {
    file.set_attr_array_numeric("pixel_transform", &transform.0)?;
    Ok(())
}

/// 记录一套细胞边界来自哪个文件。图层名由用户起，不一定看得出来源。
pub fn set_segmentation_source(file: &H5File, name: &str, source: &str) -> Result<()> {
    file.root_group().group(&format!("segmentations/{name}"))?.set_attr_string("source", source)?;
    Ok(())
}

/// 一个细胞的边界，微米坐标。
#[derive(Clone, Debug, PartialEq)]
pub struct Polygon {
    pub id: String,
    pub points: Vec<[f32; 2]>,
}

/// 收集细胞边界并按空间顺序写入。
pub struct SegmentationWriter {
    tile_um: f64,
    ids: Vec<String>,
    tiles: Vec<[i32; 2]>,
    ptr: Vec<u64>,
    vertices: Vec<[f32; 2]>,
    max_radius: f64,
    areas: Vec<f32>,
    skipped: usize,
}

impl Default for SegmentationWriter {
    fn default() -> Self {
        Self::new()
    }
}

impl SegmentationWriter {
    pub fn new() -> Self {
        Self {
            tile_um: 64.0,
            ids: Vec::new(),
            tiles: Vec::new(),
            ptr: vec![0],
            vertices: Vec::new(),
            max_radius: 0.0,
            areas: Vec::new(),
            skipped: 0,
        }
    }

    /// 少于三个顶点或中心落在坐标系之外的轮廓不构成细胞，跳过并计数。
    pub fn push(&mut self, cell: Polygon) {
        let mut pts = cell.points;
        pts.dedup();
        if pts.len() > 1 && pts.first() == pts.last() {
            pts.pop();
        }
        if pts.len() < 3 || pts.iter().flatten().any(|v| !v.is_finite()) {
            self.skipped += 1;
            return;
        }
        let (mut lo, mut hi) = ([f32::MAX; 2], [f32::MIN; 2]);
        for p in &pts {
            for k in 0..2 {
                lo[k] = lo[k].min(p[k]);
                hi[k] = hi[k].max(p[k]);
            }
        }
        let center = [(lo[0] + hi[0]) as f64 / 2.0, (lo[1] + hi[1]) as f64 / 2.0];
        let tile = center.map(|c| (c / self.tile_um).floor());
        if tile.iter().any(|t| !(-65535.0..=65535.0).contains(t)) {
            self.skipped += 1;
            return;
        }
        let half = (hi[0] - lo[0]).max(hi[1] - lo[1]) as f64 / 2.0;
        self.max_radius = self.max_radius.max(half);
        self.areas.push(area(&pts) as f32);
        self.tiles.push(tile.map(|v| v as i32));
        self.ids.push(cell.id);
        self.vertices.extend_from_slice(&pts);
        self.ptr.push(self.vertices.len() as u64);
    }

    pub fn len(&self) -> usize {
        self.ids.len()
    }

    pub fn is_empty(&self) -> bool {
        self.ids.is_empty()
    }

    /// 因轮廓无效而跳过的细胞数。
    pub fn skipped(&self) -> usize {
        self.skipped
    }

    pub fn write(mut self, file: &H5File, name: &str) -> Result<()> {
        ensure!(!self.is_empty(), "{}", tr("没有读到任何细胞边界", "no cell boundaries found"));
        ensure_group(file, "segmentations", name)?;
        // 只平移索引，不改变顶点和表达的世界坐标。非负坐标保持旧版布局。
        let min = [0, 1].map(|k| self.tiles.iter().map(|t| t[k]).min().unwrap_or(0).min(0));
        let mut keys = Vec::with_capacity(self.len());
        for [x, y] in self.tiles.drain(..) {
            let (x, y) = ((x - min[0]) as u32, (y - min[1]) as u32);
            ensure!(x <= 65535 && y <= 65535, "segmentation exceeds the 16-bit tile grid");
            keys.push(morton::encode(x, y));
        }
        let mut order: Vec<u32> = (0..self.len() as u32).collect();
        order.sort_by_key(|&i| keys[i as usize]);

        let mut ptr = vec![0u64];
        let mut vertices: Vec<f32> = Vec::with_capacity(self.vertices.len() * 2);
        for &i in &order {
            let range = self.ptr[i as usize] as usize..self.ptr[i as usize + 1] as usize;
            vertices.extend(self.vertices[range].iter().flatten());
            ptr.push(vertices.len() as u64 / 2);
        }
        let ids: Vec<&str> = order.iter().map(|&i| self.ids[i as usize].as_str()).collect();
        let tiles: Vec<u32> = order.iter().map(|&i| keys[i as usize]).collect();

        let base = format!("segmentations/{name}");
        write_strings(file, &format!("{base}/cell_id"), &ids)?;
        write_array(file, &format!("{base}/tile"), &tiles)?;
        write_array(file, &format!("{base}/vertex_ptr"), &ptr)?;
        let n = vertices.len() as u64 / 2;
        file.new_dataset::<f32>()
            .shape([n, 2])
            .chunk(&[n.clamp(1, 16_384), 2])
            .shuffle_deflate(4)
            .create(&format!("{base}/vertices"))?
            .write_raw(&vertices)?;

        let mid = self.areas.len() / 2;
        let median_area = *self.areas.select_nth_unstable_by(mid, f32::total_cmp).1 as f64;
        let group = file.root_group().group(&base)?;
        group.set_attr_numeric("n_cells", &(ids.len() as u64))?;
        group.set_attr_numeric("tile_um", &self.tile_um)?;
        if min != [0, 0] {
            group.set_attr_array_numeric("tile_origin_um", &min.map(|v| v as f64 * self.tile_um))?;
        }
        group.set_attr_numeric("max_radius_um", &self.max_radius)?;
        group.set_attr_numeric("median_diameter_um", &(2.0 * (median_area / std::f64::consts::PI).sqrt()))?;
        Ok(())
    }
}

fn area(pts: &[[f32; 2]]) -> f64 {
    let mut sum = 0.0;
    for (i, a) in pts.iter().enumerate() {
        let b = pts[(i + 1) % pts.len()];
        sum += a[0] as f64 * b[1] as f64 - b[0] as f64 * a[1] as f64;
    }
    sum.abs() / 2.0
}
