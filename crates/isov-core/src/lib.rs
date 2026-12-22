//! iSOV 格式的读写。格式定义见 `docs/FORMAT.md`。
//!
//! 这里不包含任何平台相关的逻辑：平台差异在 `isov-import` 里解决。

pub mod build;
pub mod display;
pub mod lang;
pub mod layers;
pub mod markers;
pub mod metadata;
pub mod morton;
pub mod provenance;
pub mod pyramid;
pub mod read;
pub mod transcripts;
pub mod validate;
pub mod view;

use std::sync::Arc;

pub use build::Builder;
pub use layers::{Polygon, SegmentationWriter, create_image, set_image_window, set_pixel_transform, set_segmentation_source};
pub use read::{Bin, CaptureLayer, Gene, GeneIndex, GeneSet, ImageInfo, IsovFile, Segmentation};
pub use view::View;

/// 写入的格式版本。次版本号只增加可以忽略的内容，所以主版本相同就能互相读取。
pub const VERSION: &str = "1.1";

/// 一个捕获点的状态。文件里没有列出的位置就是没有捕获点。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(u8)]
pub enum Capture {
    OutsideTissue = 1,
    InTissue = 2,
    /// 平台列出了这个捕获点，但没有说明是否在组织内。
    TissueUnknown = 3,
}

impl Capture {
    pub fn from_u8(v: u8) -> Option<Self> {
        [Self::OutsideTissue, Self::InTissue, Self::TissueUnknown].into_iter().find(|s| *s as u8 == v)
    }
}

/// 观测单元的真实形状。决定放大后画成什么样，不影响存储。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SpotShape {
    Square,
    Circle,
    Point,
}

impl SpotShape {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Square => "square",
            Self::Circle => "circle",
            Self::Point => "point",
        }
    }

    pub fn parse(s: &str) -> Option<Self> {
        Some(match s {
            "square" => Self::Square,
            "circle" => Self::Circle,
            "point" => Self::Point,
            _ => return None,
        })
    }
}

/// 格点坐标与微米之间的关系，以及观测单元的物理属性。
#[derive(Clone, Copy, Debug)]
pub struct Geometry {
    pub unit_um: f64,
    pub origin_um: [f64; 2],
    /// 必须是 2 的幂，且不超过 4096。
    pub tile_size: u32,
    pub spot_shape: SpotShape,
    pub spot_um: f64,
}

/// 图像像素到微米的仿射变换 `[a, b, c, d, e, f]`。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Affine(pub [f64; 6]);

impl Affine {
    pub fn scale_offset(scale: f64, offset: [f64; 2]) -> Self {
        Self([scale, 0.0, offset[0], 0.0, scale, offset[1]])
    }

    pub fn apply(&self, x: f64, y: f64) -> [f64; 2] {
        let m = &self.0;
        [m[0] * x + m[1] * y + m[2], m[3] * x + m[4] * y + m[5]]
    }

    pub fn inverse(&self) -> Option<Self> {
        let [a, b, c, d, e, f] = self.0;
        let det = a * e - b * d;
        if !det.is_finite() || det.abs() < 1e-18 {
            return None;
        }
        let (ia, ib, id, ie) = (e / det, -b / det, -d / det, a / det);
        Some(Self([ia, ib, -(ia * c + ib * f), id, ie, -(id * c + ie * f)]))
    }
}

/// 长任务的进度回调。回调返回 `false` 表示用户取消。
#[derive(Clone)]
pub struct Progress(Arc<dyn Fn(&str, f32) -> bool + Send + Sync>);

impl Progress {
    pub fn new(f: impl Fn(&str, f32) -> bool + Send + Sync + 'static) -> Self {
        Self(Arc::new(f))
    }

    pub fn none() -> Self {
        Self::new(|_, _| true)
    }

    pub fn report(&self, stage: &str, fraction: f32) -> anyhow::Result<()> {
        if (self.0)(stage, fraction.clamp(0.0, 1.0)) {
            Ok(())
        } else {
            Err(Cancelled.into())
        }
    }
}

#[derive(Debug)]
pub struct Cancelled;

impl std::fmt::Display for Cancelled {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(lang::tr("已取消", "Cancelled"))
    }
}

impl std::error::Error for Cancelled {}

/// 可以由用户（或 agent）自己解决的问题。`code` 保持稳定，供程序判断；`hint` 说明怎么解决。
#[derive(Clone, Debug)]
pub struct Problem {
    pub code: &'static str,
    pub message: String,
    pub hint: String,
}

impl Problem {
    pub fn new(code: &'static str, message: impl Into<String>, hint: impl Into<String>) -> Self {
        Self { code, message: message.into(), hint: hint.into() }
    }
}

impl std::fmt::Display for Problem {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.message)
    }
}

impl std::error::Error for Problem {}
