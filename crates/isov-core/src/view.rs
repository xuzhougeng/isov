//! 保存的视野：一份 JSON，记下看的是哪个文件、哪个位置、显示了什么。
//!
//! 界面和命令行读写同一个定义，所以人保存的视野可以原样重新打开，也可以由脚本画成图。
//! 字段见 `docs/FORMAT.md`。

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, bail};
use serde::{Deserialize, Deserializer, Serialize};

use crate::metadata::{Coloring, Legend, Values};
use crate::{Problem, display};

/// 0.2.0 保存的视野没有版本号，读作 0。
pub const VERSION: u32 = 1;

/// 视野只有几 KB。再大的 JSON 是别的东西（多半是 GeoJSON），不必读进来判断。
const MAX_BYTES: u64 = 4 << 20;

// 写错的字段名要报错：悄悄忽略的话，打开的就不是保存时的样子。
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct View {
    #[serde(rename = "isov_view")]
    pub version: u32,
    /// `.isov` 文件。相对路径从这份 JSON 所在的目录算起。
    pub file: PathBuf,
    pub center_um: [f64; 2],
    /// 视野的高度。
    pub size_um: f64,
    /// 视野的宽度，出图时用；界面的宽度由窗口决定。
    #[serde(skip_serializing_if = "Option::is_none")]
    pub width_um: Option<f64>,
    /// 顺时针。
    pub rotate_degrees: f64,
    pub genes: Vec<Genes>,
    pub dot_size: f32,
    /// 染色图。没有这个字段时用默认的那张，`null` 是不显示；`cells` 相同。
    #[serde(skip_serializing_if = "Option::is_none", deserialize_with = "present")]
    pub image: Option<Option<String>>,
    pub image_opacity: f32,
    pub image_gain: f32,
    /// 全部基因的总表达。没有这个字段时，没有染色图才显示。
    #[serde(skip_serializing_if = "Option::is_none")]
    pub density: Option<bool>,
    #[serde(skip_serializing_if = "Option::is_none", deserialize_with = "present")]
    pub cells: Option<Option<String>>,
    pub overlay: Option<String>,
    /// 用户选过颜色的边界图层；其余的自动选。
    pub cells_colors: BTreeMap<String, Color>,
    pub contour: bool,
    pub contour_opacity: f32,
    pub mask: bool,
    pub mask_opacity: f32,
    pub color_by: Option<ColorBy>,
    pub transcript_color: Option<String>,
    pub compare_assignment: Option<String>,
    pub shared_cell_ids: bool,
}

/// 区分“没有这个字段”和“写了 null”。
fn present<'de, D: Deserializer<'de>>(d: D) -> Result<Option<Option<String>>, D::Error> {
    Option::deserialize(d).map(Some)
}

impl Default for View {
    fn default() -> Self {
        Self {
            version: 0,
            file: PathBuf::new(),
            center_um: [0.0; 2],
            size_um: 100.0,
            width_um: None,
            rotate_degrees: 0.0,
            genes: Vec::new(),
            dot_size: 1.0,
            image: None,
            image_opacity: display::IMAGE_OPACITY,
            image_gain: 1.0,
            density: None,
            cells: None,
            overlay: None,
            cells_colors: BTreeMap::new(),
            contour: true,
            contour_opacity: display::CONTOUR_OPACITY,
            mask: false,
            mask_opacity: display::MASK_OPACITY,
            color_by: None,
            transcript_color: None,
            compare_assignment: None,
            shared_cell_ids: false,
        }
    }
}

/// 一个颜色的基因图层：单个基因，或有名称的标记组。
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(try_from = "serde_json::Value")]
pub struct Genes {
    #[serde(skip_serializing_if = "Option::is_none")]
    pub name: Option<String>,
    pub genes: Vec<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub color: Option<Color>,
    pub visible: bool,
}

fn yes() -> bool {
    true
}

impl TryFrom<serde_json::Value> for Genes {
    type Error = serde_json::Error;

    fn try_from(v: serde_json::Value) -> Result<Self, Self::Error> {
        #[derive(Deserialize)]
        #[serde(deny_unknown_fields)]
        struct Full {
            #[serde(default)]
            name: Option<String>,
            genes: Vec<String>,
            #[serde(default)]
            color: Option<Color>,
            #[serde(default = "yes")]
            visible: bool,
        }
        let full = if v.is_array() {
            // 0.2.0 只记了基因名。
            Full { name: None, genes: serde_json::from_value(v)?, color: None, visible: true }
        } else {
            serde_json::from_value(v)?
        };
        let Full { mut name, genes, color, visible } = full;
        // 几个基因合成一个颜色时一定是标记组，要有名称。
        if name.is_none() && genes.len() > 1 {
            name = Some(genes.join(" + "));
        }
        Ok(Self { name, genes, color, visible })
    }
}

/// 按一列 metadata 给细胞着色。
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ColorBy {
    pub column: String,
    #[serde(default = "yes")]
    pub visible: bool,
    /// 用户换过看法时才有，见 [`Values::flipped`]。
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub kind: Option<Kind>,
    /// 隐藏的分类。
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub hidden: Vec<String>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Kind {
    Continuous,
    Category,
}

impl ColorBy {
    pub fn new(column: String) -> Self {
        Self { column, visible: true, kind: None, hidden: Vec::new() }
    }

    /// 这一列要不要换一种看法才符合 `kind`。
    pub fn flips(&self, values: &Values) -> bool {
        self.kind.is_some_and(|k| (k == Kind::Category) != values.is_category())
    }

    /// 返回着色，以及隐藏的分类在图例里的位置。
    pub fn apply(&self, values: Values) -> (Coloring, Vec<usize>) {
        let other = if self.flips(&values) { values.flipped() } else { None };
        let coloring = Coloring::new(other.unwrap_or(values));
        let hidden = match &coloring.legend {
            Legend::Labels(l) => (0..l.len()).filter(|&i| self.hidden.contains(&l[i].0)).collect(),
            Legend::Range(_) => Vec::new(),
        };
        (coloring, hidden)
    }
}

/// 写作 `#RRGGBB`。
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(try_from = "String", into = "String")]
pub struct Color(pub [u8; 3]);

impl TryFrom<String> for Color {
    type Error = String;

    fn try_from(s: String) -> Result<Self, String> {
        display::parse_color(&s).map(Self).ok_or(format!("{s:?} is not a color code such as #FF0000"))
    }
}

impl From<Color> for String {
    fn from(c: Color) -> Self {
        display::color_code(c.0)
    }
}

impl View {
    /// 读取一份视野。内容不是视野时返回 `None`，例如 GeoJSON。
    pub fn read(path: &Path) -> Result<Option<Self>> {
        let shown = || path.display().to_string();
        if std::fs::metadata(path).with_context(shown)?.len() > MAX_BYTES {
            return Ok(None);
        }
        let bytes = std::fs::read(path).with_context(shown)?;
        let Ok(json) = serde_json::from_slice::<serde_json::Value>(&bytes) else { return Ok(None) };
        let has = |k: &str| json.get(k).is_some();
        if !has("isov_view") && !(has("file") && has("center_um") && has("size_um")) {
            return Ok(None);
        }
        if json["isov_view"].as_u64().is_some_and(|v| v > VERSION as u64) {
            let message = format!("this view was saved by a newer version of iSOV (isov_view {})", json["isov_view"]);
            bail!(Problem::new("unsupported_view", message, "update iSOV"));
        }
        let invalid = |e: String| Problem::new("invalid_view", format!("{}: {e}", shown()), "save the view again, or fix the named field");
        // 从文本而不是 `json` 解析，错误里才有行号。
        let view: Self = serde_json::from_slice(&bytes).map_err(|e| invalid(e.to_string()))?;
        view.check().map_err(|e| invalid(e.to_owned()))?;
        Ok(Some(view))
    }

    fn check(&self) -> Result<(), &'static str> {
        let ok = |on: bool, message| if on { Ok(()) } else { Err(message) };
        let unit = |v: f32| (0.0..=1.0).contains(&v);
        ok(!self.file.as_os_str().is_empty(), "file is missing")?;
        ok(self.size_um > 0.0 && self.width_um.is_none_or(|w| w > 0.0), "size_um and width_um must be positive")?;
        ok([self.image_opacity, self.contour_opacity, self.mask_opacity].into_iter().all(unit), "opacities go from 0 to 1")?;
        ok(self.dot_size > 0.0 && self.image_gain > 0.0, "dot_size and image_gain must be positive")?;
        ok(self.genes.iter().all(|g| !g.genes.is_empty()), "an entry of genes is empty")
    }

    pub fn write(&self, path: &Path) -> Result<()> {
        let mut text = serde_json::to_string_pretty(self)?;
        text.push('\n');
        std::fs::write(path, text).with_context(|| path.display().to_string())
    }

    /// 视野所指的数据文件的名字。可能是在另一种系统上保存的，所以两种分隔符都认。
    pub fn file_name(&self) -> String {
        let s = self.file.to_string_lossy();
        s.rsplit(['/', '\\']).next().unwrap_or_default().to_owned()
    }

    /// 找到数据文件：先按记下的路径，再找 JSON 旁边的同名文件，这样两个文件可以一起移动或发给别人。
    pub fn locate(&self, view: &Path) -> Option<PathBuf> {
        let dir = view.parent().unwrap_or(Path::new(""));
        [dir.join(&self.file), dir.join(self.file_name())].into_iter().find(|p| p.is_file())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn read(name: &str, text: &str) -> Result<Option<View>> {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join(name);
        std::fs::write(&path, text).unwrap();
        View::read(&path)
    }

    #[test]
    fn round_trip() {
        let mut view = View {
            version: VERSION,
            file: "/data/s.isov".into(),
            center_um: [5200.25, -3.5],
            size_um: 80.1,
            width_um: Some(120.0),
            rotate_degrees: -30.0,
            genes: vec![Genes { name: Some("T".into()), genes: vec!["CD3D".into()], color: Some(Color([255, 136, 0])), visible: false }],
            image: Some(None),
            cells: Some(Some("Cellpose 3".into())),
            color_by: Some(ColorBy { kind: Some(Kind::Category), hidden: vec!["B".into()], ..ColorBy::new("leiden".into()) }),
            ..View::default()
        };
        view.cells_colors.insert("Cellpose 3".into(), Color([255, 255, 0]));
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("v.json");
        view.write(&path).unwrap();
        assert_eq!(View::read(&path).unwrap().unwrap(), view);
        let text = std::fs::read_to_string(&path).unwrap();
        assert!(text.contains("\"image\": null") && text.contains("\"#FF8800\"") && text.contains("\"image_opacity\": 0.8,"), "{text}");
    }

    /// 0.2.0 写出的文件仍然能读：没有版本号，基因是名字的列表。
    #[test]
    fn views_of_0_2_0() {
        let v = read(
            "v.json",
            r#"{"cells":null,"center_um":[1.0,2.0],"file":"s.isov","genes":[["CD3D"],["CSF1R","CX3CR1"]],
                "overlay":null,"rotate_degrees":0.0,"size_um":80.0,"transcript_color":"cell_id"}"#,
        );
        let v = v.unwrap().unwrap();
        assert_eq!((v.version, v.cells, v.image, v.size_um), (0, Some(None), None, 80.0));
        assert_eq!((v.genes[0].name.as_deref(), v.genes[1].name.as_deref()), (None, Some("CSF1R + CX3CR1")));
        assert!(v.genes.iter().all(|g| g.visible) && v.contour && v.transcript_color.is_some());
    }

    #[test]
    fn other_files_and_mistakes() {
        assert_eq!(read("a.json", r#"{"type":"FeatureCollection","features":[]}"#).unwrap(), None);
        assert_eq!((read("a.json", "[1]").unwrap(), read("a.json", "x,y").unwrap()), (None, None));
        let code = |text: &str| {
            let e = read("a.json", text).unwrap_err();
            let p = e.downcast_ref::<Problem>().unwrap();
            (p.code, p.message.clone())
        };
        assert_eq!(code(r#"{"isov_view":2,"later":1}"#).0, "unsupported_view");
        for (text, want) in [
            (r#"{"isov_view":1,"file":"a","gene":[]}"#, "gene"),
            (r##"{"isov_view":1,"file":"a","genes":[{"genes":["A"],"color":"red"}]}"##, "\"red\""),
            (r#"{"isov_view":1,"file":"a","size_um":0}"#, "size_um"),
            (r#"{"isov_view":1,"file":"a","mask_opacity":2}"#, "opacities"),
            (r#"{"isov_view":1}"#, "file"),
        ] {
            let (code, message) = code(text);
            assert!(code == "invalid_view" && message.contains(want), "{message}");
        }
    }

    #[test]
    fn data_file_moves_with_the_view() {
        let dir = tempfile::tempdir().unwrap();
        let json = dir.path().join("v.json");
        let view = |file: &str| View { file: file.into(), ..View::default() };
        assert_eq!(view("/gone/s.isov").locate(&json), None);
        let data = dir.path().join("s.isov");
        std::fs::write(&data, "").unwrap();
        for file in ["/gone/s.isov", r"C:\data\s.isov", "s.isov"] {
            assert_eq!(view(file).locate(&json).as_ref(), Some(&data), "{file}");
        }
    }
}
