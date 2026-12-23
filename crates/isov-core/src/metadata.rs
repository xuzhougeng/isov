//! 细胞 metadata：每个细胞一个值的列，挂在某个细胞边界图层上。
//!
//! 两种列：连续数值（总 UMI、基因数）和分类（细胞类型、聚类）。

use std::collections::{BTreeSet, HashMap};

use anyhow::{Context, Result, ensure};
use rust_hdf5::H5File;

use crate::build::{write_array, write_strings};
use crate::lang::tr;

/// 分类列里“没有数据”的编码。
pub const MISSING: u16 = u16::MAX;
/// 取值再多就分不清颜色，也多半是编号之类的文字，不是分类。
pub const MAX_LABELS: usize = 256;
/// 整数列取值不超过这么多种时，默认当成聚类编号而不是计数。
const MAX_INTEGER_LABELS: usize = 50;

#[derive(Clone, Debug, PartialEq)]
pub enum Values {
    /// 没有数据的细胞是 NaN。
    Continuous(Vec<f32>),
    Category { labels: Vec<String>, codes: Vec<u16> },
}

impl Values {
    pub fn len(&self) -> usize {
        match self {
            Self::Continuous(v) => v.len(),
            Self::Category { codes, .. } => codes.len(),
        }
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    pub fn is_category(&self) -> bool {
        matches!(self, Self::Category { .. })
    }

    /// 一个细胞的值，供显示。没有数据时返回 `None`。
    pub fn text(&self, cell: usize) -> Option<String> {
        match self {
            Self::Continuous(v) => v.get(cell).filter(|v| v.is_finite()).map(f32::to_string),
            Self::Category { labels, codes } => labels.get(*codes.get(cell)? as usize).cloned(),
        }
    }

    /// 换一种看法：整数既可能是聚类编号也可能是计数，只有用户知道。不能换时返回 `None`。
    pub fn flipped(&self) -> Option<Self> {
        match self {
            Self::Continuous(v) => {
                let mut b = ColumnBuilder::new(v.len());
                for (i, v) in v.iter().enumerate().filter(|(_, v)| v.is_finite()) {
                    b.set(i, &v.to_string());
                }
                b.category()
            }
            Self::Category { labels, codes } => {
                let numbers: Vec<f32> = labels.iter().map(|l| number(l)).collect::<Option<_>>()?;
                Some(Self::Continuous(codes.iter().map(|&c| numbers.get(c as usize).copied().unwrap_or(f32::NAN)).collect()))
            }
        }
    }
}

fn number(s: &str) -> Option<f32> {
    s.trim().parse::<f32>().ok().filter(|v| v.is_finite())
}

fn is_missing(s: &str) -> bool {
    ["", "na", "nan", "n/a", "<na>", "none", "null", "inf", "-inf"].iter().any(|m| s.eq_ignore_ascii_case(m))
}

/// 逐个细胞填入文本，最后判断这一列是数值还是分类。
pub struct ColumnBuilder {
    /// 出现过不是数字的值以后变成 `None`。
    numbers: Option<Vec<f32>>,
    /// 取值超过 [`MAX_LABELS`] 种以后变成 `None`。
    labels: Option<HashMap<String, u16>>,
    codes: Vec<u16>,
    integers: bool,
}

impl ColumnBuilder {
    pub fn new(cells: usize) -> Self {
        Self { numbers: Some(vec![f32::NAN; cells]), labels: Some(HashMap::new()), codes: vec![MISSING; cells], integers: true }
    }

    pub fn set(&mut self, cell: usize, text: &str) {
        let text = text.trim();
        if is_missing(text) {
            return;
        }
        if let Some(v) = &mut self.numbers {
            match number(text) {
                Some(n) => {
                    v[cell] = n;
                    self.integers &= n.fract() == 0.0;
                }
                None => self.numbers = None,
            }
        }
        if let Some(l) = &mut self.labels {
            match l.get(text) {
                Some(&c) => self.codes[cell] = c,
                None if l.len() < MAX_LABELS => {
                    self.codes[cell] = l.len() as u16;
                    l.insert(text.to_owned(), l.len() as u16);
                }
                None => self.labels = None,
            }
        }
    }

    /// 按分类处理，用于来源已经声明是分类的列。
    pub fn category(self) -> Option<Values> {
        let mut labels: Vec<(String, u16)> = self.labels?.into_iter().collect();
        if labels.is_empty() {
            return None;
        }
        // 聚类编号按数值排，10 在 2 之后。
        if labels.iter().all(|l| number(&l.0).is_some()) {
            labels.sort_by(|a, b| number(&a.0).partial_cmp(&number(&b.0)).unwrap().then_with(|| a.0.cmp(&b.0)));
        } else {
            labels.sort();
        }
        let mut to = vec![0u16; labels.len()];
        for (new, (_, old)) in labels.iter().enumerate() {
            to[*old as usize] = new as u16;
        }
        let codes = self.codes.iter().map(|&c| to.get(c as usize).copied().unwrap_or(MISSING)).collect();
        Some(Values::Category { labels: labels.into_iter().map(|l| l.0).collect(), codes })
    }

    /// 全空，或者文字取值太多时返回 `None`。
    pub fn finish(mut self) -> Option<Values> {
        let distinct = self.labels.as_ref().map(HashMap::len);
        if distinct == Some(0) {
            return None;
        }
        // 每种取值平均至少出现 4 次才像聚类编号。
        let known = self.codes.iter().filter(|c| **c != MISSING).count();
        let coded = self.integers && distinct.is_some_and(|d| d <= MAX_INTEGER_LABELS && d * 4 <= known);
        match self.numbers.take() {
            Some(v) if !coded => Some(Values::Continuous(v)),
            _ => self.category(),
        }
    }
}

/// 图层里每个细胞的编号，顺序与文件一致。
pub fn cell_ids(file: &H5File, layer: &str) -> Result<Vec<String>> {
    Ok(file.dataset(&format!("segmentations/{layer}/cell_id"))?.read_strings()?)
}

/// 写入若干列，长度都等于该图层的细胞数。同名的旧列会被替换。
pub fn write_metadata(file: &H5File, layer: &str, columns: &[(String, Values)]) -> Result<()> {
    let base = format!("segmentations/{layer}");
    let group = file.root_group().group(&base)?;
    let n = file.dataset(&format!("{base}/cell_id"))?.shape()?[0] as usize;
    if !group.dataset_names()?.iter().any(|d| d == "center") {
        // 看全片时每个细胞只画一个点，存下来就不必读几千万个顶点。
        file.new_dataset::<f32>()
            .shape([n as u64, 2])
            .chunk(&[(n as u64).clamp(1, 16_384), 2])
            .shuffle_deflate(4)
            .create(&format!("{base}/center"))?
            .write_raw(&centers(file, &base)?)?;
    }
    if !group.group_names()?.iter().any(|g| g == "metadata") {
        group.create_group("metadata")?;
    }
    for (name, values) in columns {
        ensure!(values.len() == n, "metadata {name}: {} values for {n} cells", values.len());
        // 斜杠在 HDF5 里是路径分隔符。
        let name = match name.trim().replace(['/', '\0'], "_") {
            s if s.is_empty() || s == "." || s == ".." => "_".to_owned(),
            s => s,
        };
        let path = format!("{base}/metadata/{name}");
        if file.root_group().group(&format!("{base}/metadata"))?.group_names()?.contains(&name) {
            file.delete_group(&path)?;
        }
        let group = file.root_group().group(&format!("{base}/metadata"))?.create_group(&name)?;
        match values {
            Values::Continuous(v) => {
                group.set_attr_string("kind", "continuous")?;
                write_array(file, &format!("{path}/value"), v)?;
            }
            Values::Category { labels, codes } => {
                group.set_attr_string("kind", "category")?;
                let labels: Vec<&str> = labels.iter().map(String::as_str).collect();
                write_strings(file, &format!("{path}/label"), &labels)?;
                write_array(file, &format!("{path}/code"), codes)?;
            }
        }
    }
    Ok(())
}

/// 细胞中心（外接矩形的中心），x 和 y 交替。分批读取顶点，内存不随细胞数增长。
pub(crate) fn centers(file: &H5File, base: &str) -> Result<Vec<f32>> {
    let ptr = file.dataset(&format!("{base}/vertex_ptr"))?.read_raw::<u64>()?;
    let vertices = file.dataset(&format!("{base}/vertices"))?;
    let n = ptr.len().checked_sub(1).context("vertex_ptr")?;
    let mut out: Vec<f32> = Vec::with_capacity(n * 2);
    for first in (0..n).step_by(50_000) {
        let last = (first + 50_000).min(n);
        let (a, b) = (ptr[first], ptr[last]);
        let flat = vertices.read_slice::<f32>(&[a, 0], &[b - a, 2])?;
        for w in ptr[first..=last].windows(2) {
            let pts = &flat[(w[0] - a) as usize * 2..(w[1] - a) as usize * 2];
            for k in 0..2 {
                let axis = || pts.iter().skip(k).step_by(2).copied();
                out.push((axis().fold(f32::MAX, f32::min) + axis().fold(f32::MIN, f32::max)) / 2.0);
            }
        }
    }
    Ok(out)
}

/// 图层上有哪些列，按名称排序。
pub(crate) fn names(file: &H5File, layer: &str) -> Result<Vec<String>> {
    let group = file.root_group().group(&format!("segmentations/{layer}"))?;
    if !group.group_names()?.iter().any(|g| g == "metadata") {
        return Ok(Vec::new());
    }
    Ok(group.group("metadata")?.group_names()?.into_iter().collect::<BTreeSet<_>>().into_iter().collect())
}

pub(crate) fn read(file: &H5File, layer: &str, name: &str) -> Result<Values> {
    let path = format!("segmentations/{layer}/metadata/{name}");
    let kind = file.root_group().group(&path)?.attr_string("kind")?;
    match kind.as_str() {
        "continuous" => Ok(Values::Continuous(file.dataset(&format!("{path}/value"))?.read_numeric_as::<f32>()?)),
        "category" => {
            let labels = file.dataset(&format!("{path}/label"))?.read_strings()?;
            ensure!(labels.len() <= MAX_LABELS, "{name}: {}", tr("分类太多", "too many categories"));
            Ok(Values::Category { labels, codes: file.dataset(&format!("{path}/code"))?.read_numeric_as::<u16>()? })
        }
        _ => Err(anyhow::anyhow!("kind = {kind}")).with_context(|| path),
    }
}

/// 一列换算成颜色表里的位置，界面据此着色。
pub struct Coloring {
    /// 每个细胞在 256 色表里的位置，[`MISSING`] 表示没有数据。
    pub slots: Vec<u16>,
    pub legend: Legend,
    pub missing: usize,
    /// 可以换成另一种看法，见 [`Values::flipped`]。
    pub convertible: bool,
    pub values: Values,
}

#[derive(Clone, Debug, PartialEq)]
pub enum Legend {
    /// 颜色两端对应的值。取 2% 和 98% 分位，少数极端细胞不会把其余的压成一个颜色。
    Range([f32; 2]),
    /// 每一类的名称和细胞数。
    Labels(Vec<(String, usize)>),
}

impl Coloring {
    pub fn new(values: Values) -> Self {
        let (slots, legend) = match &values {
            Values::Category { labels, codes } => {
                let mut count = vec![0; labels.len()];
                let slots: Vec<u16> = codes.iter().map(|&c| if (c as usize) < labels.len() { c } else { MISSING }).collect();
                for &s in slots.iter().filter(|s| **s != MISSING) {
                    count[s as usize] += 1;
                }
                (slots, Legend::Labels(labels.iter().cloned().zip(count).collect()))
            }
            Values::Continuous(v) => {
                let mut sorted: Vec<f32> = v.iter().copied().filter(|v| v.is_finite()).collect();
                sorted.sort_unstable_by(f32::total_cmp);
                let at = |q: f64| sorted.get(((sorted.len().max(1) - 1) as f64 * q).round() as usize).copied().unwrap_or(0.0);
                let [lo, hi] = match [at(0.02), at(0.98)] {
                    [a, b] if a == b => [at(0.0), at(1.0)],
                    r => r,
                };
                let slot = |v: f32| match (v.is_finite(), hi > lo) {
                    (false, _) => MISSING,
                    (_, true) => (((v - lo) / (hi - lo)).clamp(0.0, 1.0) * 255.0).round() as u16,
                    _ => 128,
                };
                (v.iter().map(|&v| slot(v)).collect(), Legend::Range([lo, hi]))
            }
        };
        let missing = slots.iter().filter(|s| **s == MISSING).count();
        Self { slots, legend, missing, convertible: values.flipped().is_some(), values }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn column(v: &[&str]) -> Option<Values> {
        let mut b = ColumnBuilder::new(v.len());
        v.iter().enumerate().for_each(|(i, s)| b.set(i, s));
        b.finish()
    }

    #[test]
    fn kinds() {
        // 聚类编号按数值排序，而不是按文字。
        let leiden: Vec<String> = (0..60).map(|i| (i % 12).to_string()).collect();
        let leiden: Vec<&str> = leiden.iter().map(String::as_str).collect();
        let Some(Values::Category { labels, codes }) = column(&leiden) else { panic!() };
        assert_eq!((labels[2].as_str(), labels[10].as_str(), codes[10]), ("2", "10", 10));
        // 取值几乎各不相同的整数是计数。
        assert_eq!(column(&["812", "90", "NA", "1300"]).unwrap().text(2), None);
        assert!(!column(&["812", "90", "NA", "1300"]).unwrap().is_category());
        assert!(column(&["T cell", "", "B cell", "T cell"]).unwrap().is_category());
        assert_eq!(column(&["", "NaN"]), None);
        let ids: Vec<String> = (0..300).map(|i| format!("cell{i}")).collect();
        assert_eq!(column(&ids.iter().map(String::as_str).collect::<Vec<_>>()), None);
    }

    #[test]
    fn flip_both_ways() {
        let v = column(&["3", "1", "", "20"]).unwrap();
        let c = v.flipped().unwrap();
        let Values::Category { labels, codes } = &c else { panic!() };
        assert_eq!((labels.join(","), &codes[..]), ("1,3,20".to_owned(), &[1, 0, MISSING, 2][..]));
        let Some(Values::Continuous(back)) = c.flipped() else { panic!() };
        assert!(back[2].is_nan() && (back[0], back[3]) == (3.0, 20.0));
        assert_eq!(column(&["a", "b"]).unwrap().flipped(), None);
    }

    #[test]
    fn colouring() {
        let c = Coloring::new(Values::Continuous((0..=100).map(|v| v as f32).chain([f32::NAN]).collect()));
        assert_eq!((c.legend, c.missing), (Legend::Range([2.0, 98.0]), 1));
        assert_eq!((c.slots[0], c.slots[50], c.slots[100], c.slots[101]), (0, 128, 255, MISSING));
        let same = Coloring::new(Values::Continuous(vec![5.0; 3]));
        assert_eq!(same.slots, [128; 3]);
    }
}
