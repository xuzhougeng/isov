//! AnnData `.h5ad` 里的细胞表 `/obs`，当成一张行式表格来读。
//!
//! 只读 `/obs`。细胞 × 基因矩阵没有原始位置，不能当作表达导入。

use std::path::Path;

use anyhow::{Context, Result, bail, ensure};
use isov_core::Problem;
use isov_core::lang::tr;
use rust_hdf5::{DatatypeMessage, H5Dataset, H5File, H5Group};

use crate::table::Cell;

pub fn is_h5ad(path: &Path) -> bool {
    path.extension().is_some_and(|e| e.eq_ignore_ascii_case("h5ad"))
}

fn has(names: Result<Vec<String>, rust_hdf5::Hdf5Error>, name: &str) -> Result<bool> {
    Ok(names?.iter().any(|n| n == name))
}

fn open(path: &Path) -> Result<(H5File, H5Group)> {
    let file = H5File::open(path).with_context(|| path.display().to_string())?;
    let root = file.root_group();
    if !has(root.group_names(), "obs")? {
        bail!(Problem::new(
            "unsupported_h5ad",
            tr("这个文件里没有可以读取的细胞表 /obs", "this file has no readable cell table /obs"),
            tr(
                "请用新版 anndata 打开后重新保存：anndata.read_h5ad(旧文件).write_h5ad(新文件)",
                "open and save it again with a recent anndata: anndata.read_h5ad(old).write_h5ad(new)"
            ),
        ));
    }
    let obs = root.group("obs")?;
    Ok((file, obs))
}

fn index(obs: &H5Group) -> Result<String> {
    Ok(if has(obs.attr_names(), "_index")? { obs.attr_string("_index")? } else { "_index".into() })
}

/// 第一列是 `obs_names`，和 CSV 里的行名一样没有列名。
pub fn header(path: &Path) -> Result<Vec<String>> {
    let (_, obs) = open(path)?;
    let index = index(&obs)?;
    let mut names = if has(obs.attr_names(), "column-order")? {
        let order = obs.attr("column-order")?;
        // 没有列时，h5py 写成长度为零的浮点数组。
        if order.shape()?.contains(&0) { Vec::new() } else { order.read_strings()? }
    } else {
        let mut v = obs.dataset_names()?;
        v.extend(obs.group_names()?);
        v
    };
    names.retain(|n| *n != index && n != "__categories");
    names.insert(0, String::new());
    Ok(names)
}

enum Column {
    Text(Vec<Option<String>>),
    Num(Vec<f64>),
    /// 编码和各类的名称，负数是没有数据。
    Category(Vec<i64>, Vec<Option<String>>),
}

impl Column {
    fn len(&self) -> usize {
        match self {
            Self::Text(v) => v.len(),
            Self::Num(v) => v.len(),
            Self::Category(v, _) => v.len(),
        }
    }

    fn cell(&self, i: usize) -> Cell<'_> {
        let text = match self {
            Self::Num(v) => return Cell::Num(v[i]),
            Self::Text(v) => v.get(i),
            Self::Category(codes, labels) => usize::try_from(codes[i]).ok().and_then(|c| labels.get(c)),
        };
        text.and_then(Option::as_ref).map_or(Cell::Missing, |s| Cell::Text(s.as_bytes()))
    }

    fn texts(self) -> Vec<Option<String>> {
        match self {
            Self::Text(v) => v,
            Self::Num(v) => v.into_iter().map(|v| (!v.is_nan()).then(|| v.to_string())).collect(),
            Self::Category(..) => (0..self.len())
                .map(|i| self.cell(i).text().ok().flatten().map(|s| s.into_owned()))
                .collect(),
        }
    }
}

fn dataset(ds: &H5Dataset) -> Result<Column> {
    ensure!(ds.shape()?.len() == 1, "{}", tr("不是一维的列", "not a one-dimensional column"));
    Ok(match ds.datatype()? {
        DatatypeMessage::FloatingPoint { .. } => Column::Num(ds.read_numeric_as::<f64>()?),
        // 64 位细胞编号可能超过 f64 的精确整数范围，所以按文字传递。
        DatatypeMessage::FixedPoint { signed: true, .. } => {
            Column::Text(ds.read_numeric_as::<i64>()?.iter().map(|v| Some(v.to_string())).collect())
        }
        DatatypeMessage::FixedPoint { .. } => {
            Column::Text(ds.read_numeric_as::<u64>()?.iter().map(|v| Some(v.to_string())).collect())
        }
        // h5py 把布尔值存成单字节的枚举。
        DatatypeMessage::Enum { .. } => {
            let name = |v: &u8| Some(if *v == 0 { "False" } else { "True" }.to_owned());
            Column::Text(ds.read_raw::<u8>()?.iter().map(name).collect())
        }
        _ => Column::Text(ds.read_strings()?.into_iter().map(Some).collect()),
    })
}

fn is_category(file: &H5File, name: &str) -> Result<bool> {
    let obs = file.root_group().group("obs")?;
    if has(obs.group_names(), name)? {
        return has(obs.group(name)?.dataset_names(), "codes");
    }
    // anndata 0.7 及以前：编码是普通数据集，各类的名称在 __categories 里。
    Ok(has(obs.group_names(), "__categories")? && has(obs.group("__categories")?.dataset_names(), name)?)
}

fn column(file: &H5File, name: &str) -> Result<Column> {
    if !is_category(file, name)? {
        return values(file, &format!("obs/{name}"));
    }
    let (codes, labels) = match has(file.root_group().group("obs")?.group_names(), name)? {
        true => (format!("obs/{name}/codes"), format!("obs/{name}/categories")),
        false => (format!("obs/{name}"), format!("obs/__categories/{name}")),
    };
    Ok(Column::Category(file.dataset(&codes)?.read_numeric_as::<i64>()?, values(file, &labels)?.texts()))
}

/// 一个普通数据集，或者带 mask 的一组：可以缺失的整数、布尔和文字，mask 为真表示没有数据。
fn values(file: &H5File, at: &str) -> Result<Column> {
    let Ok(group) = file.root_group().group(at) else { return dataset(&file.dataset(at)?) };
    ensure!(
        has(group.dataset_names(), "values")? && has(group.dataset_names(), "mask")?,
        "{}",
        tr("不支持这种列", "unsupported column encoding")
    );
    let mut values = dataset(&file.dataset(&format!("{at}/values"))?)?.texts();
    for (v, m) in values.iter_mut().zip(file.dataset(&format!("{at}/mask"))?.read_raw::<u8>()?) {
        if m != 0 {
            *v = None;
        }
    }
    Ok(Column::Text(values))
}

/// 文件明确声明为分类的列，顺序同 [`header`]。
pub fn categorical(path: &Path) -> Result<Vec<bool>> {
    let (file, _) = open(path)?;
    header(path)?.iter().map(|n| if n.is_empty() { Ok(false) } else { is_category(&file, n) }).collect()
}

pub fn rows(
    path: &Path,
    columns: &[Option<usize>],
    mut each: impl FnMut(&[Cell]) -> Result<()>,
    mut tick: impl FnMut(f32) -> Result<()>,
) -> Result<()> {
    let ((file, obs), names) = (open(path)?, header(path)?);
    let index = index(&obs)?;
    let mut read = Vec::new();
    for (k, c) in columns.iter().enumerate() {
        read.push(match c {
            Some(i) => {
                let name = if names[*i].is_empty() { &index } else { &names[*i] };
                Some(column(&file, name).with_context(|| format!("/obs/{name}"))?)
            }
            None => None,
        });
        tick((k + 1) as f32 / columns.len() as f32)?;
    }
    let n = read.iter().flatten().map(Column::len).max().unwrap_or(0);
    ensure!(read.iter().flatten().all(|c| c.len() == n), "{}", tr("/obs 各列的长度不同", "the columns of /obs differ in length"));
    let mut cells = Vec::with_capacity(read.len());
    for i in 0..n {
        cells.clear();
        cells.extend(read.iter().map(|c| c.as_ref().map_or(Cell::Missing, |c| c.cell(i))));
        each(&cells)?;
    }
    Ok(())
}
