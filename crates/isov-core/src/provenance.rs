//! 来历：这个文件由什么软件、从哪些原始文件、用什么参数写成，丢掉了什么。
//!
//! 每次写入（导入或追加图层）留下一条，按 `/provenance/0`、`/provenance/1` … 编号，内容是一个 JSON 对象。
//! 只记文件名，不记完整路径：路径里常有用户名和课题名，而文件是要发给别人的。

use std::time::{SystemTime, UNIX_EPOCH};

use anyhow::{Context, Result};
use rust_hdf5::H5File;
use serde::Serialize;
use serde_json::{Map, Value};

use crate::{VERSION, build::write_strings};

pub const GROUP: &str = "provenance";

/// 一次写入。
#[derive(Clone, Debug, Default, Serialize)]
pub struct Step {
    /// `import` 或 `add`。
    pub action: &'static str,
    pub software: String,
    /// UTC，RFC 3339。
    pub time: String,
    /// 原始数据的具体格式，例如 `stereo-gef`。追加图层时没有。
    #[serde(skip_serializing_if = "str::is_empty")]
    pub source_format: &'static str,
    pub inputs: Vec<Input>,
    #[serde(skip_serializing_if = "Map::is_empty")]
    pub parameters: Map<String, Value>,
    /// `parameters` 里哪些只是软件的默认值，原始文件没有给出依据。
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub assumed: Vec<&'static str>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub removed: Vec<Removed>,
    /// 原始文件里有、但没有写进来的列。
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub columns_not_imported: Vec<String>,
    /// 给人看的说明，语言随当时的界面。
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub notes: Vec<String>,
}

#[derive(Clone, Debug, Serialize)]
pub struct Input {
    /// `expression`、`image`、`cells` 或 `metadata`。
    pub role: &'static str,
    /// 相对于所选文件夹的路径，或文件名。
    pub file: String,
    pub bytes: u64,
    /// 写成了哪个图层；metadata 则是挂在哪个图层上。
    #[serde(skip_serializing_if = "Option::is_none")]
    pub layer: Option<String>,
}

/// 有意略去的数据。
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Removed {
    pub reason: &'static str,
    pub unit: &'static str,
    pub n: u64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub layer: Option<String>,
}

/// 追加一条记录。旧文件从此带有新结构，所以版本号一并更新。
pub fn append(file: &H5File, step: &Step) -> Result<()> {
    let root = file.root_group();
    if !root.group_names()?.iter().any(|g| g == GROUP) {
        file.create_group(GROUP)?;
    }
    let next = numbered(file)?.last().map_or(0, |n| n + 1);
    write_strings(file, &format!("{GROUP}/{next}"), &[&serde_json::to_string(step)?])?;
    file.set_attr_string("version", VERSION)?;
    Ok(())
}

/// 已有记录的编号，从小到大。
pub(crate) fn numbered(file: &H5File) -> Result<Vec<u64>> {
    let mut out: Vec<u64> = file.root_group().group(GROUP)?.dataset_names()?.iter().filter_map(|n| n.parse().ok()).collect();
    out.sort_unstable();
    Ok(out)
}

/// 全部记录，从早到晚。1.0 的文件没有，返回空表。
pub(crate) fn read(file: &H5File) -> Result<Vec<Value>> {
    if !file.root_group().group_names()?.iter().any(|g| g == GROUP) {
        return Ok(Vec::new());
    }
    numbered(file)?.into_iter().map(|n| entry(file, n)).collect()
}

pub(crate) fn entry(file: &H5File, n: u64) -> Result<Value> {
    let text = file.dataset(&format!("{GROUP}/{n}"))?.read_strings()?;
    serde_json::from_str(text.first().context("empty provenance entry")?).with_context(|| format!("{GROUP}/{n}"))
}

/// 当前时间，例如 `2026-12-22T08:30:00Z`。
pub fn now() -> String {
    utc(SystemTime::now().duration_since(UNIX_EPOCH).map_or(0, |d| d.as_secs()))
}

fn utc(secs: u64) -> String {
    let (days, rest) = (secs / 86_400, secs % 86_400);
    // 把一年的起点挪到 3 月 1 日，闰日就落在年末。
    let z = days + 719_468;
    let (era, day) = (z / 146_097, z % 146_097);
    let year = (day - day / 1460 + day / 36_524 - day / 146_096) / 365;
    let doy = day - (365 * year + year / 4 - year / 100);
    let m = (5 * doy + 2) / 153;
    let d = doy - (153 * m + 2) / 5 + 1;
    let month = if m < 10 { m + 3 } else { m - 9 };
    let year = year + era * 400 + u64::from(month <= 2);
    format!("{year:04}-{month:02}-{d:02}T{:02}:{:02}:{:02}Z", rest / 3600, rest / 60 % 60, rest % 60)
}

#[cfg(test)]
mod tests {
    #[test]
    fn dates() {
        for (secs, want) in [
            (0, "1970-01-01T00:00:00Z"),
            (951_782_399, "2000-02-28T23:59:59Z"),
            (951_782_400, "2000-02-29T00:00:00Z"),
            (1_709_251_200, "2024-03-01T00:00:00Z"),
            (4_107_542_399, "2100-02-28T23:59:59Z"),
            (4_107_542_400, "2100-03-01T00:00:00Z"),
        ] {
            assert_eq!(super::utc(secs), want);
        }
    }
}
