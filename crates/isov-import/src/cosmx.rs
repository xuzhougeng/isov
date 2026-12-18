//! CosMx 的转录本、轮廓和 metadata 共享全局像素坐标和视野内的细胞编号。
use std::path::{Path, PathBuf};

use crate::{lower_name, table};

pub fn global(header: &[String]) -> bool {
    ["x_global_px", "y_global_px"].iter().all(|name| table::find(header, &[name]).is_some())
}

pub fn is_tx(name: &str) -> bool {
    let name = name.strip_suffix(".gz").unwrap_or(name);
    name == "tx_file.csv" || name.ends_with("_tx_file.csv")
}

fn unique(dir: &Path, matches: impl Fn(&str) -> bool) -> Option<PathBuf> {
    let mut files = dir.read_dir().ok()?.flatten().map(|e| e.path()).filter(|p| matches(&lower_name(p)) && p.is_file());
    let path = files.next()?;
    files.next().is_none().then_some(path)
}

pub fn transcripts(dir: &Path) -> Option<PathBuf> {
    unique(dir, is_tx)
}

pub fn polygons(tx: &Path) -> Option<PathBuf> {
    let name = tx.file_name()?.to_str()?;
    let start = lower_name(tx).rfind("tx_file.csv")?;
    let prefix = name.get(..start)?.trim_end_matches('_');
    let expected = if prefix.is_empty() { "polygons.csv".to_owned() } else { format!("{prefix}-polygons.csv") };
    let p = tx.with_file_name(expected);
    p.is_file().then_some(p)
}

pub fn scale(dir: &Path) -> Option<f64> {
    let path = unique(&dir.join("RunSummary"), |n| n.ends_with("exptconfig.txt"))?;
    let config = std::fs::read_to_string(path).ok()?;
    let nm = config.lines().find_map(|s| s.trim().strip_prefix("ImPixel_nm:"))?.trim().parse::<f64>().ok()?;
    (nm.is_finite() && nm > 0.).then_some(nm / 1000.)
}
