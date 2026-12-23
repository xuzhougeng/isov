//! 细胞 metadata 表：一行一个细胞，按细胞编号对到边界图层上。
//! 支持 csv / tsv（可 gzip）、parquet 和 AnnData 的 `.h5ad`（读其中的 `/obs`）。

use std::path::Path;

use anyhow::{Context, Result, bail};
use isov_core::lang::tr;
use isov_core::metadata::{self, ColumnBuilder};
use isov_core::{Problem, Progress};
use rust_hdf5::H5File;

use crate::{Report, h5ad, table};

pub(crate) const ID: &[&str] = &[
    "cell_id", "cellID", "cell", "label_id", "EntityID", "barcode", "barcodes", "__index_level_0__", "index", "Unnamed: 0",
];
/// 一遍最多读这么多列（另加编号列）。列更多时多读几遍，内存不随列数增长。
const PER_PASS: usize = 7;

/// Space Ranger 的表写作 `cellid_000000012-1`，它的 GeoJSON 里同一个细胞是 `12`。
fn space_ranger(id: &str) -> Option<&str> {
    let digits = id.strip_prefix("cellid_")?.split('-').next()?.trim_start_matches('0');
    digits.bytes().all(|b| b.is_ascii_digit()).then_some(if digits.is_empty() { "0" } else { digits })
}

pub fn import(file: &H5File, path: &Path, layer: &str, progress: &Progress, report: &mut Report) -> Result<()> {
    let stage = tr("读取细胞 metadata", "Reading cell metadata");
    let header = table::header(path)?;
    // R 和 pandas 写出的行名列没有列名。
    let mut id = match table::find(&header, ID).or_else(|| header.iter().position(String::is_empty)) {
        Some(i) => i,
        None => bail!(Problem::new(
            "missing_column",
            tr("metadata 表里没有细胞编号列", "the metadata table has no cell id column"),
            format!(
                "{} {}",
                tr("把编号列命名为 cell_id。文件里的列：", "name the id column cell_id. Columns in the file:"),
                header.join(", ")
            ),
        )),
    };
    let ids = metadata::cell_ids(file, layer)?;
    let layer_attrs = file.root_group().group(&format!("segmentations/{layer}"))?.attr_names()?;
    let fov = table::find(&header, &["fov"]).filter(|_| layer_attrs.iter().any(|key| key == "fov_local_ids"));
    let mut order: Vec<u32> = (0..ids.len() as u32).collect();
    order.sort_by(|&a, &b| ids[a as usize].cmp(&ids[b as usize]));
    // 一个编号可能对应几块轮廓，每块都要着色。
    let find = |id: &str| {
        let lo = order.partition_point(|&i| ids[i as usize].as_str() < id);
        let n = order[lo..].partition_point(|&i| ids[i as usize] == id);
        &order[lo..lo + n]
    };

    // AnnData 总有 obs_names，另外还可能有 cell_id 一类的列。两者都可能是边界的编号，用对得上的那个。
    let categorical = if h5ad::is_h5ad(path) { h5ad::categorical(path)? } else { vec![false; header.len()] };
    if h5ad::is_h5ad(path) && !header[id].is_empty() && fov.is_none() {
        let mut hits = 0u64;
        table::rows(path, &[Some(id)], |c| {
            hits += c[0].text()?.is_some_and(|key| !find(key.trim()).is_empty()) as u64;
            Ok(())
        }, |_| Ok(()))?;
        if hits == 0 {
            id = header.iter().position(String::is_empty).unwrap_or(id);
        }
    }
    let columns: Vec<usize> = (0..header.len()).filter(|&i| i != id && Some(i) != fov && !header[i].is_empty()).collect();
    if columns.is_empty() {
        bail!(Problem::new(
            "missing_column",
            tr("除了细胞编号没有别的列", "the table has no column besides the cell id"),
            tr("表里至少要有一列 metadata", "add at least one metadata column"),
        ));
    }

    let per_pass = PER_PASS - usize::from(fov.is_some());
    let passes = columns.len().div_ceil(per_pass);
    let (mut skipped, mut written) = (Vec::new(), 0);
    for (pass, part) in columns.chunks(per_pass).enumerate() {
        let wanted: Vec<Option<usize>> = std::iter::once(id).chain(fov).chain(part.iter().copied()).map(Some).collect();
        let mut builders: Vec<ColumnBuilder> = part.iter().map(|_| ColumnBuilder::new(ids.len())).collect();
        let mut seen = vec![false; ids.len()];
        let (mut unknown, mut repeated, mut example) = (0u64, 0u64, None);
        table::rows(
            path,
            &wanted,
            |c| {
                let Some(key) = c[0].text()? else { return Ok(()) };
                let composite;
                let key = if fov.is_some() {
                    composite = format!("{}_{}", c[1].text()?.context("missing fov")?.trim(), key.trim());
                    composite.as_str()
                } else {
                    key.trim()
                };
                let mut hit = find(key);
                if hit.is_empty() && let Some(short) = space_ranger(key) {
                    hit = find(short);
                }
                let Some(&first) = hit.first() else {
                    unknown += 1;
                    example.get_or_insert_with(|| key.to_owned());
                    return Ok(());
                };
                repeated += std::mem::replace(&mut seen[first as usize], true) as u64;
                for (b, v) in builders.iter_mut().zip(&c[c.len() - part.len()..]) {
                    if let Some(v) = v.text()? {
                        hit.iter().for_each(|&i| b.set(i as usize, &v));
                    }
                }
                Ok(())
            },
            |f| progress.report(stage, (pass as f32 + f) / passes as f32),
        )?;
        if pass == 0 {
            if !seen.contains(&true) {
                bail!(Problem::new(
                    "metadata_no_match",
                    format!(
                        "{} {layer}",
                        tr("metadata 里的细胞编号与边界图层对不上：", "no cell id in the table matches the boundary layer")
                    ),
                    format!(
                        "{} {:?}{} {:?}",
                        tr("表里的编号如", "ids in the table look like"),
                        example.unwrap_or_default(),
                        tr("，边界里的编号如", ", ids in the layer look like"),
                        ids.first().map_or("", String::as_str),
                    ),
                ));
            }
            // 被切成几块的细胞只数一次。
            let distinct = order.chunk_by(|&a, &b| ids[a as usize] == ids[b as usize]);
            let (mut total, mut without) = (0, 0);
            for same in distinct {
                total += 1;
                without += !same.iter().any(|&i| seen[i as usize]) as usize;
            }
            report.removed("unknown_cell", "metadata_rows", unknown, Some(layer));
            report.removed("repeated_cell", "metadata_rows", repeated, Some(layer));
            for (n, what) in [
                (without as u64, tr("个细胞没有 metadata", "cells have no metadata")),
                (unknown, tr("行的编号不在边界图层里，已略去", "rows omitted: cell id not in the boundary layer")),
                (repeated, tr("行的编号重复，以后出现的为准", "rows repeat a cell id; the last one is kept")),
            ] {
                if n > 0 {
                    report.push(format!("{layer} ({total}): {n} {what}"));
                }
            }
        }
        let mut done = Vec::new();
        for (&i, b) in part.iter().zip(builders) {
            match if categorical[i] { b.category() } else { b.finish() } {
                Some(v) => done.push((header[i].clone(), v)),
                None => skipped.push(header[i].as_str()),
            }
        }
        metadata::write_metadata(file, layer, &done)?;
        written += done.len();
    }
    if !skipped.is_empty() {
        report.columns_not_imported(header.iter().filter(|h| skipped.contains(&h.as_str())));
        report.push(format!(
            "{} {}",
            tr(
                "这些列是空的，或文字取值超过 256 种，已略去：",
                "columns omitted because they are empty or have more than 256 distinct texts:"
            ),
            skipped.join(", ")
        ));
    }
    if written == 0 {
        bail!(Problem::new(
            "missing_column",
            tr("没有可以显示的列", "no column can be displayed"),
            tr("需要数值列，或取值不超过 256 种的分类列", "provide numeric columns, or text columns with at most 256 distinct values"),
        ));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    #[test]
    fn space_ranger_ids() {
        let f = super::space_ranger;
        assert_eq!((f("cellid_000000012-1"), f("cellid_000000000-1")), (Some("12"), Some("0")));
        assert_eq!((f("12"), f("cellid_x-1")), (None, None));
    }
}
