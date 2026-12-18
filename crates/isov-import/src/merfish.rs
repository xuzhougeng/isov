//! MERFISH GeoParquet：每行是一个细胞的一层 WKB，不同 ZIndex 不能拼成同一个轮廓。
use std::collections::BTreeMap;
use std::path::Path;

use anyhow::{Context, Result, bail, ensure};
use geo_traits::{CoordTrait, GeometryTrait, GeometryType, LineStringTrait, MultiPolygonTrait, PolygonTrait};
use isov_core::{Polygon, Progress, SegmentationWriter, lang::tr};

use crate::table::{self, Cell};

pub fn regions(dir: &Path) -> Option<std::path::PathBuf> {
    let mut files = dir
        .read_dir()
        .ok()?
        .flatten()
        .filter(|entry| entry.file_name().to_string_lossy().starts_with("region_"))
        .map(|entry| entry.path().join("detected_transcripts.parquet"))
        .filter(|p| p.is_file());
    let first = files.next()?;
    files.next().is_none().then_some(first)
}

pub fn read(path: &Path, progress: &Progress) -> Result<Option<BTreeMap<i32, SegmentationWriter>>> {
    let header = table::header(path)?;
    let [Some(id), Some(z), Some(geometry)] =
        ["EntityID", "ZIndex", "Geometry"].map(|key| table::find(&header, &[key]))
    else {
        return Ok(None);
    };
    let mut layers = BTreeMap::new();
    table::rows(
        path,
        &[Some(id), Some(z), Some(geometry)],
        |row| {
            let id = row[0].text()?.context("missing EntityID")?;
            let z = row[1].text()?.context("missing ZIndex")?.parse::<i32>()?;
            let Cell::Text(bytes) = row[2] else { bail!("missing Geometry for {id} at Z={z}") };
            let wkb = wkb::reader::read_wkb(bytes).with_context(|| format!("invalid Geometry for {id} at Z={z}"))?;
            let out = layers.entry(z).or_insert_with(SegmentationWriter::new);
            let mut push = |poly: &wkb::reader::Polygon<'_>| {
                // 与 GeoJSON 一致，每个外环单独保存，所有碎片共享同一个编号。
                if let Some(ring) = poly.exterior() {
                    let points = ring.coords().map(|p| [p.x() as f32, p.y() as f32]).collect();
                    out.push(Polygon { id: id.to_string(), points });
                }
            };
            match wkb.as_type() {
                GeometryType::Polygon(poly) => push(poly),
                GeometryType::MultiPolygon(multi) => multi.polygons().for_each(push),
                _ => bail!("expected WKB Polygon or MultiPolygon for {id} at Z={z}"),
            }
            Ok(())
        },
        |fraction| progress.report(tr("读取分层细胞边界", "Reading cell boundaries by Z plane"), fraction),
    )?;
    ensure!(!layers.is_empty(), "empty GeoParquet: {}", path.display());
    Ok(Some(layers))
}
