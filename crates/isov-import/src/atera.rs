//! Native Atera Onboard Analysis v1.1.1. The RNA index groups rows by
//! gene within a grid. Cell and nucleus vertices are already in global µm.
mod zarr;

use std::collections::HashSet;
use std::path::Path;

use anyhow::{Context, Result, ensure};
use half::f16;
use isov_core::{
    Affine, Builder, Geometry, Polygon, Progress, SegmentationWriter, SpotShape, lang::tr, morton,
    transcripts::TranscriptWriter,
};
use rust_hdf5::H5File;
use serde::Deserialize;
use zarr::{Array, Store};

use crate::{Layer, Report, Platform};

#[derive(Deserialize)]
pub(super) struct Experiment {
    analysis_sw_version: String,
    pixel_size: f64,
    num_transcripts_high_quality: Option<u64>,
}

pub(super) fn experiment(dir: &Path) -> Result<Experiment> {
    let e: Experiment = serde_json::from_slice(&std::fs::read(dir.join("experiment.spatial"))?)?;
    ensure!(
        (e.analysis_sw_version == "atera-1.1.1" || e.analysis_sw_version.starts_with("atera-1.1.1."))
            && e.pixel_size.is_finite()
            && e.pixel_size > 0.0,
        "expected Atera 1.1.1 and a positive pixel_size in experiment.spatial"
    );
    Ok(e)
}

/// Approximate temporary space for the optional per-molecule review index.
/// Atera stores several textual fields in the generic review index, so this is
/// deliberately a lower bound rather than a promise about final file size.
pub(super) fn review_estimate(dir: &Path) -> Result<Option<u64>> {
    let count = experiment(dir)?.num_transcripts_high_quality;
    Ok(count.map(|n| n.saturating_mul(62)))
}

#[derive(Deserialize)]
struct Rna {
    major_version: u32,
    spatial_units: String,
    gene_names: Vec<String>,
    number_rnas: u64,
}

#[derive(Deserialize)]
struct Grids {
    grid_keys: Vec<String>,
    grid_number_objects: Vec<usize>,
    grid_size: f64,
}

impl Grids {
    fn geometry(&self, total: u64) -> Result<Geometry> {
        ensure!(
            self.grid_keys.len() == self.grid_number_objects.len()
                && self.grid_keys.iter().collect::<HashSet<_>>().len() == self.grid_keys.len()
                && self.grid_size.is_finite()
                && self.grid_size > 0.0,
            "invalid Atera grid"
        );
        let mut origin = [0.0_f64; 2];
        let mut rows = 0_u64;
        for (key, &n) in self.grid_keys.iter().zip(&self.grid_number_objects) {
            rows = rows.checked_add(n as u64).context("Atera row count overflow")?;
            if n == 0 {
                continue;
            }
            let (x, y) = key.split_once(',').context("invalid Atera grid key")?;
            for (lo, part) in origin.iter_mut().zip([x, y]) {
                *lo = lo.min((part.parse::<i32>()? as f64 * self.grid_size).floor());
            }
        }
        ensure!(
            rows == total && total > 0 && origin.iter().all(|v| v.is_finite()),
            "inconsistent Atera grid"
        );
        Ok(Geometry {
            unit_um: 0.1,
            origin_um: origin,
            tile_size: 1024,
            spot_shape: SpotShape::Point,
            spot_um: 0.0,
        })
    }
}

#[derive(Deserialize)]
struct Category {
    column_names: Vec<String>,
}

fn cell_key(pair: &[u32]) -> u64 {
    (u64::from(pair[0]) << 32) | u64::from(pair[1])
}

pub(super) fn import(
    dir: &Path,
    out: &Path,
    sample: &str,
    review: bool,
    progress: &Progress,
    report: &mut Report,
) -> Result<Affine> {
    let experiment = experiment(dir)?;
    report.input("expression", &dir.join("transcripts.zarr.zip"), None);
    report.input("expression", &dir.join("experiment.spatial"), None);
    report.parameter("min_qv", 20.0);
    let mut z = Store::open(&dir.join("transcripts.zarr.zip"))?;
    let rna: Rna = z.json(".zattrs")?;
    ensure!(
        rna.major_version == 6 && rna.spatial_units == "micron",
        "expected Atera RNA v6 in microns"
    );
    let grids: Grids = z.json("grid/.zattrs")?;
    let geo = grids.geometry(rna.number_rnas)?;
    let mut builder = Builder::new(out, Platform::Atera.id(), sample, geo)?;
    let category: Category = z.json("gene_category/.zattrs")?;
    let gene = category
        .column_names
        .iter()
        .position(|s| s == "is_gene")
        .context("missing is_gene")?;
    let n_genes = rna.gene_names.len();
    let mut flags = Array::<u8>::checked(&mut z, "gene_category", n_genes, category.column_names.len())?;
    let mut ids = vec![None; n_genes];
    let mut is_gene = Vec::with_capacity(n_genes);
    let mut names = HashSet::new();
    for (i, name) in rna.gene_names.iter().enumerate() {
        ensure!(
            !name.is_empty() && names.insert(name),
            "empty or duplicate Atera feature"
        );
        let flag = flags.row(&mut z, i)?[gene];
        ensure!(flag <= 1, "invalid is_gene flag");
        is_gene.push(flag == 1);
    }

    let mut writer = if review {
        let parent = out
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        let columns = ["transcript_id", "cell_id", "overlaps_nucleus", "z_location", "qv"];
        Some(TranscriptWriter::new(parent, columns.map(String::from).into())?)
    } else {
        None
    };
    let (mut processed, mut controls, mut low) = (0u64, 0u64, 0u64);
    let stage = tr("读取 Atera 转录本", "Reading Atera transcripts");
    for (key, &n) in grids.grid_keys.iter().zip(&grids.grid_number_objects) {
        if n == 0 {
            continue;
        }
        let path = |name: &str| format!("grid/{key}/{name}");
        let mut offsets = Array::<u32>::checked(&mut z, &path("gene_offset"), n_genes, 2)?;
        let mut location = Array::<f32>::checked(&mut z, &path("location"), n, 3)?;
        let mut quality = Array::<f16>::checked(&mut z, &path("quality_score"), n, 1)?;
        let mut extra = if review {
            Some((
                Array::<u32>::checked(&mut z, &path("cell_id"), n, 2)?,
                Array::<u8>::checked(&mut z, &path("overlaps_nucleus"), n, 1)?,
            ))
        } else {
            None
        };
        let mut next = 0;
        for (i, name) in rna.gene_names.iter().enumerate() {
            let span = offsets.row(&mut z, i)?;
            let (lo, hi) = (span[0] as usize, span[1] as usize);
            ensure!(
                lo == next && hi >= lo && hi <= n,
                "bad Atera gene offsets in grid {key}"
            );
            next = hi;
            if !is_gene[i] {
                controls += (hi - lo) as u64;
                continue;
            }
            for row in lo..hi {
                if row % 65536 == 0 {
                    progress.report(stage, (processed + row as u64) as f32 / rna.number_rnas as f32)?;
                }
                let q = quality.row(&mut z, row)?[0].to_f32();
                ensure!(q.is_finite(), "invalid Atera QV in grid {key}");
                if q < 20.0 {
                    low += 1;
                    continue;
                }
                let pos = location.row(&mut z, row)?;
                let xy = [f64::from(pos[0]), f64::from(pos[1])];
                ensure!(
                    pos.iter().all(|v| v.is_finite()) && (0..2).all(|k| xy[k] >= geo.origin_um[k]),
                    "invalid Atera location in grid {key}"
                );
                let [x, y] = [0, 1].map(|k| ((xy[k] - geo.origin_um[k]) / geo.unit_um).floor() as u32);
                let id = *ids[i].get_or_insert_with(|| builder.add_gene(name, name));
                builder.push(id, x, y, 1)?;
                if let (Some(w), Some((cells, overlap))) = (&mut writer, &mut extra) {
                    let cell = cell_key(cells.row(&mut z, row)?);
                    let label = if cell == u64::MAX {
                        "UNASSIGNED".to_owned()
                    } else {
                        cell.to_string()
                    };
                    let nuclear = overlap.row(&mut z, row)?[0];
                    ensure!(nuclear <= 1, "invalid Atera nuclear overlap");
                    let tile = morton::encode(x / geo.tile_size, y / geo.tile_size);
                    // v6 has no transcript UUID. Use the *unfiltered* row within the grid.
                    w.push(
                        tile,
                        id,
                        xy,
                        &[
                            &format!("{key}/{row}"),
                            &label,
                            &nuclear.to_string(),
                            &pos[2].to_string(),
                            &q.to_string(),
                        ],
                    )?;
                }
            }
        }
        ensure!(next == n, "incomplete Atera gene offsets in grid {key}");
        processed += n as u64;
    }
    progress.report(stage, 1.)?;
    report.push(format!(
        "{} {controls}, {} {low}",
        tr("非基因记录", "Non-gene rows"),
        tr("QV < 20 的基因记录", "gene rows with QV < 20")
    ));
    report.removed("not_a_gene", "transcripts", controls, None);
    report.removed("low_quality", "transcripts", low, None);
    if !review {
        report.columns_not_imported(&["cell_id", "overlaps_nucleus", "z_location", "quality_score"].map(String::from));
    }
    let kept = processed - controls - low;
    if let Some(expected) = experiment.num_transcripts_high_quality
        && kept != expected
    {
        report.push(format!(
            "{} {expected}, {} {kept}",
            tr("厂商报告的高质量转录本数", "Vendor high-quality count"),
            tr("实际导入", "imported")
        ));
    }
    builder.finish(progress)?;
    if let Some(w) = writer {
        let file = H5File::open_rw(out)?;
        w.finish(&file, progress)?;
        file.close()?;
    }
    Ok(Affine::scale_offset(experiment.pixel_size, [0.; 2]))
}

#[derive(Deserialize)]
struct Cells {
    major_version: u32,
    spatial_units: String,
    number_cells: usize,
    polygon_set_names: Vec<String>,
}

pub(super) fn boundaries(file: &H5File, layer: &Layer, progress: &Progress, report: &mut Report) -> Result<()> {
    let mut z = Store::open(&layer.path)?;
    let cells: Cells = z.json(".zattrs")?;
    ensure!(
        cells.major_version == 6 && cells.spatial_units == "microns",
        "expected Atera cell v6 in microns"
    );
    let mut pairs = Array::<u32>::checked(&mut z, "cell_id", cells.number_cells, 2)?;
    let mut ids = Vec::new();
    let mut unique = HashSet::new();
    for i in 0..cells.number_cells {
        let id = cell_key(pairs.row(&mut z, i)?);
        ensure!(id != u64::MAX && unique.insert(id), "invalid Atera cell ID");
        ids.push(id);
    }
    for kind in ["cell", "nucleus"] {
        let set = cells
            .polygon_set_names
            .iter()
            .position(|n| n == kind)
            .context("missing Atera polygon set")?;
        let path = |name: &str| format!("polygon_sets/{set}/{name}");
        let mut vertices = Array::<f32>::open(&mut z, &path("vertices"))?;
        ensure!(vertices.cols % 2 == 0, "unpaired Atera vertices");
        let n = vertices.rows;
        let mut counts = Array::<i32>::checked(&mut z, &path("num_vertices"), n, 1)?;
        let mut index = Array::<u32>::checked(&mut z, &path("cell_index"), n, 1)?;
        let mut polygons = SegmentationWriter::new();
        for i in 0..n {
            if i % 8192 == 0 {
                progress.report(tr("读取 Atera 轮廓", "Reading Atera outlines"), i as f32 / n as f32)?;
            }
            let id = ids
                .get(index.row(&mut z, i)?[0] as usize)
                .context("bad Atera cell index")?;
            let count = usize::try_from(counts.row(&mut z, i)?[0])?;
            ensure!(count <= vertices.cols / 2, "bad Atera vertex count");
            let points = vertices.row(&mut z, i)?[..2 * count].as_chunks::<2>().0.to_vec();
            // A cell may have several nuclei. Each needs a separate polygon ID.
            let id = if kind == "nucleus" {
                format!("{id}/{i}")
            } else {
                id.to_string()
            };
            polygons.push(Polygon { id, points });
        }
        let name = if kind == "cell" {
            layer.name()
        } else {
            format!("{}_nuclei", layer.name())
        };
        crate::write_cells(file, layer, &name, polygons, report)?;
    }
    Ok(())
}
