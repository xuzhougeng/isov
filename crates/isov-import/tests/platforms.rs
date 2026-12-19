use std::fs;
use std::path::Path;

use isov_core::{IsovFile, Progress};
use isov_import::{Job, Layer, Metadata, Platform, detect, run, sample_choices};

fn write(dir: &Path, name: &str, contents: &str) {
    fs::create_dir_all(dir.join(name).parent().unwrap()).unwrap();
    fs::write(dir.join(name), contents).unwrap();
}

#[test]
fn review_preserves_coincident_molecules_and_assignments_without_polygons() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    write(d, "transcripts.csv", "transcript_id,x,y,gene,cell_id,qv,assignment_B,meta_group,z_location\n\
        001,-0.25,1,A,c1,20,UNASSIGNED,α,3\n\
        002,300,0,B,c2,35,c3,test,2\n\
        003,-0.25,1,A,UNASSIGNED,40,,β,4\n\
        004,-0.25,1,A,c2,19,c3,α,1\n");
    let mut job = Job::new(d.to_owned(), d.join("test.isov"));
    run(&job, &Progress::none()).unwrap();
    assert!(IsovFile::open(&job.output).unwrap().transcripts.is_none());
    job.overwrite = true;
    job.transcript_metadata = true;
    run(&job, &Progress::none()).unwrap();
    let f = IsovFile::open(&job.output).unwrap();
    assert_eq!((f.n_records, f.total_count), (2, 3));
    let t = f.transcripts.unwrap();
    assert_eq!(t.count(), 3);
    assert_eq!(t.columns, ["transcript_id", "cell_id", "qv", "assignment_B", "meta_group", "z_location"]);
    let a = t.tile(0, 0).unwrap().unwrap();
    assert_eq!(a.x, [-0.25, -0.25]);
    assert_eq!(a.y, [1., 1.]);
    assert_eq!(a.genes, [0, 0]);
    assert_eq!((a.field(0, 0), a.field(1, 0)), ("001", "003"));
    assert_eq!((a.field(0, 3), a.field(1, 3)), ("UNASSIGNED", ""));
    assert_eq!((a.field(0, 4), a.field(1, 4)), ("α", "β"));
    assert_eq!(t.tile(2, 0).unwrap().unwrap().field(0, 0), "002");
    assert!(t.tile(1, 0).unwrap().is_none());
}

#[test]
fn parquet_review_keeps_uint64_ids_and_wide_tables() {
    use arrow_array::{ArrayRef, Float64Array, RecordBatch, StringArray, UInt64Array};
    use parquet::arrow::ArrowWriter;
    use std::sync::Arc;

    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let id = u64::MAX - 1;
    let mut fields = vec![
        ("gene".into(), Arc::new(StringArray::from(vec!["A", "B"])) as ArrayRef),
        ("x".into(), Arc::new(Float64Array::from(vec![1., 2.])) as ArrayRef),
        ("y".into(), Arc::new(Float64Array::from(vec![3., 4.])) as ArrayRef),
        ("transcript_id".into(), Arc::new(UInt64Array::from(vec![id, id + 1])) as ArrayRef),
    ];
    for i in 0..16 {
        fields.push((format!("assignment_{i}"), Arc::new(UInt64Array::from(vec![id + 1, id])) as ArrayRef));
    }
    let batch = RecordBatch::try_from_iter(fields).unwrap();
    let mut writer = ArrowWriter::try_new(fs::File::create(d.join("transcripts.parquet")).unwrap(), batch.schema(), None).unwrap();
    writer.write(&batch).unwrap();
    writer.close().unwrap();
    let mut job = Job::new(d.to_owned(), d.join("test.isov"));
    job.transcript_metadata = true;
    run(&job, &Progress::none()).unwrap();
    let t = IsovFile::open(&job.output).unwrap().transcripts.unwrap();
    let tile = t.tile(0, 0).unwrap().unwrap();
    assert_eq!(tile.field(0, 0), id.to_string());
    assert_eq!(tile.field(1, 0), u64::MAX.to_string());
    assert_eq!(tile.field(0, 16), u64::MAX.to_string());
}

#[test]
fn review_uses_unfiltered_row_numbers_and_rejects_aggregates() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    write(d, "transcripts.tsv", "gene\tx\ty\tqv\tcell_id\nA\t1\t2\t19\t7\nA\t1\t2\t21\t8\n");
    let mut job = Job::new(d.to_owned(), d.join("test.isov"));
    job.transcript_metadata = true;
    run(&job, &Progress::none()).unwrap();
    let check = |job: &Job| {
        let t = IsovFile::open(&job.output).unwrap().transcripts.unwrap();
        assert_eq!(t.columns[0], "source_row");
        assert_eq!(t.tile(0, 0).unwrap().unwrap().field(0, 0), "2");
    };
    check(&job);
    write(d, "transcripts.tsv", "gene\tx\ty\tcount\tcell_id\nA\t1\t2\t3\tc1\n");
    job.overwrite = true;
    assert!(run(&job, &Progress::none()).is_err());
    check(&job);
    assert!(!d.join("test.isov.partial").exists());
}

#[test]
fn cosmx_keeps_negative_tiles_and_fov_local_ids() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    write(d, "S1_tx_file.csv", "fov,cell_ID,x_global_px,y_global_px,target\n1,9,-260,-146,A\n2,9,3,4,B\n");
    write(
        d,
        "S1-polygons.csv",
        "fov,cellID,x_local_px,y_local_px,x_global_px,y_global_px\n\
        1,9,0,0,-270,-150\n1,9,5,0,-250,-150\n1,9,0,5,-270,-130\n\
        2,9,0,0,0,0\n2,9,1,0,12,0\n2,9,0,1,0,12\n",
    );
    write(d, "meta.csv", "fov,cell_ID,kind\n1,9,alpha\n2,9,beta\n");
    assert!(detect(d).unwrap().warning.is_some());
    write(d, "RunSummary/S1_ExptConfig.txt", "ImPixel_nm: 120\n");
    let hit = detect(d).unwrap();
    assert_eq!(hit.cosmx_unit_um, Some(0.12));
    assert!(hit.warning.is_none());
    assert_eq!(hit.cells, [d.join("S1-polygons.csv")]);
    let mut job = Job::new(d.to_owned(), d.join("s.isov"));
    job.unit_um = Some(0.5);
    job.cells.push(Layer::new(hit.cells[0].clone()));
    job.metadata.push(Metadata { path: d.join("meta.csv"), layer: None });
    run(&job, &Progress::none()).unwrap();
    let f = IsovFile::open(&job.output).unwrap();
    let s = f.segmentation("S1-polygons").unwrap();
    assert_eq!(s.n_cells(), 2);
    assert_eq!(s.cell_id(0).unwrap(), "1_9");
    assert_eq!(s.cell_id(1).unwrap(), "2_9");
    assert_eq!(s.cells(0, 0, 0).unwrap().vertices[0], [-135., -75.]);
    assert_eq!(s.tile_origin_um, [-192., -128.]);
    assert_eq!(s.tile_corner(0, 3, 2), [0., 0.]);
    assert!(s.tile_range(0, 0, -135., -134.).contains(&0));
    assert!(s.tile_range(1, 0, 0., 6.).contains(&1));
    assert_eq!(s.cells(1, 1, 1).unwrap().vertices[0], [0., 0.]);
    assert_eq!(s.cells(16, 0, 0).unwrap().vertices.len(), 6);
    assert_eq!(f.metadata_names("S1-polygons").unwrap(), ["kind"]);
    write(d, "S2_tx_file.csv", "fov,cell_ID,x_global_px,y_global_px,target\n");
    assert!(detect(d).is_err(), "an ambiguous folder must not silently choose a sample");
}

fn matrix(d: &Path) {
    write(d, "features.tsv", "a\tA\n");
    write(d, "barcodes.tsv", "b1\nb2\n");
    write(d, "matrix.mtx", "%%MatrixMarket matrix coordinate integer general\n1 2 2\n1 1 5\n1 2 3\n");
}

#[test]
fn cosmx_matrix_matches_centers_by_fov_and_skips_unassigned_counts() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    write(d, "S_exprMat_file.csv", "fov,cell_ID,A,B\n1,0,20,30\n1,1,2,4\n2,1,0,3\n");
    write(d, "S_metadata_file.csv", "fov,cell_ID,CenterX_global_px,CenterY_global_px\n2,1,20,2\n1,1,-2,-3\n");
    assert_eq!(detect(d).unwrap().platform, Platform::CosmxCells);
    let mut job = Job::new(d.to_owned(), d.join("s.isov"));
    job.unit_um = Some(0.5);
    let notes = run(&job, &Progress::none()).unwrap();
    assert!(notes.iter().any(|n| n.ends_with(" 50")));
    let f = IsovFile::open(&job.output).unwrap();
    assert_eq!(f.platform, "cosmx-cells");
    assert_eq!(f.total_count, 9);
    assert_eq!(f.geometry.origin_um, [-1., -2.]);
    write(d, "S_tx_file.csv", "target,x_global_px,y_global_px\nA,-1,0\n");
    assert_eq!(detect(d).unwrap().platform, Platform::Transcripts);
    write(d, "T_tx_file.csv", "target,x_global_px,y_global_px\nA,1,0\n");
    assert!(detect(d).is_err());
}

#[test]
fn sample_picker_groups_cosmx_export_formats_but_rejects_mixed_platforms() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    write(d, "A/tx_file.csv", "target,x_global_px,y_global_px\nA,-1,0\n");
    write(d, "batch/B/exprMat_file.csv", "fov,cell_ID,A\n1,1,2\n");
    write(d, "batch/B/metadata_file.csv", "fov,cell_ID,CenterX_global_px,CenterY_global_px\n1,1,20,2\n");
    assert_eq!(sample_choices(d), [d.join("A"), d.join("batch/B")]);
    write(d, "batch/C/detected_transcripts.csv", "gene,x,y\nA,0,0\n");
    assert!(sample_choices(d).is_empty());
}

#[test]
fn nested_samples_have_separate_visium_images_and_no_cross_sample_fallback() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let a = d.join("series/A");
    let b = d.join("series/B");
    for sample in [&a, &b] {
        matrix(&sample.join("filtered_feature_bc_matrix"));
        write(sample, "spatial/tissue_positions_list.csv", "b1,1,0,0,25,10\nb2,1,0,1,25,210\n");
        image::GrayImage::from_pixel(32, 32, image::Luma([32]))
            .save(sample.join("spatial/tissue_hires_image.png"))
            .unwrap();
    }
    assert_eq!(sample_choices(d), [a.clone(), b.clone()]);
    write(&a, "spatial/scalefactors_json.json", r#"{"tissue_hires_scalef":0.25}"#);
    assert!(detect(&b).unwrap().images.is_empty());
    let hit = detect(&a).unwrap();
    assert_eq!(hit.images, [a.join("spatial/tissue_hires_image.png")]);
    let mut job = Job::new(a, d.join("A.isov"));
    job.images.push(Layer::new(hit.images[0].clone()));
    run(&job, &Progress::none()).unwrap();
    let f = IsovFile::open(&job.output).unwrap();
    assert_eq!(f.pixel_transform.unwrap().0[0], 0.5);
    assert_eq!(f.images[0].transform.0, [2., 0., 0., 0., 2., 0.]);
}

#[test]
fn xenium_folder_selects_registered_focus_and_cell_metadata() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    for p in [
        "transcripts.parquet",
        "cell_boundaries.parquet",
        "nucleus_boundaries.parquet",
        "cells.parquet",
        "morphology.ome.tif",
        "morphology_focus/morphology_focus_0000.ome.tif",
    ] {
        write(d, p, "");
    }
    assert!(detect(d).unwrap().images.is_empty());
    write(d, "experiment.xenium", r#"{"pixel_size":0.2125}"#);
    let hit = detect(d).unwrap();
    assert_eq!(hit.images, [d.join("morphology_focus/morphology_focus_0000.ome.tif")]);
    assert_eq!(hit.metadata, Some(d.join("cells.parquet")));
    assert_eq!(hit.cells, [d.join("cell_boundaries.parquet"), d.join("nucleus_boundaries.parquet")]);
}

#[test]
fn xenium_vertices_stay_in_micrometers_with_manual_image_scale() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    write(d, "transcripts.csv", "gene,x_location,y_location\nA,2,3\n");
    write(d, "cell_boundaries.csv", "cell_id,vertex_x,vertex_y\na_1,2,3\na_1,4,3\na_1,2,5\n");
    write(d, "cells.csv", "cell_id,fov,kind\na_1,3,alpha\n");
    let mut job = Job::new(d.join("transcripts.csv"), d.join("s.isov"));
    let mut layer = Layer::new(d.join("cell_boundaries.csv"));
    layer.placement = Some(isov_import::Placement { um_per_px: 0.2125, offset_um: [0., 0.] });
    job.cells.push(layer);
    job.metadata.push(Metadata { path: d.join("cells.csv"), layer: None });
    run(&job, &Progress::none()).unwrap();
    let f = IsovFile::open(&job.output).unwrap();
    let s = f.segmentation("cell_boundaries").unwrap();
    assert_eq!(s.cells(0, 0, 0).unwrap().vertices[0], [2., 3.]);
    assert!(f.metadata_names("cell_boundaries").unwrap().iter().any(|n| n == "fov"));
}

#[test]
fn visium_sibling_positions_and_seekspace_work_in_place() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let mat = d.join("filtered_feature_bc_matrix");
    matrix(&mat);
    write(d, "spatial/tissue_positions_list.csv", "b1,1,0,0,25,10\nb2,1,0,1,25,210\n");
    for path in [d.to_owned(), mat.clone(), mat.join("matrix.mtx")] {
        assert_eq!(detect(&path).unwrap().platform, Platform::SpotMatrix);
    }
    let job = Job::new(d.to_owned(), d.join("s.isov"));
    run(&job, &Progress::none()).unwrap();
    let f = IsovFile::open(&job.output).unwrap();
    assert_eq!(f.total_count, 8);
    assert_eq!(f.geometry.unit_um, 0.5);
    assert!((f.geometry.spot_um - 55.).abs() < 1e-8);
    let seek = d.join("seek");
    matrix(&seek);
    write(&seek, "cell_locations.tsv", "Cell_Barcode\tX\tY\nb1\t1\t3\nb2\t2\t3\n");
    let job = Job::new(seek, d.join("seek.isov"));
    run(&job, &Progress::none()).unwrap();
    assert_eq!(IsovFile::open(&job.output).unwrap().total_count, 8);
}

#[test]
fn dbit_spacing_can_be_overridden_and_missing_hd_positions_do_not_suggest_boundaries() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path().join("DBiT_Mouse_20um");
    matrix(&d);
    write(&d, "barcodes_pos.tsv", "b1\t0\t0\nb2\t0\t1\n");
    assert_eq!(detect(&d).unwrap().pitch_um, 20.);
    let mut job = Job::new(d, dir.path().join("s.isov"));
    job.pitch_um = Some(10.);
    run(&job, &Progress::none()).unwrap();
    assert_eq!(IsovFile::open(&job.output).unwrap().geometry.unit_um, 10.);

    let hd = dir.path().join("hd");
    write(&hd, "binned_outputs/square_002um/filtered_feature_bc_matrix.h5", "");
    write(&hd, "segmented_outputs/cell_segmentations.geojson", "");
    let hit = detect(&hd).unwrap();
    assert!(hit.cells.is_empty() && hit.warning.is_some());
    write(&hd, "binned_outputs/square_002um/spatial/tissue_positions.parquet", "");
    assert_eq!(detect(&hd).unwrap().cells.len(), 1);
}

#[test]
fn merfish_preserves_integer_ids_and_multipart_polygons_per_plane() {
    use arrow_array::{ArrayRef, BinaryArray, Int32Array, Int64Array, RecordBatch};
    use isov_core::metadata::Values;
    use parquet::arrow::ArrowWriter;
    use std::sync::Arc;

    fn polygon(x: f64) -> Vec<u8> {
        let mut wkb = vec![1, 3, 0, 0, 0, 1, 0, 0, 0, 4, 0, 0, 0];
        for v in [x, 0., x + 2., 0., x, 2., x, 0.] {
            wkb.extend(v.to_le_bytes());
        }
        wkb
    }
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    write(d, "detected_transcripts.csv", "gene,global_x,global_y\nA,2,1\n");
    let id = 3_686_783_900_002_100_006_i64;
    write(d, "types.csv", &format!("EntityID,kind\n{id},a\n{},b\n", id + 1));
    let path = d.join("cell_boundaries.parquet");
    let multi = [vec![1, 6, 0, 0, 0, 2, 0, 0, 0], polygon(-5.), polygon(0.)].concat();
    let single = polygon(7.);
    let batch = RecordBatch::try_from_iter([
        ("EntityID", Arc::new(Int64Array::from(vec![id, id + 1, id])) as ArrayRef),
        ("ZIndex", Arc::new(Int32Array::from(vec![0, 0, 1])) as ArrayRef),
        ("Geometry", Arc::new(BinaryArray::from(vec![multi.as_slice(), &single, &single])) as ArrayRef),
    ])
    .unwrap();
    let mut writer = ArrowWriter::try_new(fs::File::create(&path).unwrap(), batch.schema(), None).unwrap();
    writer.write(&batch).unwrap();
    writer.close().unwrap();
    let mut job = Job::new(d.to_owned(), d.join("s.isov"));
    job.cells.push(Layer::new(path));
    job.metadata.push(Metadata { path: d.join("types.csv"), layer: None });
    run(&job, &Progress::none()).unwrap();
    let f = IsovFile::open(&job.output).unwrap();
    for (layer, n) in [("cell_boundaries Z0", 3), ("cell_boundaries Z1", 1)] {
        let s = f.segmentation(layer).unwrap();
        assert_eq!(s.n_cells(), n);
        let Values::Category { labels, codes } = f.metadata(layer, "kind").unwrap() else { panic!() };
        for (i, code) in codes.iter().enumerate() {
            let second = i == 2;
            assert_eq!(s.cell_id(i as u64).unwrap(), (id + i64::from(second)).to_string());
            assert_eq!(labels[*code as usize], if second { "b" } else { "a" });
        }
        if n == 1 {
            assert_eq!(s.tile_origin_um, [0., 0.]);
        }
    }
}
