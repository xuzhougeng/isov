use std::fs::{self, File};
use std::io::Write;
use std::path::Path;

use isov_core::{IsovFile, Progress};
use isov_import::{Job, Layer, Platform, detect, run};
use serde_json::json;
use zip::{ZipWriter, write::SimpleFileOptions};

struct Fixture(ZipWriter<File>);

impl Fixture {
    fn new(dir: &Path, name: &str) -> Self {
        Self(ZipWriter::new(File::create(dir.join(name)).unwrap()))
    }

    fn entry(&mut self, key: &str, value: impl AsRef<[u8]>) {
        self.0.start_file(key, SimpleFileOptions::default()).unwrap();
        self.0.write_all(value.as_ref()).unwrap();
    }

    fn array(&mut self, key: &str, dtype: &str, shape: &[usize], chunks: &[usize], order: &str) {
        self.entry(
            &format!("{key}/.zarray"),
            json!({
                "zarr_format": 2, "shape": shape, "chunks": chunks, "dtype": dtype, "order": order,
                "compressor": {"id":"blosc"}, "filters": null
            })
            .to_string(),
        );
    }

    // A Blosc memcpy frame lets this test run without a native encoder.
    fn chunk(&mut self, key: &str, data: &[u8]) {
        let len = data.len() as u32;
        let mut block = vec![2, 1, 2, 1];
        for size in [len, len, len + 16] {
            block.extend(size.to_le_bytes());
        }
        block.extend(data);
        self.entry(key, block);
    }
}

fn u32s(values: &[u32]) -> Vec<u8> {
    values.iter().flat_map(|v| v.to_le_bytes()).collect()
}

fn floats(values: &[f32]) -> Vec<u8> {
    values.iter().flat_map(|v| v.to_le_bytes()).collect()
}

fn sample(dir: &Path, end: u32) {
    fs::write(
        dir.join("experiment.spatial"),
        r#"{"analysis_sw_version":"atera-1.1.1.0","pixel_size":0.25,"num_transcripts_high_quality":2}"#,
    )
    .unwrap();
    let mut z = Fixture::new(dir, "transcripts.zarr.zip");
    z.entry(
        ".zattrs",
        r#"{"major_version":6,"spatial_units":"micron","gene_names":["A","control"],"number_rnas":4}"#,
    );
    z.entry(
        "grid/.zattrs",
        r#"{"grid_keys":["1,1","-1,0"],"grid_number_objects":[0,4],"grid_size":10.0}"#,
    );
    z.entry("gene_category/.zattrs", r#"{"column_names":["control","is_gene"]}"#);
    z.array("gene_category", "|b1", &[2, 2], &[2, 2], "F");
    z.chunk("gene_category/0.0", &[0, 1, 1, 0]);
    z.array("grid/-1,0/gene_offset", "<u4", &[2, 2], &[2, 2], "C");
    z.chunk("grid/-1,0/gene_offset/0.0", &u32s(&[0, 3, 3, end]));
    z.array("grid/-1,0/quality_score", "<f2", &[4, 1], &[4, 1], "C");
    let qv: Vec<_> = [19., 20., 30., 40.]
        .iter()
        .flat_map(|&v| half::f16::from_f32(v).to_le_bytes())
        .collect();
    z.chunk("grid/-1,0/quality_score/0.0", &qv);
    z.array("grid/-1,0/location", "<f4", &[4, 3], &[2, 3], "F");
    z.chunk("grid/-1,0/location/0.0", &floats(&[-3., -2., 1., 2., 3., 4.]));
    z.chunk("grid/-1,0/location/1.0", &floats(&[-2., -1., 2., 3., 5., 6.]));
    z.array("grid/-1,0/overlaps_nucleus", "|u1", &[4, 1], &[4, 1], "C");
    z.chunk("grid/-1,0/overlaps_nucleus/0.0", &[0, 1, 0, 0]);
    z.array("grid/-1,0/cell_id", "<u4", &[4, 2], &[4, 1], "C");
    z.chunk("grid/-1,0/cell_id/0.0", &u32s(&[0, 1, u32::MAX, 0]));
    z.chunk("grid/-1,0/cell_id/0.1", &u32s(&[0, 7, u32::MAX, 0]));
    z.0.finish().unwrap();

    let mut c = Fixture::new(dir, "cells.zarr.zip");
    c.entry(
        ".zattrs",
        r#"{"major_version":6,"spatial_units":"microns","number_cells":1,"polygon_set_names":["cell","nucleus"]}"#,
    );
    c.array("cell_id", "<u4", &[1, 2], &[1, 2], "C");
    c.chunk("cell_id/0.0", &u32s(&[1, 7]));
    for (set, n) in [(0, 1), (1, 2)] {
        let path = |key: &str| format!("polygon_sets/{set}/{key}");
        c.array(&path("cell_index"), "<u4", &[n], &[n], "C");
        c.chunk(&path("cell_index/0"), &u32s(&vec![0; n]));
        c.array(&path("num_vertices"), "<i4", &[n], &[n], "C");
        c.chunk(&path("num_vertices/0"), &u32s(&vec![3; n]));
        c.array(&path("vertices"), "<f4", &[n, 6], &[n, 4], "C");
        c.chunk(&path("vertices/0.0"), &floats(&[-3., 1., -1., 1.].repeat(n)));
        c.chunk(&path("vertices/0.1"), &floats(&[-2., 3., 0., 0.].repeat(n)));
    }
    c.0.finish().unwrap();
}

#[test]
fn atera_folder_and_molecule_review() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    sample(dir, 4);
    let hit = detect(dir).unwrap();
    assert_eq!(hit.platform, Platform::Atera);
    assert!(hit.warning.as_deref().is_some_and(|w| w.contains("124")));
    assert!(hit.images.is_empty());
    assert_eq!(hit.cells, [dir.join("cells.zarr.zip")]);
    let mut job = Job::new(dir.into(), dir.join("sample.isov"));
    job.cells = hit.cells.into_iter().map(Layer::new).collect();
    job.transcript_metadata = true;
    run(&job, &Progress::none()).unwrap();
    let f = IsovFile::open(&job.output).unwrap();
    assert_eq!((f.n_records, f.total_count), (1, 2));
    assert_eq!(f.pixel_transform.unwrap().0, [0.25, 0., 0., 0., 0.25, 0.]);
    let t = f.transcripts.as_ref().unwrap().tile(0, 0).unwrap().unwrap();
    assert_eq!(t.x, [-2., -2.]);
    assert_eq!(t.y, [2., 2.]);
    assert_eq!((t.field(0, 0), t.field(1, 0)), ("-1,0/1", "-1,0/2"));
    assert_eq!((t.field(0, 1), t.field(1, 1)), ("4294967303", "UNASSIGNED"));
    assert_eq!((t.field(0, 2), t.field(0, 3), t.field(0, 4)), ("1", "4", "20"));
    let cells = f.segmentation("cells").unwrap();
    assert_eq!(cells.cell_id(0).unwrap(), t.field(0, 1));
    assert_eq!(
        cells.cells(0, 0, 0).unwrap().vertices,
        [[-3., 1.], [-1., 1.], [-2., 3.]]
    );
    let nuclei = f.segmentation("cells_nuclei").unwrap();
    assert_eq!(nuclei.n_cells(), 2);
    assert_ne!(nuclei.cell_id(0).unwrap(), nuclei.cell_id(1).unwrap());
    let plain = Job::new(dir.into(), dir.join("plain.isov"));
    run(&plain, &Progress::none()).unwrap();
    let f = IsovFile::open(&plain.output).unwrap();
    assert!(f.transcripts.is_none());
    assert_eq!(f.total_count, 2);
}

#[test]
fn reject_bad_offsets_wrong_experiment_and_layer_collisions() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    sample(dir, 5);
    let mut job = Job::new(dir.into(), dir.join("test.isov"));
    assert!(
        run(&job, &Progress::none())
            .unwrap_err()
            .to_string()
            .contains("offsets")
    );
    assert!(!job.output.exists());
    job.cells.push(Layer::new(dir.join("cells.zarr.zip")));
    job.cells.push(Layer {
        name: Some("cells_nuclei".into()),
        ..Layer::new(dir.join("fake.csv"))
    });
    fs::write(dir.join("fake.csv"), "").unwrap();
    let error = run(&job, &Progress::none()).unwrap_err();
    assert_eq!(
        error.downcast_ref::<isov_core::Problem>().unwrap().code,
        "duplicate_layer"
    );
    for (version, size) in [("other", 1.), ("atera-1.1.10.0", 1.), ("atera-1.1.1", 0.)] {
        fs::write(
            dir.join("experiment.spatial"),
            json!({"analysis_sw_version":version,"pixel_size":size}).to_string(),
        )
        .unwrap();
        assert!(detect(dir).is_err());
    }
}
