use std::collections::BTreeMap;

use rust_hdf5::H5File;
use isov_core::*;

struct Rng(u64);
impl Rng {
    fn next(&mut self, n: u32) -> u32 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 20) as u32 % n
    }
}

type Truth = BTreeMap<(u32, u32, u32), u64>;

fn geometry(tile_size: u32) -> Geometry {
    Geometry { unit_um: 0.5, origin_um: [0.0, 0.0], tile_size, spot_shape: SpotShape::Square, spot_um: 0.5 }
}

fn sample(path: &std::path::Path, tile_size: u32, sort_records: usize) -> Truth {
    let (w, h, genes) = (3000, 1900, 7);
    let mut rng = Rng(42);
    let mut b = Builder::new(path, "test", "s", geometry(tile_size)).unwrap().sort_records(sort_records);
    for g in 0..genes {
        b.add_gene(&format!("ENSG{g}"), &format!("Gene{g}"));
    }
    let mut truth = Truth::new();
    for i in 0..60_000u32 {
        // 基因 6 没有任何记录；少数位置计数很大，且位置有重复。
        let (g, x, y) = (rng.next(6), rng.next(w), rng.next(h));
        let (x, y) = if i % 5 == 0 { (x % 40, y % 40) } else { (x, y) };
        let c = if i % 997 == 0 { 70_000 } else { 1 + rng.next(3) };
        b.push(g, x, y, c).unwrap();
        *truth.entry((g, x, y)).or_default() += c as u64;
    }
    b.push(0, w - 1, h - 1, 1).unwrap();
    *truth.entry((0, w - 1, h - 1)).or_default() += 1;
    b.finish(&Progress::none()).unwrap();
    truth
}

fn check(tile_size: u32, sort_records: usize) {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("a.isov");
    let truth = sample(&path, tile_size, sort_records);
    let f = IsovFile::open(&path).unwrap();
    assert_eq!((f.width, f.height), (3000, 1900));
    assert_eq!(f.total_count, truth.values().sum::<u64>());
    assert_eq!(f.find_gene("gene3"), Some(3));
    assert_eq!(f.find_gene("ensg3"), Some(3));

    for g in 0..7 {
        let index = f.gene_index(g).unwrap();
        for level in 0..=f.top_level() {
            let side = tile_size << level;
            let mut want: BTreeMap<(u32, u32), u64> = BTreeMap::new();
            for ((gene, x, y), c) in &truth {
                if *gene == g {
                    *want.entry((x >> level, y >> level)).or_default() += c;
                }
            }
            let mut got = BTreeMap::new();
            for ny in 0..1900u32.div_ceil(side) {
                for nx in 0..3000u32.div_ceil(side) {
                    for b in f.bins(&index, level, nx, ny).unwrap() {
                        let key = (nx * tile_size + b.x as u32, ny * tile_size + b.y as u32);
                        assert!(got.insert(key, b.count as u64).is_none(), "duplicate bin");
                    }
                }
            }
            assert_eq!(got, want, "gene {g} level {level}");
        }
    }

    // 总表达图的每一层都与逐条相加一致。
    for l in 0..f.density_levels {
        let [w, h] = f.density_size(l).unwrap();
        let mut want = vec![0u64; (w * h) as usize];
        for ((_, x, y), c) in &truth {
            let s = f.density_base + l;
            want[((y >> s) * w + (x >> s)) as usize] += c;
        }
        for ty in 0..h.div_ceil(256) {
            for tx in 0..w.div_ceil(256) {
                let r = f.density_tile(l, tx, ty, 256).unwrap();
                for (i, v) in r.data.iter().enumerate() {
                    let (x, y) = (tx * 256 + i as u32 % r.width, ty * 256 + i as u32 / r.width);
                    assert_eq!(*v as u64, want[(y * w + x) as usize]);
                }
            }
        }
    }
}

#[test]
fn in_memory_sort_small_tiles() {
    check(256, usize::MAX >> 8);
}

#[test]
fn spilled_sort_small_tiles() {
    check(256, 5_000);
}

#[test]
fn spilled_sort_large_tiles() {
    check(1024, 7_000);
}

#[test]
fn images_and_segmentations_append_later() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("a.isov");
    sample(&path, 256, 100_000);

    let (w, h) = (1301usize, 1027usize);
    let px: Vec<u16> = (0..w * h).map(|i| ((i % w) * 3 + (i / w) * 5) as u16).collect();
    let affine = Affine([0.4, 0.1, 5.0, -0.1, 0.4, 130.0]);
    let file = H5File::open_rw(&path).unwrap();
    let mut img = create_image::<u16>(&file, "ssDNA", [w, h], 1, affine).unwrap();
    for rows in px.chunks(w * 100) {
        img.push_rows(rows).unwrap();
    }
    img.finish().unwrap();
    set_image_window(&file, "ssDNA", [0.0, 9000.0]).unwrap();
    assert!(create_image::<u8>(&file, "ssDNA", [4, 4], 1, affine).is_err(), "duplicate name");

    let mut rng = Rng(7);
    let mut seg = SegmentationWriter::new();
    let mut cells = BTreeMap::new();
    for i in 0..5000 {
        let (x, y) = (5.0 + rng.next(1400) as f32, 5.0 + rng.next(900) as f32);
        let pts = vec![[x - 4.0, y], [x, y - 3.0], [x + 4.0, y], [x, y + 3.0]];
        let mut closed = pts.clone();
        closed.push(pts[0]);
        cells.insert(format!("细胞{i}"), pts);
        seg.push(Polygon { id: format!("细胞{i}"), points: closed });
    }
    seg.push(Polygon { id: "bad".into(), points: vec![[1.0, 1.0], [2.0, 2.0]] });
    assert_eq!(seg.skipped(), 1);
    seg.write(&file, "vendor").unwrap();
    file.close().unwrap();

    let f = IsovFile::open(&path).unwrap();
    let info = f.images[0].clone();
    assert_eq!((info.width, info.height, info.channels, info.n_levels), (1301, 1027, 1, 3));
    assert_eq!(info.transform, affine);
    let t = f.image_tile(&info, 0, 2, 2, 512).unwrap();
    assert_eq!((t.width, t.height), (277, 3));
    let v = px[1025 * w + 1030] as f32;
    assert_eq!(t.data[(277 + 6) as usize], (v * 255.0 / 9000.0) as u8);

    let s = f.segmentation("vendor").unwrap();
    assert!((s.median_diameter_um - 2.0 * (24.0f64 / std::f64::consts::PI).sqrt()).abs() < 1e-3);
    assert_eq!(s.n_cells(), 5000);
    let mut seen = BTreeMap::new();
    for level in [0u32, 2] {
        seen.clear();
        for y in 0..(24 >> level) {
            for x in 0..(24 >> level) {
                let batch = s.cells(level, x, y).unwrap();
                for (i, r) in batch.start.windows(2).enumerate() {
                    let id = s.cell_id(batch.first_cell + i as u64).unwrap();
                    seen.insert(id, batch.vertices[r[0] as usize..r[1] as usize].to_vec());
                }
            }
        }
        assert_eq!(seen, cells);
    }
    // 没有存细胞中心的图层由顶点算出；写入 metadata 时存下的是同一组数。
    assert_eq!(f.segmentation_source("vendor"), None);
    let centers = f.cell_centers("vendor").unwrap();
    let id = s.cell_id(1234).unwrap();
    assert_eq!((centers.len(), centers[1234]), (5000, [cells[&id][1][0], cells[&id][0][1]]));
    drop((f, s));
    let file = H5File::open_rw(&path).unwrap();
    set_segmentation_source(&file, "vendor", "mask.tif").unwrap();
    metadata::write_metadata(&file, "vendor", &[("n".into(), metadata::Values::Continuous(vec![1.0; 5000]))]).unwrap();
    file.close().unwrap();
    let f = IsovFile::open(&path).unwrap();
    assert_eq!(f.cell_centers("vendor").unwrap(), centers);
    assert_eq!(f.segmentation_source("vendor").as_deref(), Some("mask.tif"));
    // 追加图层不影响已有表达。
    assert_eq!(f.genes.len(), 7);
}

#[test]
fn rejects_other_files() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("x.h5");
    H5File::create(&path).unwrap().close().unwrap();
    assert!(IsovFile::open(&path).is_err());
    assert!(IsovFile::open(&dir.path().join("missing")).is_err());
}

/// 三种空白要能区分，而且捕获点不能混进表达。
#[test]
fn capture_spots() {
    let dir = tempfile::tempdir().unwrap();
    for (tile_size, sort_records) in [(64, 1 << 20), (64, 1024), (1024, 1024)] {
        let path = dir.path().join(format!("c{tile_size}-{sort_records}.isov"));
        let mut b = Builder::new(&path, "test", "s", geometry(tile_size)).unwrap().sort_records(sort_records);
        b.add_gene("g", "G");
        b.push(0, 10, 10, 3).unwrap();
        // 左半在组织内，右半在组织外，x 为 50 的一列没有捕获点；重复登记不改变状态。
        for y in 0..100 {
            for x in (0..100).filter(|x| *x != 50) {
                let s = if x < 50 { Capture::InTissue } else { Capture::OutsideTissue };
                b.push_capture(x, y, s).unwrap();
                b.push_capture(x, y, s).unwrap();
            }
        }
        b.finish(&Progress::none()).unwrap();
        let f = IsovFile::open(&path).unwrap();
        assert_eq!((f.width, f.height, f.total_count, f.n_records), (100, 100, 3, 1));
        let at = |x: f64, y: f64| f.capture_at([(x + 0.5) * 0.5, (y + 0.5) * 0.5]).unwrap().unwrap();
        assert_eq!(at(10.0, 10.0), Some(Capture::InTissue));
        assert_eq!(at(20.0, 99.0), Some(Capture::InTissue));
        assert_eq!(at(70.0, 64.0), Some(Capture::OutsideTissue));
        assert_eq!((at(50.0, 20.0), at(500.0, 20.0), at(-9.0, 20.0)), (None, None, None));
        assert_eq!(f.capture_in([0.0, 0.0, 50.0, 50.0]).unwrap(), Some([5000, 4900, 0]));
        assert_eq!(f.capture_in([20.0, 10.0, 30.0, 15.0]).unwrap(), Some([100, 90, 0]));
    }
    let path = dir.path().join("none.isov");
    sample(&path, 64, 1 << 20);
    let f = IsovFile::open(&path).unwrap();
    assert!(f.capture.is_none() && f.capture_at([1.0, 1.0]).unwrap().is_none());
}
