# Benchmark comparison

This page records a real-data storage benchmark and separates it from the software capability comparison. Numbers below were measured on Windows 11 with an Intel Core i9-13900K and the release binaries built from this repository. The machine had 32 logical processors. The operating-system file cache was not flushed between runs.

## Real-data storage benchmark

The input was `tissue.gef` from the Stereo-seq mouse small-intestine example. It contains 143,677,440 expression records, 28,343 genes and 152,744,747 total UMIs. The 7.876 GB GEF was imported into iSOV in 22.12 s. The import process peaked at 399.7 MB working-set memory and produced a 0.372 GB `.isov` file.

| Measurement | iSOV | GEF baseline | Relative result |
|---|---:|---:|---:|
| Metadata open, median | 6.04 ms | 12.08 ms | 2.0× faster |
| 100 µm ROI reads, median over all queries | 1.10 ms | 0.46 ms | GEF faster for sparse genes |
| 100 µm ROI reads, p95 | 2.95 ms | 22.88 ms | 7.8× lower tail latency |
| Sum of six per-gene median ROI times | 8.86 ms | 27.33 ms | 3.1× lower |
| Most abundant gene, `mt-Co1` | 1.95 ms | 22.39 ms | 11.5× lower |

The GEF baseline is a direct `h5py` reader that reads the complete gene slice and then filters coordinates. The iSOV reader uses its gene and spatial block indexes to read only intersecting blocks. Both readers used the same `h5py` version, six genes selected by abundance rank, eight deterministic 100 µm ROIs, three fresh-reader repetitions and half-open bounds aligned to the native 0.5 µm grid. All 48 UMI totals matched exactly.

The benchmark script and raw result are [`tests/bench/compare_real.py`](../../tests/bench/compare_real.py) and [`data/real_gef_compare.json`](data/real_gef_compare.json). The import and viewer measurements were recorded separately because they involve the iSOV binary and GPU window lifecycle rather than a directly equivalent Python reader. On the same machine, the viewer reported its first settled 1,000 µm view in 211 ms with a 342.6 MB peak working set.

## Comparison with existing software

The table distinguishes a measured result from a documented capability. A row marked **not measured** must not be read as a speed ranking. The SpatialData Python stack is installed and import-checked, but it has not yet been run on a matched converted dataset. Odon and StereoMap are installed and were exercised with the real Xenium folder and Stereo-seq GEF respectively. Most comparison tools cannot open this GEF without a conversion step. The exact setup state is recorded in [`benchmark-tools.md`](benchmark-tools.md).

| Tool or baseline | Primary storage and workflow | Same-data benchmark status | What the result can support |
|---|---|---|---|
| **iSOV** | Native `.isov` HDF5 after importing GEF, GEM, Visium HD, Xenium, Atera or transcript tables. Desktop review of expression, stains, segmentation and optional molecule metadata | **Measured**. 22.12 s import, 399.7 MB import peak, 372.4 MB file, 211 ms first settled 1,000 µm view, and indexed ROI reads above | Real-data import, storage, and indexed access on this machine |
| **GEF / direct GEF reader** | Stereo-seq GEF HDF5. The measured baseline reads a complete gene slice with `h5py`, then filters coordinates | **Measured**. Same real GEF, same 48 ROIs, same Python/HDF5 stack | A controlled storage-layout baseline, rather than a GUI benchmark |
| **SpatialData + napari-spatialdata** | Python framework and napari plugin built around SpatialData and OME-NGFF, with GeoJSON and Parquet elements | **Not measured**. The stack is installed and import-checked, but a matched conversion was not run and direct GEF input is not part of this run | A future conversion benchmark covering import, peak memory, first view and ROI latency |
| **Odon** | Rust desktop viewer for OME-Zarr imagery and object overlays, with documented Xenium workflows | **Compatibility check measured**. The Xenium folder registered three Zarr ROIs, but each Zarr open reported missing `multiscales`; the morphology TIFF reported a missing OME plane. | Odon was installed and responsive. No successful view was available for FPS or speed ranking |
| **Xenium Explorer** | Vendor viewer for Xenium output | **Partially measured** on the real Xenium lymph-node sample. The panel and rendered layers were verified, and one warm recent-file reopen was 375 ms. | Native Xenium GUI behavior on this machine. RSS, cold start and frame-rate measurements remain unavailable |
| **Loupe Browser** | Vendor viewer for supported 10x outputs | **Excluded by scope** | No Loupe result is included in this benchmark |
| **StereoMap** | Vendor viewer for Stereo-seq data | **Measured** on `tissue.gef`. The visual shell appeared in 1.334 s and the tissue heatmap plus gene table were verified by 6.334 s in one run | Real Stereo-seq GUI loading and rendering on this machine. RSS, cold start and FPS remain unreported |

The public references for the capability rows are [SpatialData](https://github.com/scverse/spatialdata), [napari-spatialdata](https://github.com/scverse/napari-spatialdata), [Odon](https://github.com/alexcoulton/odon), [Xenium Explorer](https://www.10xgenomics.com/support/software/xenium-explorer) and [Loupe Browser](https://www.10xgenomics.com/support/software/loupe-browser). These references establish documented input scope. They do not provide a same-machine performance result for this Stereo-seq GEF.

The table is also available as a machine-readable [CSV](data/benchmark_matrix.csv) for manuscript tables and downstream analysis.

### Real Xenium viewer check

Xenium Explorer 4.1.1 opened the real `Xenium_Prime_Human_Lymph_Node_FFPE/experiment.xenium` sample. The sample is a 708,983-cell Human Lymph Node Reactive FFPE region with 4,624 targets in the Xenium Human 5K Preview Panel. Images and cell boundaries rendered, and the Transcripts panel reported all 4,624 panel genes. A single warm recent-file reopen became visible in 375 ms after relaunching the application. This is a user-interface observation, not a cold-start average.

The exact two gene queries tested in the GUI, `MALAT1` and `CD3D`, returned `Nothing matches that query`. The observation is retained because it is relevant to reproducibility. It does not establish that either gene is absent from the source data because the panel metadata and GUI search namespace may differ.

The same sample imported into iSOV in 97.25 s and produced a 758,000,876-byte `.isov` file containing 202,173,739 indexed expression records. The source contained 202,256,437 transcript rows with QV ≥ 20. After gene-position aggregation, these rows occupied 202,173,739 records in the `.isov` file. The importer omitted 30,393,702 transcripts with QV below 20. All 9,412 gene totals matched the imported totals. Xenium Explorer RSS and a cold-start time were unavailable from the current Windows session, so no memory ranking is reported. The machine-readable record is [`data/xenium_explorer_benchmark.json`](data/xenium_explorer_benchmark.json).

### Odon and StereoMap checks

StereoMap 4.3.1.499 opened the real 7.876 GB Stereo-seq `tissue.gef`. The visual shell appeared in 1.334 s after confirming the file, and the spatial heatmap and gene table were visible by 6.334 s. The table exposed `mt-Co1`, `mt-Co3`, `Malat1` and other genes with their MIDs and E10 values. Because the input was a raw GEF, its Dataset info panel reported no `.stereo` metadata. This is a single GUI run and does not include RSS or frame-rate sampling.

Odon 0.1.5 registered the real Xenium directory as three Zarr ROIs named `cell_groups`, `cells.zarr` and `transcripts.zarr`. Opening each ROI reported `no multiscales found in dataset attributes`. Opening `morphology.ome.tif` reported `could not find OME plane Z=0, T=0 in TIFF IFD groups`. Odon therefore supplies a useful compatibility finding for this native sample, while no successful view was available for a performance comparison. The complete record is [`data/vendor_viewer_benchmark.json`](data/vendor_viewer_benchmark.json).

### Reproducible cross-tool protocol

For each tool that can open a matched native dataset, record cold-cache and warm-cache first view, peak resident memory, ten fixed 100 µm ROIs, and frame rate during a fixed pan and zoom trace. Use the same Windows machine and repeat each case three times. Keep conversion time and native-viewer time in separate columns. This prevents a format conversion from being mistaken for viewer performance and keeps the direct GEF baseline comparable with the indexed iSOV reader.

## Interpretation for the manuscript

The strongest current statement is that iSOV's indexed layout reduces tail latency and repeated access to abundant genes on a real 143.7-million-record Stereo-seq file, while sparse-gene median latency can favor a direct GEF slice read. The present evidence does not support a universal claim that iSOV is faster than every GUI or framework.

For a submission-quality cross-tool result, use one matched dataset per platform and report cold-cache and warm-cache first view, peak RSS, ten fixed ROIs, frame rate during a fixed pan and zoom trace, and import time. Keep the GEF baseline, SpatialData reader, Odon and each vendor viewer in separate rows when a tool cannot open the same native input.
