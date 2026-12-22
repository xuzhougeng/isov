# iSOV: an out-of-core format and viewer for cross-platform inspection of cell segmentation in high-resolution spatial transcriptomics

[Author names]

[Affiliations and corresponding author]

## Abstract

Cell segmentation decides which cell each transcript belongs to, and its errors carry over into every later analysis of cell state. Looking at the raw signal next to the cell outlines is the most direct way to find such errors. In practice this is hard: each platform has its own files, a single chip can hold hundreds of millions of expression records, and many viewers are tied to one platform. We present iSOV, a single-file format for high-resolution spatial transcriptomics, with a desktop viewer designed for inspecting cell outlines against expression and stain evidence. iSOV stores native-resolution records in standard HDF5, ordered by gene and then by a space-filling curve, so that any zoom level of any gene is read from a small contiguous set of blocks. On simulated 1 cm² chips with 31–958 million records, import memory remained 0.60–0.62 GB, and a 303-million-record viewer opened its first complete view in 92 ms with 0.19–0.23 GB of working memory. On a real 143.7-million-record Stereo-seq file, iSOV imported 7.876 GB of GEF data in 22.12 s, used 399.7 MB of working memory and produced a 0.372 GB file; all 48 indexed region queries matched a direct GEF reader. A command-line tool with structured output gives scripts and AI agents the same access. These measurements establish a reproducible storage and access result, not a universal speed ranking across viewers.

## Introduction

High-resolution spatial transcriptomics now measures expression at or below the size of a cell, by sequencing on patterned arrays, as in Stereo-seq [1] and Visium HD [2], or by imaging single molecules, as in Xenium [3]. These platforms do not measure cells directly. Cells are drawn afterwards, by segmenting a stain image [4], the transcripts themselves [5,6], or both, or by grouping small capture squares [7].

Errors at this step are common and consequential. A re-analysis of several tissues and imaging platforms found that segmentation errors confound most downstream analyses of cellular state, including differential expression and ligand–receptor interactions, and often dominate the results [8]. Statistical methods can reduce the effect of misassigned transcripts [8,9], but they do not show where the outlines are wrong or why.

A person can often see this at once. If *CD3D* and *TRAC* signal forms a compact cluster around a small nucleus that has no outline, a T cell was missed. If the same cluster lies inside the outline of a large *EPCAM*-positive cell, two cells were merged. The judgement needs only three things in one coordinate system: expression at native resolution, the stain image and the outlines.

Several tools offer parts of this. Vendor viewers such as Xenium Explorer [10] and StereoMap [11] display outlines and expression for their own platforms. SpatialData defines a multiplatform format with lazy loading for general spatial omics analysis [12], and Sopa builds on it to process image-based assays from different vendors [13]. TissUUmaps 3 [14] and Vitessce [15] display large spatial data in the browser. Odon provides a native, out-of-core viewer for spatial proteomics and related image layers [16]. These are broad systems or platform-specific viewers. What we found missing is a narrow one: a tool that a biologist can open without programming, that treats array-based and imaging-based data alike, and that keeps the current view independent of the full chip size.

Here we describe iSOV (Integrative Spatial Omics Viewer), a file format and its viewer. We deliberately limited the software to one task. It does not segment, edit outlines, reassign transcripts or score quality. It places the evidence together, quickly and without altering it, and leaves the decision to the person.

## Results

### One file for all platforms

iSOV stores one sample in one standard HDF5 file (Fig. 1a). Importers read Stereo-seq GEM and GEF files, Visium HD output folders, matrix-and-position folders such as those of BMK S3000, and transcript tables such as those of Xenium. Stain images and cell outlines can be imported at the same time or added later. Outlines may come from label or binary masks, GeoJSON, cellbin GEF files or vertex tables, so the output of any segmentation method that writes one of these can be checked.

All layers share one coordinate system in micrometres. Expression is kept at native resolution on an integer lattice. The size and shape of the capture unit are stored with the data: a 2 µm square holding three molecules is drawn as a square and is never shown as three exact positions. Nothing after import depends on the platform.

![Figure 1](figures/figure1.png)

**Figure 1. iSOV format.** **a**, Data from different platforms are imported once into one file, which the viewer and the command line read directly from disk. **b**, Expression records are sorted by gene, then by the Z (Morton) order of 256 × 256 tiles, then by position. Tiles inside any quadtree node (shaded) are consecutive, so the records of one gene in that node form one contiguous range. **c**, The same position at three zoom levels, drawn by the command-line tool from a simulated Stereo-seq sample. Grey, nuclear stain; white lines, supplied cell outlines.

### Reading any zoom level as one range

A viewer must answer two kinds of request: one gene over the whole slide, and one gene in a small window. Sorting by gene serves the first and sorting by position serves the second. iSOV serves both with one copy of the data. Records are sorted by gene, then by the Morton code [17] of their tile, then by position in the tile (Fig. 1b). In this order the tiles of every quadtree node are consecutive. The records of a gene within any node, from a single tile to the whole slide, are therefore one contiguous range, found by two binary searches in a small gene-by-tile index.

Coarser levels are summed while reading instead of being stored. Only the total expression of all genes, which has no such shortcut, and the images are stored as pyramids. The viewer requests the tiles in view, reads them in background threads and keeps at most 256 MB in its cache.

### The same scene on four platforms

To test that the importers preserve the data, we simulated one tissue in which small T cells lie between large epithelial cells, and wrote it in the native files of four platforms using independent Python libraries. After import, every record matched the simulated truth, with positions from irregular arrays and molecules rounded to the 0.1 µm lattice. A separate reader written only from the format specification returned the same values (Table 1).

**Table 1. Import of simulated data in vendor formats.** Molecule counts equal the applicable ground truth in every case. Record counts are the number of distinct gene-position entries after quantisation and aggregation. Xenium transcripts below Q20 are removed on import, as intended.

| Input | Records | Molecules | Cells | Outline check |
|---|---|---|---|---|
| Stereo-seq GEM + mask | 153,758 | 154,737 | 1,455 | 98.4% of mask pixels agree |
| Stereo-seq GEF + cellbin GEF | 153,758 | 154,737 | 1,455 | centres within 0.34 µm |
| Visium HD + GeoJSON | 141,882 | 154,737 | 1,455 | centres within 0.01 µm |
| BMK S3000 | 127,552 | 154,737 | – | – |
| Xenium + vertex table | 139,247 | 139,276 | 1,455 | centres within 0.01 µm |

In this simulation the supplied segmentation omits the T cells. The omission is visible in the same way on all four platforms, although the capture units range from single molecules to 2.5 µm spots (Fig. 2a–d). Other common errors leave equally distinct traces (Fig. 2e–h). When a neighbour absorbs a T cell, one outline contains two nuclei and two sets of markers. When two similar cells are merged, the markers agree but the stain shows two nuclei. When outlines are shifted against the expression, signal and nuclei leave their outlines on the same side throughout the field. Neither layer is enough alone: the merged pair is recognised by the stain, and the cell type of the absorbed cell only by its markers.

![Figure 2](figures/figure2.png)

**Figure 2. What a person sees when segmentation is wrong.** All panels show the same 60 × 60 µm field of one simulated tissue, drawn by the command-line tool. **a–d**, The scene as measured by four platforms, with outlines that omit the T cells. **e–h**, Four sets of outlines on the Stereo-seq data: correct (**e**), T cell absorbed by the nearest epithelial cell (**f**), pairs of epithelial cells merged (**g**) and all outlines shifted by 5 µm (**h**).

### Memory and speed at chip scale

We measured performance on simulated Stereo-seq chips of 20,000 × 20,000 positions with 25,000 genes and 31 to 958 million records, on a computer with an Apple M6 processor and 24 GB of memory. Files were in the operating system's cache, so the times exclude the delay of a cold disk.

Peak memory during import was 0.60 GB for 31 million records and 0.62 GB for 958 million (Fig. 3a). Import time rose from 1.8 s to 35.3 s (Fig. 3b). With 303 million records, a 20,000 × 20,000 pixel stain image and one million outlines, import took 21.0 s and 0.82 GB and produced a file of 1.39 GB.

Opening an iSOV file took a median of 3 ms at every size. At 303 million records, reading one gene over the whole slide took a median of 3.7 ms for the ten most abundant genes and 0.3 ms for 100 genes spread over the remaining abundance range. The slowest read, a gene with 20 million records, took 44 ms. In the viewer, the first complete view with three genes, stain and outlines appeared 92 ms after start-up for the whole slide and 59 ms for a 90 µm field (medians of three runs). Peak memory of the viewer was 0.19–0.23 GB. During scripted panning and zooming over areas not shown before, the viewer drew 60 frames per second, the refresh rate of the display, and missed no refresh in three runs. With vertical synchronisation switched off it drew 240–300 frames per second.

To separate the effect of the layout from that of the software, we read 100 × 100 µm windows of 37 unique genes using the same Python library from iSOV, from the vendor GEF file, and from the GEF file after loading it into memory. The 37 genes were selected from 40 logarithmic abundance-rank targets after integer-rank duplicates were removed. All three returned identical counts. GEF is already sorted by gene, but a small window still requires reading the whole gene. iSOV needed a median of 1.2 ms and at most 2.8 ms; GEF needed 5.8 ms and up to 343 ms (Fig. 3c). The difference was large for abundant genes and small for rare ones, whose records fill only one or two compressed chunks in either file. Loading into memory made reads of rarer genes faster than iSOV, at a cost of 5.8 s of waiting and 2.9 GB, against 50 MB for iSOV (Fig. 3d).

![Figure 3](figures/figure3.png)

**Figure 3. Memory and speed on simulated chips.** **a**,**b**, Peak memory and time for importing expression from GEF (medians of three runs). **c**, Time to read one gene in a 100 × 100 µm window at 303 million records, for 37 unique genes from the most to the least abundant. **d**, Peak memory of the process that made these 37 reads, and the time before the first read was possible. In **c** and **d**, all approaches used h5py, and the GEF file was written with the same chunk size as iSOV (65,536 records).

### A viewer with one purpose, and a command line for agents

The iSOV viewer (Fig. 4) opens raw vendor files through an import dialog that recognises the platform, so no command line is needed. The user enters one or more genes and moves freely between the whole slide and single cells. Holding the space bar hides the outlines, so that the signal can first be judged without them. Pointing at a cell highlights it and gives its identifier. When expression is merged for display, the bin size is shown on screen.

![Figure 4](figures/figure4.png)

**Figure 4. The iSOV viewer.** T cell markers (*CD3D*, *CD3E*, *TRAC*) form clusters around three small nuclei that have no outline. Simulated Stereo-seq data.

The companion program `isov` offers the same reading functions to scripts and AI agents. Every command returns one JSON object, reports progress and errors as separate JSON lines, and never waits for input. Errors include a stable code and a hint on how to fix them; for example, describing a folder of raw data returns the import command that fits it. An agent can thus prepare files, list candidate positions and draw them, and then hand the same position to a person in the viewer. The final judgement remains human.

### Application to real tissue

We next tested the importer and indexed reader on two real vendor example datasets. These experiments were designed to test data preservation and access behaviour. They were not a human reader study and did not estimate the rate at which users find segmentation errors.

The Stereo-seq mouse small-intestine example contained 143,677,440 expression records, 28,343 genes and 152,744,747 total UMIs in a 7.876 GB `tissue.gef` file. On Windows 11 with an Intel Core i9-13900K and 32 logical processors, import took 22.12 s, peaked at 399.7 MB of working-set memory and produced a 372.4 MB `.isov` file. The first settled 1,000 µm viewer view with three genes appeared in 211 ms and used 342.6 MB of working-set memory. Across 48 fixed 100 µm region queries for six genes, all UMI totals matched the direct GEF reader. The iSOV reader had a 1.10 ms median region time and a 2.95 ms 95th percentile, compared with 0.46 ms and 22.88 ms for the direct GEF reader. The direct reader was faster for some sparse genes, whereas the indexed layout reduced the long tail and the time for abundant genes. The operating-system cache was not flushed.

The real Xenium lymph-node example contained 708,983 cells and 4,624 targets in the Human 5K Preview Panel. iSOV imported 232,650,139 source rows in 97.25 s. Of these, 202,256,437 transcript rows met the QV ≥ 20 filter and were represented by 202,173,739 indexed expression records after gene-position aggregation. All 9,412 imported gene totals matched. Xenium Explorer 4.1.1 rendered the image and cell layers and recognised the 4,624-gene panel. One warm recent-file reopen was visible in 375 ms. StereoMap 4.3.1.499 opened the same real Stereo-seq GEF, showed its visual shell in 1.334 s and displayed the tissue heatmap and gene table by 6.334 s in one run. Odon 0.1.5 registered the Xenium folder but could not open the tested Zarr or OME-TIFF layers because the files lacked the multiscale or OME-plane metadata expected by that workflow. These vendor-viewer observations are compatibility results and single-run timings, not matched speed rankings.

## Discussion

iSOV rests on two choices. The first is to separate the platform from everything that follows import, which makes one viewer sufficient for array-based and imaging-based data. The second is an order of records that serves whole-slide and single-cell views from one copy, which keeps files compact and reading simple. Neither sorting by gene nor Morton order is new. Their combination fits this task because viewing is always per gene and per window.

We kept the function narrow on purpose. Automated quality scores depend on assumptions about what a correct cell looks like, and those assumptions may fail in the same places as the segmentation. Visual inspection uses evidence that the segmentation method may not have used. It is also limited: it is subjective, it cannot cover a whole chip, and it depends on genes that mark the cells of interest. It should be seen as a check on samples of the tissue, best done on randomly chosen fields and by more than one person.

This study has clear limits. The simulated tissue has regular cells and a clean stain, so it does not represent the full variability of real tissue. The real-data measurements used one Windows 11 computer, and the operating-system cache was not flushed for the Stereo-seq storage benchmark. The Xenium Explorer and StereoMap measurements were single GUI observations. Process memory was unavailable for the vendor viewers, SpatialData was installed but no matched conversion benchmark was run, and Odon did not reach a successful view on the tested native Xenium folder. We have not measured how accurately or how quickly people find segmentation errors with the viewer. A reader study with blinded fields, multiple annotators and a defined comparator remains necessary for that claim.

The software has limits too. iSOV does not store cell-by-gene matrices and is not meant to replace analysis formats. Outlines derived from masks are simplified within 0.75 pixel, with touching cells sharing the same simplified border. Positions from imaging platforms and irregular arrays are rounded to 0.1 µm. Three-dimensional data and JPEG 2000 images are not supported.

## Methods

### File format

iSOV is an HDF5 file that uses only the built-in shuffle and deflate filters (level 4). Positions are non-negative integers on a lattice with spacing `unit_um`: 0.5 µm for Stereo-seq, 2 µm for Visium HD and 0.1 µm for irregular arrays and molecules. The lattice is divided into tiles of 256 × 256 units, or 1,024 × 1,024 for the 0.1 µm lattice. Each record stores its position in the tile (16 or 32 bits) and a count (8 bits) in two arrays with chunks of 65,536 records. Larger counts are split over several records, which readers sum. For each non-empty combination of gene and tile, an index stores the Morton code of the tile and the number of records. Outlines are polygons in micrometres, sorted by the Morton code of the tile that contains the cell centre. Images are stored as pyramids of 512 × 512 pixel chunks with an affine transform from pixels to micrometres. Where the platform lists its capture units (Visium HD and matrix-and-position folders), the file also holds the list of capture positions, each marked as inside tissue, outside tissue or unknown, so that a position without signal can be told apart from a position without a capture unit. Stereo-seq files contain only non-zero records and molecule tables have no capture units, so these files carry no such list. The full specification accompanies the source code.

### Import

Records are sorted externally. Up to 24 million records of 16 bytes are held in memory, sorted and written to temporary files, which are then merged. Total expression is accumulated in row bands from a temporary file. Images and masks are read in strips. The output is written under a temporary name and renamed when complete, so an interrupted import leaves no partial file that looks valid. For Visium HD, the registration of the stain image is fitted from the positions of the capture squares in the Space Ranger output. For BMK S3000, the unit of the position table is not documented publicly. We derive it from the median distance between neighbouring spots and the known spot spacing (3.5 µm by default, adjustable) [18]. This assumption should be checked against a vendor sample before making quantitative claims about BMK coordinates. Xenium transcripts with a quality value below 20 are removed. Outlines are traced along pixel edges of label masks. Each border is split where three or more regions meet, and each segment is simplified with the Douglas–Peucker algorithm at a tolerance of 0.75 pixel.

### Display

For a given zoom, the expression level is chosen so that one bin covers at least 1.5 screen pixels. Marks have the size of the capture unit or bin, with a minimum radius of 2 pixels. Opacity increases with the square root of the count and has a lower bound, so single molecules stay visible. While a tile is loading, the corresponding part of a coarser tile is shown. Outlines are drawn when the median cell covers at least 8 pixels. The command-line renderer follows the same rules.

### Implementation and tests

The software is written in Rust and needs no separately installed libraries, including HDF5. Graphics use the native interface of each operating system through wgpu. Automated tests compare tile reads at every zoom level with brute-force sums over random data, and run the viewer from import through gene selection to pixel checks of the drawn image. Vendor files for the tests in Table 1 were generated with h5py, pyarrow, tifffile and SciPy.

### Simulated tissue

The tissue measures 600 × 600 µm. Epithelial cells (radius 6.2–7.2 µm) lie on a jittered 15 µm grid, and one in eleven positions holds a small T cell (radius 2.6–3.1 µm) instead. T cells express *CD3D*, *CD3E*, *TRAC* and *CD247*; epithelial cells express *EPCAM*, *KRT8* and *KRT19*. Positions are uniform within each cell. The vendor outlines contain only the epithelial cells, enlarged by about 2 µm.

### Benchmarks

For the simulated benchmark, chips had one million cells on a jittered 10 µm grid inside an elliptical tissue and log-normal gene abundance. Peak memory is the peak memory footprint reported by `/usr/bin/time` on macOS, except in Fig. 3d, where it is the maximum resident set size of the Python process. Viewer times run from initialisation of the application to the first frame in which all requested tiles are present, and do not include process launch. Forty logarithmic abundance-rank targets yielded 37 unique integer ranks for Fig. 3c, and each selected gene was read in a different random window. Frame rates were measured with the 303 million record chip, three genes, the stain and the outlines, in a maximised window (canvas of 1,648 × 947 pixels) on a 1,920 × 1,080 display at 60 Hz. The viewer moved the view by itself for 6 s in each of four phases: panning at whole-slide scale, at 1 µm per pixel and at 0.1 µm per pixel, and zooming from the whole slide to 0.1 µm per pixel and back. It recorded the interval between frames, and a frame longer than 25 ms counted as a missed refresh.

For the real-data benchmark, we used the `tissue.gef` Stereo-seq mouse small-intestine example and a real Xenium lymph-node example on Windows 11 with an Intel Core i9-13900K and 32 logical processors. The direct GEF baseline used the same `h5py` version as the iSOV reader, read the complete gene slice and then filtered coordinates. Both readers used six genes selected by abundance rank, eight deterministic 100 µm boxes, three fresh-reader repetitions and half-open bounds aligned to the native 0.5 µm grid. Import, viewer and indexed-reader measurements were recorded separately. The benchmark scripts and JSON results are included with the source code.

## Data and code availability

Source code, the format specification, simulated fixtures, benchmark scripts and machine-readable results are available at https://github.com/xuzhougeng/isov. The real-data results are in `docs/paper/data/`, and the main report is `docs/paper/benchmark.md`. The derived Atera breast-cancer crop is provided under CC BY 4.0 and identifies the 10x Genomics source dataset at https://www.10xgenomics.com/datasets/atera-wta-ff-human-breast-cancer. The full Stereo-seq and Xenium vendor example datasets used for the Windows benchmark are not redistributed in this repository and should be obtained from their respective vendor download pages. The code is released under the MIT License. The repository does not yet have an archival DOI, which should be added before the final version of the preprint.

## Acknowledgements, author contributions and competing interests

Acknowledgements, author contributions and the disclosure of any AI-assisted writing or coding should be completed by the authors before submission. The authors declare no competing interests unless stated otherwise.

## References

1. Chen A, Liao S, Cheng M, et al. Spatiotemporal transcriptomic atlas of mouse organogenesis using DNA nanoball-patterned arrays. Cell 2022;185:1777–1792.e21. https://doi.org/10.1016/j.cell.2022.04.003
2. Oliveira MF, Romero JP, Chung M, et al. High-definition spatial transcriptomic profiling of immune cell populations in colorectal cancer. Nat Genet 2025;57:1512–1523. https://doi.org/10.1038/s41588-025-02193-3
3. Janesick A, Shelansky R, Gottscho AD, et al. High resolution mapping of the tumor microenvironment using integrated single-cell, spatial and in situ analysis. Nat Commun 2023;14:8353. https://doi.org/10.1038/s41467-023-43458-x
4. Stringer C, Wang T, Michaelos M, et al. Cellpose: a generalist algorithm for cellular segmentation. Nat Methods 2021;18:100–106. https://doi.org/10.1038/s41592-020-01018-x
5. Petukhov V, Xu RJ, Soldatov RA, et al. Cell segmentation in imaging-based spatial transcriptomics. Nat Biotechnol 2022;40:345–354. https://doi.org/10.1038/s41587-021-01044-w
6. Jones DC, Elz AE, Hadadianpour A, et al. Cell simulation as cell segmentation. Nat Methods 2025;22:1331–1342. https://doi.org/10.1038/s41592-025-02697-0
7. Polański K, Bartolomé-Casado R, Sarropoulos I, et al. Bin2cell reconstructs cells from high resolution Visium HD data. Bioinformatics 2024;40:btae546. https://doi.org/10.1093/bioinformatics/btae546
8. Mitchel J, Gao T, Petukhov V, Cole E, Kharchenko PV. Impact and correction of segmentation errors in spatial transcriptomics. Nat Genet 2026;58:434–444. https://doi.org/10.1038/s41588-025-02497-4
9. Yang Y, DePasquale E, Adeleke D, et al. MisTIC: missegmented transcript inference correction for improved spatial transcriptomics analysis. bioRxiv 2025. https://doi.org/10.64898/2025.12.11.693759
10. 10x Genomics. Xenium Explorer. https://www.10xgenomics.com/support/software/xenium-explorer/latest
11. STOmics. StereoMap user manual. https://stereotoolss-organization.gitbook.io/stereomap-user-manual
12. Marconato L, Palla G, Yamauchi KA, et al. SpatialData: an open and universal data framework for spatial omics. Nat Methods 2025;22:58–62. https://doi.org/10.1038/s41592-024-02212-x
13. Blampey Q, Mulder K, Gardet M, et al. Sopa: a technology-invariant pipeline for analyses of image-based spatial omics. Nat Commun 2024;15:4981. https://doi.org/10.1038/s41467-024-48981-z
14. Pielawski N, Andersson A, Avenel C, et al. TissUUmaps 3: improvements in interactive visualization, exploration, and quality assessment of large-scale spatial omics data. Heliyon 2023;9:e15306. https://doi.org/10.1016/j.heliyon.2023.e15306
15. Keller MS, Gold I, McCallum C, et al. Vitessce: integrative visualization of multimodal and spatially resolved single-cell data. Nat Methods 2025;22:63–67. https://doi.org/10.1038/s41592-024-02436-x
16. Coulton A, McGranahan N. Odon: an ultra-fast viewer for spatial proteomics. Bioinformatics 2026;42:btag514. https://doi.org/10.1093/bioinformatics/btag514
17. Morton GM. A computer oriented geodetic data base and a new technique in file sequencing. IBM Ltd, Ottawa; 1966.
18. BMKGENE. BMKMANU S3000 spatial transcriptome. https://bmkgene.com/bmkmanu-s3000-spatial-transcriptome-product
