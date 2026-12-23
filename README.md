<div align="center">

# iSOV

**See raw expression, nuclear stain and cell outlines together, and tell at a glance whether the segmentation is right.**

Stereo-seq, Visium HD, BMK S3000 and Xenium: one file format, one viewer.<br>
Hundreds of millions of records, open in milliseconds on a laptop.

[Download](https://github.com/xuzhougeng/isov/releases/latest) ·
[Get started](#get-started-in-two-minutes) ·
[For agents](#for-agents) ·
[Docs](docs/index.html) ·
[中文](README.zh-CN.md)

![macOS](https://img.shields.io/badge/macOS-12%2B%20Apple%20silicon-1F5FBF)
![Windows](https://img.shields.io/badge/Windows-10%20%2F%2011%20x64-1F5FBF)
![Rust](https://img.shields.io/badge/Rust-1.92%2B-B7410E)
![HDF5](https://img.shields.io/badge/format-standard%20HDF5-2EA44F)

<img src="docs/images/zoom.webp" width="760" alt="Zooming from a wide field into a T cell that has no outline">

<sub>Pink: T cell markers CD3D + CD3E + TRAC. Green: EPCAM. White: cell outlines. The zoom stops at a T cell that has no outline.<br>This animation uses simulated data. Try the <a href="examples/atera">real Atera breast cancer example</a> below.</sub>

</div>

## When segmentation is wrong, so is everything after it

Segmentation decides which cell each transcript belongs to. Miss one T cell, and its CD3D is lost or credited to the
epithelial cell next door. Clustering, annotation and differential expression inherit the error, and it is
hard to notice from the expression matrix alone.

In the raw signal, you can often see it at once:

![The same missed cell on four platforms, then correct, absorbed, merged and shifted outlines](docs/paper/figures/figure2.png)

<sub>Top: the same missed T cell as measured by four platforms. Bottom: correct outlines, a T cell absorbed by its neighbour, two cells merged, all outlines shifted by 5 µm.</sub>

iSOV does this one thing. It puts the evidence side by side, quickly and faithfully, and leaves the judgement to you.

## Why iSOV

- **No waiting.** A chip with 300 million records opens in 3 ms and zooms at 60 frames per second.
- **No workstation.** Data stays on disk and only the current view is read. Importing 958 million records peaks at 0.62 GB of memory.
- **Any platform.** Import once into one `.isov` file. Everything after that works the same way.
- **No code.** Download, open, drop your file into the window. No Python, no Conda.
- **Honest display.** A 2 µm square is drawn as a 2 µm square. When spots are merged for display, the screen says so.
- **No lock-in.** `.isov` is standard HDF5. Read it with `h5py`; the [specification](docs/index.html#format) includes working code.

## Get started in two minutes

**1. Install.** Download from [Releases](https://github.com/xuzhougeng/isov/releases/latest):

| System | File | How to install |
|---|---|---|
| macOS 12 or later, Apple silicon | `iSOV-<version>-macos-arm64.dmg` | Open it and drag iSOV to Applications |
| Windows 10 / 11, 64-bit | `iSOV-<version>-windows-x64.zip` | Extract the whole folder and double-click `isov-viewer.exe` |

<details>
<summary><b>Blocked by the system on first launch?</b></summary>

The packages are not code-signed yet, so you have to allow the app once:

- macOS: right-click the app in Finder and choose Open. On macOS 15 or later, go to System Settings → Privacy & Security and click Open Anyway.
- Windows: choose More info, then Run anyway.

</details>

**2. Import.** Drop your raw data into the window. The platform is recognised automatically, and you import each dataset only once.

**3. Look.** Type a few marker genes, zoom in, and look for tight clusters of signal with no outline around them.

<img src="docs/images/missed.en.png" alt="The iSOV viewer: three clusters of T cell signal, none of them with an outline">

The interface is in English or Chinese. It follows your system language, and you can switch it at the top of the window.

<details>
<summary><b>No data at hand? Generate a simulated sample</b></summary>

You need [uv](https://docs.astral.sh/uv/) and a checkout of this repository. This writes raw files of all four platforms to `demo-data`:

```bash
uv run --with h5py,numpy,pandas,pyarrow,tifffile,scipy,imagecodecs tests/interop/make.py demo-data
```

Then drop `demo-data/stereo.gem.gz` into the window, and choose `ssdna.tif` as the stain and `mask.tif` as the cell boundaries.

</details>

## Supported data

Drop **one sample folder** into the viewer, check the detected files and scale, then choose **Import**. For a collection of samples from the same platform, select one sample from the list. The default output sits beside the sample and gets a suffix such as ` (2)` if the name is taken.

The viewer preselects registered Stereo-seq ssDNA, Xenium focus images and Visium tissue images when the required registration is available. Review the proposed cell and nucleus boundaries, and remove or replace any optional layer. Matching Xenium and CosMx annotations target the cell boundaries. MERFISH prefers `cell_categories.csv`.

| Platform | What to choose | Good to know |
|---|---|---|
| **Stereo-seq** | `.gem`, `.gem.gz`, `.gef` or a folder with `tissue.gef` and `cellbin.gef` | A cellbin GEF supplies cell boundaries |
| **Visium HD** | The Space Ranger output folder | Uses 2 µm squares. Include `tissue_positions.parquet` for automatic image and boundary registration |
| **Visium** | A folder with `filtered_feature_bc_matrix` or `raw_feature_bc_matrix` (MTX) and `spatial` | Assumes 100 µm spacing and 55 µm diameter. A single targeted Gene Expression library can also load from `molecule_info.h5` and `spatial/tissue_positions.csv` |
| **BMK S3000, DBiT, SeekSpace** | MTX, features, barcodes and `barcodes_pos.tsv` or `cell_locations.tsv`, optionally gzipped | BMK defaults to 3.5 µm. Check DBiT folder hints and set the actual spacing for SeekSpace with `--pitch-um` |
| **Xenium** | Output folder or transcript table | QV < 20 is excluded. Full-resolution image scale comes from `experiment.xenium` when available |
| **Atera** | Atera Onboard Analysis 1.1.1 folder with `experiment.spatial` and `transcripts.zarr.zip` | Unpack only the outer ZIP. The viewer preselects `cells.zarr.zip` and the 2D DAPI image when present |
| **CosMx** | A single `*tx_file.csv` with global pixel coordinates | Uses `ImPixel_nm` in the run configuration. Verify the 0.12028 µm fallback or override it with `--unit-um`. Polygons and metadata use the FOV and cell ID together |
| **CosMx cell matrix** | Folder with matching `*exprMat_file.csv` and `*metadata_file.csv`, optionally gzipped | Transcript tables take priority. Matrix-only input shows aggregate target counts at cell centers. Individual molecule locations are unavailable. Unassigned counts with `cell_ID=0` are reported separately |
| **MERFISH** | Region folder with `detected_transcripts.parquet` or CSV | Expression is projected onto XY. GeoParquet boundaries become separate layers per `ZIndex`. Add metadata by `EntityID` |

| Layer | Formats |
|---|---|
| Stain image | TIFF (first page), PNG, JPEG. JPEG 2000 TIFF (compression 34712) supports 8- and 16-bit grayscale |
| Cell boundaries | Label or binary mask, GeoJSON, cellbin GEF, vertex table; a file can hold several sets. Label TIFFs or PNGs exported from Cellpose, StarDist and similar tools work directly |
| Cell metadata | csv, tsv (optionally gzipped) or parquet, one row per cell, or the `obs` of an AnnData `.h5ad` file. `adata.obs.to_csv("obs.csv")` from scanpy works directly |

Run `isov info PATH` for the suggested import command and any scale warnings. For MERFISH, add boundaries and metadata together to label every plane. For an existing file, specify a plane with `--metadata-layer "Cells Z3"` if the boundary set was named `Cells`.

### Atera WTA

Try the [1.3 MB sample folder](examples/atera) with the 0.2.0 package or a build from this checkout. Drop
`examples/atera/Atera-Breast-FF` into the viewer and enable **Keep transcript IDs and metadata**.
Select `cell_id` for transcript coloring and `cells_nuclei` as the overlay.

<img src="examples/atera/cell_id.png" width="760" alt="Atera breast cancer crop with transcripts colored by cell assignment and both cell and nucleus outlines">

<sub>10x Genomics, <a href="https://www.10xgenomics.com/datasets/atera-wta-ff-human-breast-cancer">Atera WTA fresh-frozen human breast cancer</a>. Cropped and rendered in iSOV under <a href="https://creativecommons.org/licenses/by/4.0/">CC BY 4.0</a>.</sub>

Drop the extracted sample folder into the viewer. The native reader streams Zarr v2 chunks from the
original v6 archives. It keeps gene molecules (`is_gene`) with QV ≥ 20, including unassigned molecules.
The DAPI pixel size comes from `experiment.spatial`. One boundary archive produces two layers,
`cells` and `cells_nuclei`. The optional molecule index uses grid and zero-based source row as the
transcript ID. On billion-row samples the index can require hundreds of GB of temporary space.
When Atera metadata includes its high-quality transcript count, the import dialog reports a conservative
temporary-space estimate before you start the optional molecule index.

```sh
isov import OUTS -o sample.isov --cells OUTS/cells.zarr.zip --image OUTS/morphology_2d/ch0000_dapi.ome.tif --transcript-metadata
isov-viewer sample.isov --cells cells --overlay cells_nuclei --transcript-color cell_id
```

Validation covers small grids of the [10x fresh-frozen breast cancer dataset](https://www.10xgenomics.com/datasets/atera-wta-ff-human-breast-cancer).
Whole-slide import remains unverified. To check one grid against the source codewords, run
`python tests/interop/check_atera.py OUTS --grid 5,3` with NumPy, imagecodecs, h5py and `isov` on PATH.

## What you can do

<img src="docs/images/types.en.png" alt="Cells colored by type, with the slide rotated by 18°">

**Color cells by metadata.** Import cell types, clusters or total UMIs and pick a column. Click a legend entry to hide
that class. Continuous values are scaled between the 2nd and 98th percentiles. Whether an integer column holds cluster
numbers or counts is detected automatically, and you can switch it if the guess is wrong. Cells are matched by a
`cell_id` column, or else by `barcode` or an unnamed index column.

**Switch between segmentations.** Boundaries from the platform, Cellpose and StarDist can live in one file. Name each
one when you import it, then tick a name on the left to switch while staying at the same place. Each has its own color and
can be drawn as a contour, a filled mask, or both, each with its own opacity. Touching cells merge in a plain mask;
turn on the contour as well to see where they meet.

**Compare two outlines.** Select a primary boundary layer and choose another in **Overlay**.
The primary layer controls fills, cell metadata and picking. Adjust each outline color separately.
Hold Space to inspect the tissue without either outline.

**Inspect individual transcripts.** When importing a one-molecule-per-row CSV, TSV or Parquet table,
enable **Keep transcript IDs and metadata**. Zoom in, select **Transcript coloring**, then hover for
the molecule ID, gene and original values. This optional index uses extra temporary and output space.
Reimport the original table to add it to older data. No boundary layer is required.

Transcript hover queries use a small spatial index within each tile, so dense tiles do not need to scan every
molecule. When a cell is under the pointer, **Focus cell** centers the view on its outline.

For a second assignment method, add an `assignment_METHOD` column to the same table. With separate
Parquet inputs, the optional [join script](scripts/join_assignments.py) uses PyArrow and a temporary
SQLite database to match unique `transcript_id` values. The method file also needs `cell_id`.
It can cover a subset of the source. Duplicate or unknown IDs stop the join.

```sh
python scripts/join_assignments.py transcripts.parquet other.parquet joined.parquet --method Other
isov import joined.parquet --transcript-metadata -o review.isov
isov-viewer review.isov --transcript-color cell_id --compare-assignment assignment_Other
```

Use the literal `UNASSIGNED` for an explicit non-assignment. Empty values mean missing data.
Map method-specific background labels such as 0 to `UNASSIGNED` only when appropriate.
By default the comparison shows assignment status. Enable **Shared cell IDs** only after matching
the two sets of cell identifiers. A difference calls for inspection and does not establish an error.
Use `--cells First --overlay Second` with named boundary layers to reproduce a view.
See the [format specification](docs/FORMAT.md#逐分子检查) for supported fields and filtering.

**Hide a gene for a moment.** Click the eye next to a gene or marker set, or click its name, to take it off the view.
Click again to bring it back with the same color and genes.

**Choose colors.** Click the dot next to a gene or a set of boundaries, then pick from the palette or type a color code
such as `#FF8800`. Colors and drawing style are not saved in the data file; save a view to keep them.

**Marker sets.** When single genes are too sparse, combine several markers into one color; UMIs at the same position
are added up. Click "New marker set…", or type `Microglia: Csf1r, Cx3cr1, Tmem119` into the gene box. Marker sets are not
saved in the data file; save a view to keep them.

**Save a view and come back to it.** **Save view…** writes the place, rotation, genes, marker sets, colors, layers and
metadata coloring to a small JSON file. Open it with **Open…** or drop it into the window to see the same picture again.
To pass a finding on, send the JSON together with the `.isov` file: a view looks for its data next to itself when the
original path is gone. `isov render --view isov-view.json -o view.png` draws it without opening the viewer.

**Rotate the slide** to the orientation you are used to. Only the display changes; coordinates stay those of the file, in micrometers.

**Check an empty area.** For Visium and matrices with spot positions, the pointer shows whether a capture spot exists there.

| Action | How |
|---|---|
| Move | Drag, or two-finger scroll on a trackpad |
| Zoom | Mouse wheel, pinch, double-click, `+` `-` |
| Whole slide | `F` |
| Rotate | Enter an angle at the top left, `Shift`-drag, or rotate with two fingers |
| Hide boundaries and colors for a moment | Hold `Space` |
| See a cell's identifier | Point at the cell |
| Focus the hovered cell | Click **Focus cell** |
| Save a view | Click **Save view…** |
| Return to a saved view | Open its JSON file, or drop it into the window |

Gene names can be pasted several at a time, separated by commas.

## For agents

The command-line tool `isov` reads the same file as the viewer. Every command prints one JSON object and never asks
questions. Errors carry a stable `code` and a `hint` that says how to fix them. See `isov --help` for the full contract.

```bash
# What is this data? The answer includes a ready-to-run import command
isov info raw_data/

# Import, with stain, boundaries and cell metadata
isov import raw_data/ -o s.isov --image dapi.tif --cells mask.tif --metadata obs.csv

# Draw any place as a PNG
isov render s.isov --markers 'T cell:CD3D,CD3E,TRAC' --genes EPCAM --center 5200,3100 --size 80 -o roi.png

# Add the results of several programs under their own names, then draw one of them in a chosen color and style
isov add s.isov --cells Cellpose=run1/mask.tif --cells StarDist=run2/mask.tif
isov render s.isov --genes CD3D --colors '#FF8800' --cells StarDist --cells-style both --cells-color '#FFFF00' -o stardist.png

# Color the cells by a metadata column and turn the slide; the result lists the color of each class
isov render s.isov --color-by cell_type --rotate 30 -o types.png
```

Let an agent find suspicious places, then hand the same place to a person:

```bash
isov-viewer s.isov --genes CD3D,TRAC,EPCAM --center 5200,3100 --size 80
```

It works the other way round too. What a person saved with **Save view…** can be drawn as a figure, and a script can
write views for a person to open. The fields are in the [format specification](docs/FORMAT.md#保存的视野).

```bash
isov render --view isov-view.json -o view.png
isov-viewer isov-view.json
```

`isov info s.isov` also lists where the file comes from: the raw files, the parameters, and how much was filtered out.
Use `isov validate s.isov` to check `.isov` files written by other programs against the specification.

There are also `query` (expression records), `cells` (outlines and metadata), `genes` (find gene names) and `add` (add layers).
The viewer takes the same `--markers`, `--colors`, `--cells`, `--overlay`, `--cells-style`, `--cells-color`, `--color-by` and `--rotate`.
`isov render` does not draw single transcripts or the total expression of all genes; `notes` in the result says so when a view shows them.

The Windows zip includes `isov.exe`. The macOS disk image does not include `isov`; build it from source.

## SpatialData and AnnData

The [Python package](python/README.md) reads `.isov` files and converts them to and from [SpatialData](https://spatialdata.scverse.org):

```python
import isov
isov.to_spatialdata("s.isov").write("s.zarr")
isov.from_spatialdata("s.zarr", "s.isov")                          # made by the line above
isov.from_spatialdata("xenium.zarr", "x.isov", um_per_unit=0.2125)  # from elsewhere: say how many µm a unit is
```

Expression, images, boundaries and metadata are converted; the package lists [what is lost](python/README.md#what-is-lost).

To see cell types annotated in scanpy on top of the raw expression, add the `.h5ad` file. This needs no Python:

```bash
isov add s.isov --metadata annotated.h5ad
```

A `.h5ad` file with counts per cell cannot become an `.isov` file on its own, because it does not hold the original positions.

## Performance

The real-data comparison and capability matrix are in the [benchmark report](docs/paper/benchmark.md).

A simulated 1 cm² Stereo-seq chip with 20,000 × 20,000 spots and 25,000 genes, on an Apple M6 with 24 GB of memory. Files were in the system cache.

| | 303 million records | 958 million records |
|---|---:|---:|
| Import expression: time / peak memory | 11 s / 0.60 GB | 35 s / 0.62 GB |
| File size: GEF → iSOV | 1.10 → 0.70 GB | 3.25 → 1.83 GB |
| Open a file | **3 ms** | **3 ms** |
| Read a typical gene, whole slide (median) | **0.3 ms** | **0.3 ms** |
| Read the most abundant gene, whole slide (slowest) | 44 ms | 59 ms |

With one million cells and a 20,000 × 20,000 stain image on top of the 303 million records, the viewer shows its first
complete view about 0.1 s after start-up and uses about 0.2 GB of memory. Panning and zooming hold 60 frames per second,
the refresh rate of the display, with no dropped frames.

These numbers come from **simulated data**; real chips have not been measured yet. The scripts are in [`tests/bench`](tests/bench) and the raw results in [`docs/paper/data`](docs/paper/data).

## How it works

```mermaid
flowchart LR
  A[Stereo-seq] --> I
  B[Visium HD] --> I
  C[BMK S3000] --> I
  D[Xenium and others] --> I
  E[Stain · boundaries · metadata] --> I
  I([Import once]) --> F[(One .isov file<br/>standard HDF5)]
  F -->|reads only the view| G[iSOV viewer<br/>a person judges]
  F -->|JSON| H[isov command line<br/>scripts and agents]
```

Records are sorted by gene, then along a space-filling curve (Z-order). Any region of any gene at any zoom level is
therefore one contiguous range on disk and takes one sequential read, with no need to store expression at many
resolutions. Details are in the [format specification](docs/index.html#format) ([Chinese](docs/FORMAT.md)).

## What it does not do

iSOV does not run segmentation, edit outlines, reassign transcripts, export cell matrices, or decide for you where the
errors are. The reasoning is in the [scope document](docs/design/SCOPE.md) (in Chinese).

Current limits: the Windows version is cross-compiled and has not been verified on a real machine yet, and there are no packages for Intel Macs or Linux.

## Build from source

You need Rust 1.92 or later. HDF5 and other system libraries are not required.

```bash
cargo build --release
```

This gives you `target/release/isov-viewer` and `target/release/isov`.

<details>
<summary><b>Tests, packaging and code layout</b></summary>

Run the tests with `cargo test --release`. `tests/interop` generates files of every platform with independent Python libraries and compares each imported record with the ground truth. `tests/interop/conformance.py` writes files, and many kinds of broken files, from the format specification alone to test `isov validate`.

Packages are built by `scripts/package-macos.sh` (dmg) and `scripts/package-windows.sh` (zip, cross-compiled with zig on macOS or Linux).
The head of each script lists the tools it needs and, for macOS, the environment variables for signing and notarization.

| | |
|---|---|
| `crates/isov-core` | Reading and writing the format |
| `crates/isov-import` | Importing platform data |
| [`python`](python/README.md) | Python package: reading, and conversion to and from SpatialData |
| `crates/isov-cli`, `crates/isov-viewer` | Command line and viewer |
| [docs/index.html](docs/index.html) | Documentation page: viewer, command line, format specification with Python examples |
| [docs/FORMAT.md](docs/FORMAT.md) | Format specification (Chinese) |
| [examples/format](examples/format) | Two small reference files for testing programs that read or write the format |
| [docs/design/SCOPE.md](docs/design/SCOPE.md) | Scope, and what is deliberately left out (Chinese) |
| [docs/design/conversation.md](docs/design/conversation.md) | The original design discussion, under the working name SEF (Chinese) |
| [docs/paper/manuscript.docx](docs/paper/manuscript.docx) | Manuscript, generated from `manuscript.md` |

</details>

## License

The code is under the [MIT License](LICENSE), and the [format specification](docs/index.html#format) is under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
The data in `examples/atera` come from 10x Genomics and are used under CC BY 4.0; see the [notes](examples/atera/README.md).

---

Something in your way, or a platform missing? [Open an issue](https://github.com/xuzhougeng/isov/issues). Marker sets, rotation and metadata coloring all came from feedback by experimentalists.
