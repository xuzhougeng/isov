# isov for Python

Read [iSOV](https://github.com/xuzhougeng/isov) files and convert them to and from [SpatialData](https://spatialdata.scverse.org).

The package is not on PyPI yet. Install it from the repository:

```bash
pip install "isov[spatialdata] @ git+https://github.com/xuzhougeng/isov#subdirectory=python"
```

Reading needs only h5py, numpy and pandas; leave out `[spatialdata]` if that is all you want. Python 3.11 or later. Tested with SpatialData 0.4, 0.5, 0.7 and 0.9.

## Read

```python
import isov

f = isov.open("sample.isov")
f.genes                      # id, name, total UMIs
f.expression("CD3D")         # x, y in micrometers, and count
f.capture_spots()            # every capture spot, or None if the platform does not list them
f.metadata("Cellpose")       # one row per outline
f.image("he", level=2)       # pixels; each level halves the size
f.provenance                 # raw files, parameters and what was filtered out
```

Positions are the centers of the spots. The same position can occur in several rows: **sum `count`, do not count rows.**

## iSOV to SpatialData

```python
sdata = isov.to_spatialdata("sample.isov")
sdata.write("sample.zarr")
```

Everything is in the coordinate system `global`, in micrometers.

| iSOV | SpatialData |
|---|---|
| Expression | Points `expression` with `gene`, `count` and, if known, `exon` |
| Capture spots | Points `capture_spots` with `tissue` (`inside`, `outside` or `unknown`) |
| Images | One image each, with the original pixels |
| Cell boundaries | One shapes element per layer. The pieces of a cell form a MultiPolygon |
| Cell metadata | Table `<layer>_table` without genes |

SpatialData allows only letters, digits, `_`, `-` and `.` in names. Other characters become `_`, and the way back restores them.

Expression and images are read when they are used, so keep the `.isov` file until the result has been written.

## SpatialData to iSOV

```python
isov.from_spatialdata("sample.zarr", "sample.isov", um_per_unit=0.2125)
```

**`um_per_unit` is the size of one unit of the coordinate system in micrometers.** SpatialData does not record it. The unit is often a pixel: `spatialdata-io` puts Xenium in pixels of 0.2125 µm. A wrong value puts everything at the wrong scale, so there is no default. Only data made by `to_spatialdata` can do without it.

| Option | |
|---|---|
| `coordinate_system` | Default `"global"` |
| `expression` | The points, or the table of counts per spot. Needed only if there are several candidates |
| `gene` | Column of the points that holds the gene |
| `layer` | Layer of the table that holds the raw counts, if `X` is normalized |
| `images`, `cells` | Names of the elements to write; `[]` for none. By default all images and all polygons. Labels are used if there are no polygons |
| `min_qv` | Transcripts with a lower `qv` are left out, 20 by default as in `isov import` |

The expression can be

- **points**, as from Xenium, CosMx or MERFISH, stored to 0.1 µm (`grid_um`), or
- **a table of counts per spot**, as from Visium and Visium HD. The spots must be circles or squares of one size.

**Counts per cell are refused.** They do not say where in the cell a transcript was, and showing that is the purpose of iSOV.

The function returns what it left out as a list of notes. The same is stored in the file; see `isov info`.

## AnnData

```python
adata = isov.to_anndata("sample.isov", "Cellpose")   # metadata in obs, centers in obsm["spatial"], no genes
```

The other way needs no Python. `isov add` and the viewer read the cell table of a `.h5ad` file:

```bash
isov add sample.isov --metadata annotated.h5ad --metadata-layer Cellpose
```

iSOV does not write a cell × gene matrix, because that means deciding which cell each transcript belongs to. Convert to SpatialData and use `spatialdata.aggregate` if you need one.

## What is lost

From iSOV to SpatialData:

- The size and shape of the spots are only in `sdata.attrs["isov"]`. Other programs see points without a size.
- The index of single molecules (`--transcript-metadata`) is not converted. You get a warning.
- The contrast window of an image is computed again on the way back.

From SpatialData to iSOV:

- Point columns other than gene, count, exon and position, such as `transcript_id`, z and the cell of a transcript.
- Holes in outlines are filled. Circles are not used as cell outlines.
- Table columns that are empty or have more than 256 different texts, and everything in a table besides `obs`.
- Images that are not 8- or 16-bit unsigned integers. Fluorescence images become one layer per channel.
- Transcripts below `min_qv`.

Converting to SpatialData and back otherwise gives the same counts, positions, outlines, metadata and pixels.

## Notes

- `spatialdata.to_polygons` (0.9.1) places outlines half a pixel to the upper left of the image. `from_spatialdata` traces labels itself, so outlines and images line up.
- Labels are loaded into memory as a whole. Points and images are read in parts. On a laptop, 120 million records took about 30 s and 5.4 GB in total.

## Tests

```bash
cargo build --release -p isov-cli
uv run --with "./python[spatialdata]" --with pytest,tifffile pytest python/tests
```
