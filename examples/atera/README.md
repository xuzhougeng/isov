# Atera WTA · human breast cancer

Try this 1.3 MB example with a build of iSOV that includes Atera support. The four files in
[Atera-Breast-FF](Atera-Breast-FF) represent one field from a fresh-frozen section.

1. Drop the **Atera-Breast-FF folder** into the viewer. Leave both inner ZIP files intact.
2. Keep the DAPI image and boundary archive selected. Check **Keep transcript IDs and metadata** and click **Import**.
3. Select **cells** as the primary contour and **cells_nuclei** under **Overlay**. Switch **Transcript coloring**
   between **Off**, **cell_id** and **overlaps_nucleus**. Hover over a dot to read its values.

中文操作说明：把 **Atera-Breast-FF** 文件夹拖入查看器，保留预选图层，勾选“保留转录本 ID 和归属等信息”并导入。
主轮廓选 `cells`，叠加轮廓选 `cells_nuclei`。在“转录本着色”里切换细胞归属或核重叠标记。

## Three views of the same field

| DAPI and outlines | Cell assignment | Nuclear overlap |
| --- | --- | --- |
| [![DAPI](DAPI.png)](DAPI.png) | [![Cell ID](cell_id.png)](cell_id.png) | [![Nucleus](overlaps_nucleus.png)](overlaps_nucleus.png) |

White lines trace cells and gold lines trace nuclei. In the middle view, pale dots are unassigned.
Colors can repeat across cells. The right view uses green for nuclear and pink for extranuclear
molecules according to the source flags. Both outline sets come from the same vendor segmentation.
This example illustrates inspection of assignments. It does not measure segmentation accuracy.

## Reproduce the view

Run from the repository root, with `isov` and `isov-viewer` on PATH.

```sh
isov import examples/atera/Atera-Breast-FF --transcript-metadata --cells examples/atera/Atera-Breast-FF/cells.zarr.zip --image examples/atera/Atera-Breast-FF/morphology_2d/ch0000_dapi.ome.tif -o example.isov
isov-viewer example.isov --cells cells --overlay cells_nuclei --center 16.9,13.87 --size 22 --transcript-color cell_id
```

Omit `--transcript-color cell_id` for DAPI alone with contours or change the column to `overlaps_nucleus`.
The display covers 22 µm vertically. The full DAPI crop is 160 × 132 pixels at 0.21249222 µm per pixel.

| Check | Count |
| --- | ---: |
| Source rows within the crop | 71,702 |
| Non-gene rows excluded | 43 |
| Gene rows below QV 20 excluded | 9,480 |
| Retained molecules | 62,179 |
| Genes with retained molecules | 9,437 |
| Expression records after grouping by gene and 0.1 µm position | 62,058 |
| Cell outlines / nucleus outlines | 10 / 10 |

The optional independent check maps source codewords to genes and compares every retained molecule
and each gene total to the imported file. It requires Python 3.10+, NumPy, h5py and imagecodecs.

```sh
python tests/interop/check_atera.py examples/atera/Atera-Breast-FF --grid 0,0
```

## Source and changes

Source data © 10x Genomics, [Atera WTA fresh-frozen human breast cancer](https://www.10xgenomics.com/datasets/atera-wta-ff-human-breast-cancer),
Atera Onboard Analysis 1.1.1. The derived example data and screenshots are shared under
[Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/).

[make.py](make.py) takes the extracted source folder as input. It crops RNA grid `5,3` at the
full-resolution DAPI pixel origin (47061, 28284), translates XY and polygon coordinates by the
same offset and preserves Z. It keeps whole contours for cells assigned at least one retained
molecule. Some contours extend beyond the crop. DAPI retains the source pixel values.
The script repacks the necessary arrays into one local grid `0,0` and reindexes genes, codewords,
rows and polygon references. Generated transcript IDs apply only to this crop. The source
origin in µm is stored in `experiment.spatial`. The example is a reduced reader fixture and
omits the other outputs of the instrument.

To regenerate in a new directory, install NumPy, `zarr>=2.18,<3`, tifffile and imagecodecs.

```sh
python examples/atera/make.py OUTS rebuilt-sample
```
