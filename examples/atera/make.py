"""Create the small, derived Atera reader example from the 10x FF breast cancer OUTS folder.

Requires Python 3.10+, numpy, zarr>=2.18,<3, tifffile and imagecodecs.
This exports the arrays used by iSOV plus source codewords for an independent check.
"""
import argparse
import json
from pathlib import Path
import tempfile

import numpy as np
import tifffile
import zarr
from numcodecs import Blosc


# Pixel-aligned selection inside RNA grid 5,3, in the full-resolution 2D DAPI.
X, Y, W, H = 47061, 28284, 160, 132
DAPI = Path("morphology_2d/ch0000_dapi.ome.tif")


def image(source, output):
    with tifffile.TiffFile(source / DAPI) as tif:
        page = tif.pages[0]
        h, w = page.tilelength, page.tilewidth
        across = (page.imagewidth + w - 1) // w
        assert (h, w) == (1024, 1024) and Y // h == (Y + H - 1) // h
        tiles = []
        for col in range(X // w, (X + W - 1) // w + 1):
            i = (Y // h) * across + col
            tif.filehandle.seek(page.dataoffsets[i])
            raw = tif.filehandle.read(page.databytecounts[i])
            tiles.append(page.decode(raw, i)[0].squeeze())
        crop = np.hstack(tiles)[Y % h:Y % h + H, X % w:X % w + W]
        assert crop.shape == (H, W)
        (output / DAPI).parent.mkdir()
        tifffile.imwrite(output / DAPI, crop, photometric="minisblack", metadata={"axes": "YX"})


def array(store, key):
    return zarr.open_array(store, path=key, mode="r")


def write(group, name, values, order="C", codec="zstd"):
    comp = Blosc(cname=codec, clevel=1, shuffle=Blosc.SHUFFLE)
    group.create_dataset(name, data=values, chunks=values.shape, order=order, compressor=comp)


def transcripts(src, dst, origin, scale):
    attrs = json.loads(src[".zattrs"])
    prefix = "grid/5,3/"
    pos = array(src, prefix + "location")[:]
    xy = pos[:, :2] - origin
    keep = ((xy >= 0) & (xy < np.array([W, H]) * scale)).all(axis=1)
    loc = pos[keep].copy()
    loc[:, :2] = xy[keep]
    q, cell, nuclear, code = [array(src, prefix + name)[:][keep] for name in
                              ("quality_score", "cell_id", "overlaps_nucleus", "codeword_identity")]
    codes, local = np.unique(code[:, 0], return_inverse=True)
    features = np.asarray(attrs["codeword_gene_mapping"])[codes]
    genes, mapping = np.unique(features, return_inverse=True)
    assert np.all(np.diff(mapping[local]) >= 0)
    ends = np.bincount(mapping[local]).cumsum()
    offsets = np.column_stack((np.r_[0, ends[:-1]], ends)).astype("<u4")
    categories = array(src, "gene_category")[:][genes]
    cols = json.loads(src["gene_category/.zattrs"])["column_names"]
    is_gene = categories[mapping[local], cols.index("is_gene")].astype(bool)
    high = is_gene & (q[:, 0] >= 20)
    dst.attrs.update(major_version=6, spatial_units="micron", gene_names=[attrs["gene_names"][i] for i in genes],
                     number_rnas=len(loc), codeword_gene_mapping=mapping.tolist())
    write(dst, "gene_category", categories, "F")
    dst["gene_category"].attrs.update(column_names=cols)
    grid = dst.create_group("grid")
    grid.attrs.update(grid_keys=["0,0"], grid_number_objects=[len(loc)], grid_size=2000.0)
    tile = grid.create_group("0,0")
    write(tile, "location", loc, "F")
    write(tile, "codeword_identity", local.astype("<u4")[:, None])
    write(tile, "gene_offset", offsets)
    write(tile, "quality_score", q)
    write(tile, "cell_id", cell, "F")
    write(tile, "overlaps_nucleus", nuclear)
    return int(high.sum()), set(map(tuple, cell[high])) - {(2**32 - 1, 2**32 - 1)}


def outlines(src, dst, origin, selected):
    attrs = json.loads(src[".zattrs"])
    pairs = array(src, "cell_id")[:]
    ids = np.array([i for i, pair in enumerate(pairs) if tuple(pair) in selected])
    assert len(ids) == len(selected)
    dst.attrs.update(major_version=6, spatial_units="microns", number_cells=len(ids),
                     polygon_set_names=attrs["polygon_set_names"])
    write(dst, "cell_id", pairs[ids], codec="lz4")
    for k, kind in enumerate(attrs["polygon_set_names"]):
        path = f"polygon_sets/{k}"
        index = array(src, path + "/cell_index")[:]
        rows = np.flatnonzero(np.isin(index, ids))
        counts = array(src, path + "/num_vertices")[:][rows]
        vertices = array(src, path + "/vertices").oindex[rows, :]
        for row, n in zip(vertices, counts, strict=True):
            row[:2 * n].reshape(-1, 2)[:] -= origin
        group = dst.create_group(path)
        write(group, "vertices", vertices, codec="lz4")
        write(group, "num_vertices", counts, codec="lz4")
        write(group, "cell_index", np.searchsorted(ids, index[rows]).astype("<u4"), codec="lz4")
        print(kind, len(rows))


def prepare(source, output):
    if output.exists():
        raise FileExistsError(output)
    meta = json.loads((source / "experiment.spatial").read_bytes())
    assert meta["analysis_sw_version"] == "atera-1.1.1.0" and meta["pixel_size"] == 0.21249222
    scale = meta["pixel_size"]
    origin = np.array([X, Y]) * scale
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        folder = Path(tmp) / "sample"
        folder.mkdir()
        image(source, folder)
        for name in ("transcripts.zarr.zip", "cells.zarr.zip"):
            with zarr.ZipStore(str(source / name), mode="r") as src, zarr.ZipStore(str(folder / name), mode="w") as target:
                dst = zarr.group(store=target)
                if name.startswith("transcripts"):
                    count, selected = transcripts(src, dst, origin, scale)
                else:
                    outlines(src, dst, origin, selected)
        subset = dict(analysis_sw_version=meta["analysis_sw_version"], pixel_size=scale,
                      num_transcripts_high_quality=count, example_origin_um=origin.tolist(),
                      example_source_grid="5,3", example_source="10x Genomics Atera WTA breast cancer FF, derived crop")
        (folder / "experiment.spatial").write_text(json.dumps(subset, indent=2), encoding="utf-8")
        folder.rename(output)
        print(count, "gene molecules at QV >= 20")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    prepare(args.source, args.output)
