"""Read-only access to iSOV files. Follows docs/FORMAT.md and needs nothing but h5py."""

import json
import os

import h5py
import numpy as np
import pandas as pd

MISSING = 65535
# 一次最多展开这么多条记录，内存不随文件增长。
RECORDS_PER_PART = 4_000_000


def morton_decode(code):
    def squash(v):
        v = v & 0x55555555
        v = (v | v >> 1) & 0x33333333
        v = (v | v >> 2) & 0x0F0F0F0F
        v = (v | v >> 4) & 0x00FF00FF
        return (v | v >> 8) & 0x0000FFFF

    code = np.asarray(code, "u4")
    return squash(code), squash(code >> 1)


def morton_encode(x, y):
    def spread(v):
        v = np.asarray(v, "u4")
        v = (v | v << 8) & 0x00FF00FF
        v = (v | v << 4) & 0x0F0F0F0F
        v = (v | v << 2) & 0x33333333
        return (v | v << 1) & 0x55555555

    return spread(x) | spread(y) << 1


def _text(value):
    return value.decode() if isinstance(value, bytes) else str(value)


def _strings(dataset):
    return dataset.asstr()[:].astype(object)


class IsovFile:
    """An open iSOV file. All positions are micrometers, x to the right and y down."""

    def __init__(self, path):
        self.path = os.path.abspath(os.fspath(path))
        self.h5 = h5py.File(self.path, "r")
        a = self.h5.attrs
        if _text(a.get("format", "")) != "iSOV":
            self.h5.close()
            raise ValueError(f"{self.path} is not an iSOV file")
        self.version = _text(a["version"])
        if self.version.split(".")[0] != "1":
            self.h5.close()
            raise ValueError(f"format version {self.version} is newer than this package can read")
        self.platform, self.sample = _text(a["platform"]), _text(a["sample"])
        self.unit_um, self.spot_um = float(a["unit_um"]), float(a["spot_um"])
        self.origin_um = np.asarray(a["origin_um"], "f8")
        self.spot_shape = _text(a["spot_shape"])
        self.tile_size, self.n_records, self.total_count = (int(a[k]) for k in ("tile_size", "n_records", "total_count"))

    def close(self):
        self.h5.close()

    def __enter__(self):
        return self

    def __exit__(self, *_):
        self.close()

    def __repr__(self):
        return (
            f"IsovFile({os.path.basename(self.path)!r}: {self.platform}, {len(self.h5['genes/id'])} genes, "
            f"{self.total_count} UMIs, images {self.images}, cells {self.cells})"
        )

    # ---- 目录

    @property
    def images(self):
        """Names of the images."""
        return list(self.h5.get("images", ()))

    @property
    def cells(self):
        """Names of the cell boundary layers."""
        return list(self.h5.get("segmentations", ()))

    @property
    def has_exon(self):
        return "exon" in self.h5["records"]

    @property
    def genes(self):
        """One row per gene: id, name, total and, if the raw data had it, exon_total."""
        g = self.h5["genes"]
        out = pd.DataFrame({"id": _strings(g["id"]), "name": _strings(g["name"]), "total": g["total"][:]})
        if "exon_total" in g:
            out["exon_total"] = g["exon_total"][:]
        return out

    @property
    def provenance(self):
        """How the file was made: one dict per import or later addition, oldest first."""
        g = self.h5.get("provenance", {})
        return [json.loads(_strings(g[n])[0]) for n in sorted(g, key=int)]

    # ---- 表达

    def _grid(self, tiles, sizes, pos):
        """记录所在的格点。"""
        tx, ty = morton_decode(np.repeat(tiles, sizes))
        pos, side = pos.astype("u4"), self.tile_size
        return tx * side + pos % side, ty * side + pos // side

    def _center(self, x, y):
        return tuple(self.origin_um[k] + (v + 0.5) * self.unit_um for k, v in enumerate((x, y)))

    def _parts(self, gene=None):
        """把记录切成几段，每段从 block 边界开始：`(b0, b1, r0, r1)`。"""
        g = self.h5["genes"]
        b0, b1 = (0, len(self.h5["blocks/n"])) if gene is None else map(int, g["block_ptr"][gene : gene + 2])
        start = 0 if gene is None else int(g["record_ptr"][gene])
        ends = start + np.cumsum(self.h5["blocks/n"][b0:b1], dtype="u8")
        parts, b, r = [], 0, start
        while b < len(ends):
            e = max(int(np.searchsorted(ends, r + RECORDS_PER_PART, "right")), b + 1)
            parts.append((b0 + b, b0 + e, r, int(ends[e - 1])))
            b, r = e, int(ends[e - 1])
        return parts

    def _read_part(self, part):
        b0, b1, r0, r1 = part
        f = self.h5
        x, y = self._grid(f["blocks/tile"][b0:b1], f["blocks/n"][b0:b1], f["records/pos"][r0:r1])
        out = {"x": x, "y": y, "count": f["records/count"][r0:r1]}
        if self.has_exon:
            out["exon"] = f["records/exon"][r0:r1]
        return out

    def expression(self, gene):
        """Records of one gene, by name or id, as a DataFrame with x, y (spot centers) and count.

        A position can occur more than once. Counts are additive: sum them, never overwrite.
        """
        g = self.h5["genes"]
        for column in ("name", "id"):
            hit = np.flatnonzero(_strings(g[column]) == gene)
            if len(hit) > 1:
                raise KeyError(f"{len(hit)} genes are called {gene!r}; use one of the ids {list(_strings(g['id'])[hit])}")
            if len(hit):
                break
        else:
            raise KeyError(f"no gene {gene!r}")
        parts = [self._read_part(p) for p in self._parts(int(hit[0]))]
        empty = {"x": np.empty(0, "u4"), "y": np.empty(0, "u4"), "count": np.empty(0, "u1")}
        out = {k: np.concatenate([p[k] for p in parts]) for k in parts[0]} if parts else empty
        out["x"], out["y"] = self._center(out["x"], out["y"])
        return pd.DataFrame(out)

    def capture_spots(self):
        """Every capture spot with its state, or None if the platform does not list them."""
        c = self.h5.get("capture")
        if c is None:
            return None
        x, y = self._grid(c["tile"][:], c["n"][:], c["pos"][:])
        cx, cy = self._center(x, y)
        state = pd.Categorical.from_codes(c["state"][:].astype("i1") - 1, ["outside", "inside", "unknown"])
        return pd.DataFrame({"x": cx, "y": cy, "tissue": state})

    # ---- 图层

    def image(self, name, level=0):
        """Pixels of an image, [y, x] or [y, x, rgb]. Each level halves the size."""
        return self.h5["images"][name][f"level_{level}"][:]

    def image_transform(self, name):
        """3 × 3 matrix from pixels to micrometers. The first pixel covers 0 to 1, so its center is at 0.5."""
        return np.vstack([np.asarray(self.h5["images"][name].attrs["transform"], "f8").reshape(2, 3), [0, 0, 1]])

    def cell_ids(self, name):
        return _strings(self.h5["segmentations"][name]["cell_id"])

    def outlines(self, name):
        """Outlines of a layer as `(ids, rings)`. Pieces of one cell are separate outlines with the same id."""
        s = self.h5["segmentations"][name]
        return self.cell_ids(name), np.split(s["vertices"][:], s["vertex_ptr"][1:-1].astype("i8"))

    def metadata(self, name):
        """Metadata of a layer: one row per outline, in the order of `cell_ids`."""
        out = {}
        for column, m in self.h5["segmentations"][name].get("metadata", {}).items():
            if _text(m.attrs["kind"]) == "category":
                code = m["code"][:].astype("i4")
                code[code == MISSING] = -1
                out[column] = pd.Categorical.from_codes(code, _strings(m["label"]))
            else:
                out[column] = m["value"][:]
        return pd.DataFrame(out, index=pd.Index(self.cell_ids(name), name="cell_id"))


def open(path):  # noqa: A001
    """Open an iSOV file for reading."""
    return IsovFile(path)
