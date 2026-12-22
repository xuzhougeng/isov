"""Write iSOV files with h5py, following docs/FORMAT.md. Not a public interface."""

import json
import math
import os
import tempfile
from datetime import datetime, timezone

import h5py
import numpy as np

from ._read import MISSING, morton_decode, morton_encode

RECORD_CHUNK, IMAGE_CHUNK, DENSITY_CHUNK = 65_536, 512, 256
DENSITY_MAX_SIDE = 32_768
# 排好序的记录一次写这么多条。
WRITE_ROWS = 2_000_000
CELL_TILE_UM = 64.0
PACK = {"compression": "gzip", "compression_opts": 4, "shuffle": True, "track_times": False}


def _bits(n):
    """表示 0 到 n - 1 需要的位数。"""
    return max(int(n) - 1, 0).bit_length()


def _put(f, name, data, dtype):
    data = np.asarray(data, dtype)
    chunk = (min(max(len(data), 1), RECORD_CHUNK), *data.shape[1:])
    f.create_dataset(name, data=data, chunks=chunk, maxshape=(None, *data.shape[1:]) if not len(data) else None, **PACK)


def _put_strings(f, name, values):
    raw = [str(v).encode() for v in values]
    dtype = h5py.string_dtype("utf-8", max(map(len, raw), default=0) or 1)
    data = np.array(raw, "S").astype(dtype) if raw else np.empty(0, dtype)
    f.create_dataset(name, data=data, track_times=False)


class Records:
    """收集 (基因, 格点, UMI)，排序后写出。

    基因、tile、位置和计数通常能放进一个 64 位整数，直接就地排序，每条记录只占 8 字节。
    """

    def __init__(self, rows, n_genes, width, height, tile_size, exon):
        self.tile, self.exon = tile_size, exon
        self.pos_bits = 2 * _bits(tile_size)
        tiles = [(v + tile_size - 1) // tile_size for v in (width, height)]
        if max(tiles) > 65_536:
            raise ValueError("the data span more than 65536 tiles; use a coarser grid_um")
        self.tile_bits = 2 * _bits(max(tiles))
        value_bits = 16 if exon else 8
        self.packed = _bits(n_genes) + self.tile_bits + self.pos_bits + value_bits <= 64
        self.shift = value_bits if self.packed else 0
        self.keys = np.empty(rows, "u8")
        self.values = None if self.packed else np.empty(rows, "u2")
        self.n, self.n_genes = 0, n_genes

    @staticmethod
    def rows_for(count):
        """一条记录最多 255 个 UMI，更多的拆成几条。"""
        return int(((np.asarray(count, "u8") + 254) // 255).sum())

    def add(self, gene, x, y, count, exon=None):
        count = np.asarray(count, "i8")
        times = (count + 254) // 255
        if times.max(initial=0) > 1 or times.min(initial=1) < 1:
            at = np.repeat(np.arange(len(count)), times)
            piece = np.arange(len(at)) - np.repeat(np.cumsum(times) - times, times)
            gene, x, y = np.asarray(gene)[at], x[at], y[at]
            left = count[at] - 255 * piece
            if exon is not None:
                exon = np.asarray(exon, "i8")[at] - 255 * piece
            count = np.minimum(left, 255)
        t = self.tile
        key = np.asarray(gene, "u8") << np.uint64(self.tile_bits)
        key |= morton_encode(x // t, y // t).astype("u8")
        key <<= np.uint64(self.pos_bits)
        key |= ((y % t) * t + x % t).astype("u8")
        value = count.astype("u8")
        if self.exon:
            value = value << np.uint64(8) | np.clip(exon, 0, count).astype("u8")
        out = slice(self.n, self.n + len(key))
        if self.packed:
            self.keys[out] = key << np.uint64(self.shift) | value
        else:
            self.keys[out], self.values[out] = key, value
        self.n += len(key)

    def _sorted(self):
        """按 block 边界切开的 `(键, UMI, 外显子 UMI)`，同一位置已经合并。"""
        keys = self.keys[: self.n]
        if self.packed:
            keys.sort()
        else:
            order = np.argsort(keys, kind="stable")
            keys, self.values = keys[order], self.values[: self.n][order]
        shift, block = np.uint64(self.shift), np.uint64(self.shift + self.pos_bits)
        a = 0
        while a < self.n:
            b = min(a + WRITE_ROWS, self.n)
            if b < self.n:
                # 退到最后一个 block 的开头；整段是同一个 block 时进到它的末尾。
                last = (keys[b] >> block) << block
                cut = int(np.searchsorted(keys, last, "left"))
                b = cut if cut > a else int(np.searchsorted(keys, last + (np.uint64(1) << block), "left"))
            part = keys[a:b]
            value = part & ((np.uint64(1) << shift) - np.uint64(1)) if self.packed else self.values[a:b].astype("u8")
            key = part >> shift
            first = np.flatnonzero(np.r_[True, key[1:] != key[:-1]])
            count = np.add.reduceat(value >> np.uint64(8) if self.exon else value, first)
            exon = np.add.reduceat(value & np.uint64(255), first) if self.exon else None
            yield key[first], count.astype("i8"), None if exon is None else exon.astype("i8")
            a = b

    def write(self, f, width, height):
        pos_type = "u2" if self.pos_bits <= 16 else "u4"
        level = max(0, math.ceil(math.log2(max(width, height) / DENSITY_MAX_SIDE)))
        shape = tuple(-(-v >> level) for v in (height, width))
        grown = {"pos": pos_type, "count": "u1"} | ({"exon": "u1"} if self.exon else {})
        for name, dtype in grown.items():
            f.create_dataset(f"records/{name}", (0,), dtype, maxshape=(None,), chunks=(RECORD_CHUNK,), **PACK)
        total, exon_total, rows = (np.zeros(self.n_genes, "u8") for _ in range(3))
        blocks, n = [], 0
        with tempfile.TemporaryFile(dir=os.path.dirname(f.filename)) as spool:
            density = np.memmap(spool, "u4", "w+", shape=shape)
            for key, count, exon in self._sorted():
                pos = key & ((np.uint64(1) << np.uint64(self.pos_bits)) - np.uint64(1))
                block = key >> np.uint64(self.pos_bits)
                gene = (block >> np.uint64(self.tile_bits)).astype("i8")
                tile = (block & ((np.uint64(1) << np.uint64(self.tile_bits)) - np.uint64(1))).astype("u4")
                x, y = (t.astype("i8") * self.tile for t in morton_decode(tile))
                x += (pos % np.uint64(self.tile)).astype("i8")
                y += (pos // np.uint64(self.tile)).astype("i8")
                np.add.at(density.reshape(-1), (y >> level) * shape[1] + (x >> level), count.astype("u4"))
                np.add.at(total, gene, count.astype("u8"))
                if exon is not None:
                    np.add.at(exon_total, gene, exon.astype("u8"))
                # 合并后可能又超过 255。
                times = (count + 254) // 255
                at = np.repeat(np.arange(len(count)), times)
                piece = np.arange(len(at)) - np.repeat(np.cumsum(times) - times, times)
                part = np.minimum(count[at] - 255 * piece, 255)
                data = {"pos": pos[at], "count": part}
                if exon is not None:
                    data["exon"] = np.clip(exon[at] - 255 * piece, 0, part)
                for name, v in data.items():
                    ds = f["records"][name]
                    ds.resize((n + len(at),))
                    ds[n:] = v.astype(ds.dtype)
                n += len(at)
                rows += np.bincount(gene[at], minlength=self.n_genes).astype("u8")
                blocks.append(np.stack(np.unique(block[at], return_counts=True)).astype("u8"))
            blocks = np.concatenate(blocks, axis=1) if blocks else np.empty((2, 0), "u8")
            gene = blocks[0] >> np.uint64(self.tile_bits)
            _put(f, "blocks/tile", blocks[0] & ((np.uint64(1) << np.uint64(self.tile_bits)) - np.uint64(1)), "u4")
            _put(f, "blocks/n", blocks[1], "u4")
            _put(f, "genes/total", total, "u8")
            _put(f, "genes/record_ptr", np.r_[np.uint64(0), np.cumsum(rows)], "u8")
            _put(f, "genes/block_ptr", np.r_[0, np.cumsum(np.bincount(gene.astype("i8"), minlength=self.n_genes))], "u8")
            if self.exon:
                _put(f, "genes/exon_total", exon_total, "u8")
            f.attrs["n_records"], f.attrs["total_count"] = np.uint64(n), np.uint64(total.sum())
            g = f.create_group("density")
            levels = _pyramid(g, lambda a, b: density[a:b], shape, "u4", DENSITY_CHUNK, level, mean=False)
            g.attrs["base_level"], g.attrs["n_levels"] = np.uint32(level), np.uint32(levels)
            # 先解除映射，Windows 才能删掉临时文件。
            density = None


def _halve(a, mean):
    """两行两列合并成一个，边上不足的按实际个数算。"""
    h, w = a.shape[:2]
    rows, cols = np.arange(0, h, 2), np.arange(0, w, 2)
    s = np.add.reduceat(np.add.reduceat(a.astype("u8"), rows, axis=0), cols, axis=1)
    if not mean:
        return np.minimum(s, np.iinfo(a.dtype).max).astype(a.dtype)
    n = np.minimum(h - rows, 2)[:, None] * np.minimum(w - cols, 2)[None]
    n = n.reshape(n.shape + (1,) * (a.ndim - 2)).astype("u8")
    return ((s + n // 2) // n).astype(a.dtype)


def _pyramid(group, read, shape, dtype, chunk, first=0, mean=True, seen=None):
    """逐行段写出各级，返回级数。`read(a, b)` 给出第 a 到 b 行。"""
    level = 0
    while True:
        h, w = shape[:2]
        ds = group.create_dataset(
            f"level_{first + level}", shape, dtype, chunks=(min(chunk, h), min(chunk, w), *shape[2:]), **PACK
        )
        for a in range(0, h, 2 * chunk):
            rows = read(a, min(a + 2 * chunk, h))
            ds[a : a + len(rows)] = rows
            if seen is not None and level == 0:
                seen(rows)
        level += 1
        if max(h, w) <= chunk:
            return level
        read = lambda a, b, ds=ds, h=h: _halve(ds[2 * a : min(2 * b, h)], mean)  # noqa: E731
        shape = ((h + 1) // 2, (w + 1) // 2, *shape[2:])


def write_genes(f, ids, names):
    _put_strings(f, "genes/id", ids)
    _put_strings(f, "genes/name", names)


def write_capture(f, x, y, state, tile_size):
    """state：1 组织外，2 组织内，3 未说明。同一位置只留一个。"""
    tile, pos = morton_encode(x // tile_size, y // tile_size).astype("u8"), (y % tile_size) * tile_size + x % tile_size
    shift = np.uint64(2 * _bits(tile_size))
    key, first = np.unique(tile << shift | pos.astype("u8"), return_index=True)
    state = np.asarray(state, "u1")[first]
    tiles, n = np.unique(key >> shift, return_counts=True)
    _put(f, "capture/tile", tiles, "u4")
    _put(f, "capture/n", n, "u4")
    _put(f, "capture/pos", key & ((np.uint64(1) << shift) - np.uint64(1)), "u2" if shift <= 16 else "u4")
    _put(f, "capture/state", state, "u1")
    for name, code in (("n_in_tissue", 2), ("n_outside_tissue", 1), ("n_tissue_unknown", 3)):
        f["capture"].attrs[name] = np.uint64((state == code).sum())


def write_image(f, name, read, shape, dtype, transform):
    """`read(a, b)` 给出若干行，[y, x] 或 [y, x, 3]。`transform` 是像素到微米的 2 × 3 矩阵。"""
    g = f.create_group(f"images/{name}")
    hist = np.zeros(65_536, "u8")

    def seen(rows):
        hist[:] += np.bincount(rows.reshape(-1), minlength=65_536).astype("u8")

    levels = _pyramid(g, read, shape, dtype, IMAGE_CHUNK, seen=seen)
    if len(shape) == 3:
        window = [0.0, 255.0 if dtype == np.uint8 else float(max(np.flatnonzero(hist), default=1) or 1)]
    else:
        # 忽略纯 0 背景，否则大片空白会把对比度拉歪。
        hist[0] = 0
        seen_n = np.cumsum(hist)
        lo, hi = (float(np.searchsorted(seen_n, q * seen_n[-1])) for q in (0.01, 0.998)) if seen_n[-1] else (0.0, 255.0)
        window = [lo, hi] if hi > lo else [0.0, hi]
    g.attrs["transform"] = np.asarray(transform, "f8").reshape(6)
    g.attrs["window"] = np.array(window, "f8")
    g.attrs["height"], g.attrs["width"], g.attrs["n_levels"] = np.uint32(shape[0]), np.uint32(shape[1]), np.uint32(levels)


def write_cells(f, name, ids, rings, source=None):
    """`rings` 是各个轮廓的 [n, 2] 微米坐标。返回略去的无效轮廓数和写入的编号。"""
    keep_ids, keep = [], []
    for i, r in zip(ids, rings):
        r = np.asarray(r, "f4").reshape(-1, 2)
        if len(r) > 1:
            r = r[np.r_[True, (r[1:] != r[:-1]).any(1)]]
        if len(r) > 1 and (r[0] == r[-1]).all():
            r = r[:-1]
        if len(r) >= 3 and np.isfinite(r).all():
            keep_ids.append(str(i))
            keep.append(r)
    if not keep:
        raise ValueError(f"no usable outlines in {name!r}")
    size = np.array([len(r) for r in keep])
    ptr = np.r_[0, np.cumsum(size)]
    v = np.concatenate(keep)
    lo, hi = (op.reduceat(v, ptr[:-1], axis=0).astype("f8") for op in (np.minimum, np.maximum))
    center = (lo + hi) / 2
    tile = np.floor(center / CELL_TILE_UM).astype("i8")
    origin = np.minimum(tile.min(0), 0)
    tile -= origin
    if tile.max() > 65_535:
        raise ValueError(f"the outlines in {name!r} span more than 65536 tiles of {CELL_TILE_UM:g} µm; check um_per_unit")
    code = morton_encode(tile[:, 0], tile[:, 1])
    order = np.argsort(code, kind="stable")
    x, y = v[:, 0].astype("f8"), v[:, 1].astype("f8")
    after = np.arange(1, len(v) + 1)
    after[ptr[1:] - 1] = ptr[:-1]
    area = np.abs(np.add.reduceat(x * y[after] - x[after] * y, ptr[:-1])) / 2

    s = f.create_group(f"segmentations/{name}")
    keep_ids = [keep_ids[i] for i in order]
    _put_strings(s, "cell_id", keep_ids)
    _put(s, "tile", code[order], "u4")
    _put(s, "vertex_ptr", np.r_[0, np.cumsum(size[order])], "u8")
    _put(s, "vertices", np.concatenate([keep[i] for i in order]), "f4")
    _put(s, "center", center[order], "f4")
    s.attrs["n_cells"], s.attrs["tile_um"] = np.uint64(len(keep)), CELL_TILE_UM
    if origin.any():
        s.attrs["tile_origin_um"] = origin * CELL_TILE_UM
    s.attrs["max_radius_um"] = float((hi - lo).max() / 2)
    s.attrs["median_diameter_um"] = float(2 * np.sqrt(np.median(area) / np.pi))
    if source:
        s.attrs["source"] = source
    return len(ids) - len(keep), keep_ids


def write_metadata(f, layer, columns):
    """`columns`：列名 → 浮点数组，或 `(类名, 编码)`，编码 -1 是没有数据。"""
    for name, v in columns.items():
        m = f.create_group(f"segmentations/{layer}/metadata/{name}")
        if isinstance(v, tuple):
            labels, code = v
            m.attrs["kind"] = "category"
            _put_strings(m, "label", labels)
            _put(m, "code", np.where(np.asarray(code) < 0, MISSING, code), "u2")
        else:
            m.attrs["kind"] = "continuous"
            _put(m, "value", v, "f4")


def write_provenance(f, steps):
    for n, step in enumerate(steps):
        _put_strings(f, f"provenance/{n}", [json.dumps(step, ensure_ascii=False)])


def now():
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
