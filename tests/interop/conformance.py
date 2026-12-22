"""只用 h5py 和 docs/FORMAT.md 写出 iSOV 文件，检查 `isov` 能否读对，以及 `isov validate` 能否指出每一种错误。

这里不使用 iSOV 自己的写入代码，所以规范和实现不一致时会在这里暴露。

用法：python conformance.py ISOV_BINARY        运行检查
      python conformance.py --write DIR         写出 minimal.isov 和 full.isov 两个标准样例
"""
import json, subprocess, sys, tempfile
from pathlib import Path

import h5py, numpy as np

def morton(x, y):
    def spread(v):
        v = np.asarray(v, "u8")
        v = (v | v << 8) & 0x00FF00FF
        v = (v | v << 4) & 0x0F0F0F0F
        v = (v | v << 2) & 0x33333333
        return (v | v << 1) & 0x55555555
    return (spread(x) | spread(y) << 1).astype("u4")

def texts(values): return np.array([v.encode() for v in values], "S").astype(h5py.string_dtype("utf-8", max(len(v.encode()) for v in values)))

def put(f, name, data, dtype=None):
    f.create_dataset(name, data=np.asarray(data, dtype), track_times=False)

GENES = ["CD3D", "EPCAM", "EMPTY"]
T, W, H = 64, 150, 100                       # 格点数；2 µm 间距，跨 3 × 2 个 tile
# 基因、格点 x、格点 y、UMI、其中的外显子 UMI。同一位置可以出现两次；300 必须拆成两条。
RECORDS = [(0, 3, 5, 2, 1), (0, 3, 5, 1, 1), (0, 149, 99, 300, 280), (0, 70, 5, 1, 0), (1, 10, 70, 4, 4), (1, 63, 63, 9, 0)]
SQUARE = np.array([[-6, -6], [6, -6], [6, 6], [-6, 6]], "f4")

def write(path, full=True):
    with h5py.File(path, "w", libver="earliest", track_order=False) as f:
        f.attrs.update(format="iSOV", version="1.1", platform="example", sample="demo", spot_shape="square")
        for k, v in dict(unit_um=2.0, spot_um=2.0).items(): f.attrs[k] = np.float64(v)
        f.attrs["origin_um"] = np.array([10.0, 0.0])
        for k, v in dict(tile_size=T, width=W, height=H).items(): f.attrs[k] = np.uint32(v)

        rows = []
        for g, x, y, n, e in RECORDS:
            while n:
                c = min(n, 255); rows.append((g, int(morton(x // T, y // T)), (y % T) * T + x % T, c, min(e, c))); n -= c; e -= min(e, c)
        r = np.array(sorted(rows, key=lambda r: r[:3]))
        blocks, size = np.unique(r[:, :2], axis=0, return_counts=True)
        G = range(len(GENES)); ptr = lambda c: np.r_[0, np.cumsum(c)].astype("u8")
        f.create_dataset("genes/id", data=texts([f"ENSG{i}" for i in G]), track_times=False)
        f.create_dataset("genes/name", data=texts(GENES), track_times=False)
        put(f, "genes/total", [r[r[:, 0] == g, 3].sum() for g in G], "u8")
        put(f, "genes/record_ptr", ptr([(r[:, 0] == g).sum() for g in G]))
        put(f, "genes/block_ptr", ptr([(blocks[:, 0] == g).sum() for g in G]))
        put(f, "blocks/tile", blocks[:, 1], "u4"); put(f, "blocks/n", size, "u4")
        put(f, "records/pos", r[:, 2], "u2"); put(f, "records/count", r[:, 3], "u1")
        f.attrs["n_records"] = np.uint64(len(r)); f.attrs["total_count"] = np.uint64(r[:, 3].sum())

        d = np.zeros((H, W), "u4")
        for _, x, y, n, _ in RECORDS: d[y, x] += n
        f.create_group("density").attrs.update(base_level=np.uint32(0), n_levels=np.uint32(2))
        put(f, "density/level_0", d)
        put(f, "density/level_1", d.reshape(H // 2, 2, W // 2, 2).sum((1, 3)), "u4")
        step = {"action": "import", "software": "conformance.py", "time": "2026-12-22T00:00:00Z", "inputs": []}
        f.create_dataset("provenance/0", data=texts([json.dumps(step)]), track_times=False)
        if not full: return

        put(f, "records/exon", r[:, 4], "u1")
        put(f, "genes/exon_total", [r[r[:, 0] == g, 4].sum() for g in G], "u8")

        # 捕获点：x < 100 的格点都有，x < 60 在组织内。
        cy, cx = np.mgrid[0:H, 0:100].reshape(2, -1)
        key = np.c_[morton(cx // T, cy // T), cy % T * T + cx % T, np.where(cx < 60, 2, 1)].astype("i8")
        key = key[np.lexsort((key[:, 1], key[:, 0]))]
        tile, n = np.unique(key[:, 0], return_counts=True)
        put(f, "capture/tile", tile, "u4"); put(f, "capture/n", n, "u4")
        put(f, "capture/pos", key[:, 1], "u2"); put(f, "capture/state", key[:, 2], "u1")
        f["capture"].attrs.update(n_in_tissue=np.uint64(60 * H), n_outside_tissue=np.uint64(40 * H), n_tissue_unknown=np.uint64(0))

        f.attrs["pixel_transform"] = np.array([.5, 0, 10, 0, .5, 0])
        img = f.create_group("images/stain")
        img.attrs.update(transform=np.array([4., 0, 10, 0, 4, 0]), window=np.array([0., 74]), width=np.uint32(75), height=np.uint32(50), n_levels=np.uint32(2))
        px = np.tile(np.arange(75, dtype="u2"), (50, 1))
        put(img, "level_0", px); put(img, "level_1", px[::2, ::2])

        # 细胞：第一个中心为负，所以索引原点左移一个 tile；三角形也是合法轮廓。
        shapes = {"left": SQUARE + [-3, 20], "a": SQUARE + [40, 30], "三角": np.array([[90, 40], [100, 40], [95, 55]], "f4")}
        side, origin = 64.0, np.array([-64.0, 0])
        mid = {k: (v.min(0) + v.max(0)) / 2 for k, v in shapes.items()}
        code = {k: int(morton(*((m - origin) // side).astype(int))) for k, m in mid.items()}
        order = sorted(shapes, key=code.get)
        s = f.create_group("segmentations/cells")
        s.attrs.update(n_cells=np.uint64(3), tile_um=side, tile_origin_um=origin, max_radius_um=7.5, median_diameter_um=13.5, source="cells.geojson")
        s.create_dataset("cell_id", data=texts(order), track_times=False)
        put(s, "tile", [code[k] for k in order], "u4"); put(s, "vertex_ptr", ptr([len(shapes[k]) for k in order]))
        put(s, "vertices", np.concatenate([shapes[k] for k in order]), "f4"); put(s, "center", [mid[k] for k in order], "f4")
        m = s.create_group("metadata/type"); m.attrs["kind"] = "category"
        m.create_dataset("label", data=texts(["T", "B"]), track_times=False); put(m, "code", [0, 65535, 1], "u2")
        m = s.create_group("metadata/score"); m.attrs["kind"] = "continuous"; put(m, "value", [.5, np.nan, 2], "f4")

        rows = [("m1", "a", 0, 16.5, 11.0), ("m2", "UNASSIGNED", 0, 16.5, 11.0), ("m3", "", 1, 200.25, 11.0)]
        blobs = ["".join(v + "\0" for r_ in part for v in r_[:2]).encode() for part in (rows[:2], rows[2:])]
        put(f, "transcripts/tile", morton([0, 1], [0, 0])); put(f, "transcripts/ptr", ptr([2, 1])); put(f, "transcripts/byte_ptr", ptr([len(b) for b in blobs]))
        put(f, "transcripts/gene", [r_[2] for r_ in rows], "u4"); put(f, "transcripts/x_um", [r_[3] for r_ in rows], "f8"); put(f, "transcripts/y_um", [r_[4] for r_ in rows], "f8")
        f.create_dataset("transcripts/columns", data=texts(["transcript_id", "cell_id"]), track_times=False)
        put(f, "transcripts/text", np.frombuffer(b"".join(blobs), "u1"))

def replace(f, name, data, dtype=None):
    data = np.asarray(data, dtype or f[name].dtype); del f[name]; put(f, name, data)

def poke(name, index, value):
    def change(f): f[name][index] = value
    return change

def attr(name, value, at="/"):
    def change(f):
        if value is None: del f[at].attrs[name]
        else: f[at].attrs[name] = value
    return change

def drop(name):
    def change(f): del f[name]
    return change

def retype(name, dtype): return lambda f: replace(f, name, f[name][:], dtype)
def cut(name): return lambda f: replace(f, name, f[name][:-1])

def swap(name, a, b):
    def change(f):
        v = f[name][:]; v[[a, b]] = v[[b, a]]; f[name][:] = v
    return change

def newer(f):
    f.attrs["version"] = "1.9"; f.attrs["future"] = 1; f.create_group("future")["x"] = [1]

S = "segmentations/cells"
# 每一项：改动，应报告的代码，应指出的位置。
BROKEN = [
    (attr("version", "2.0"), "unsupported_version", "/@version"),
    (attr("version", "one"), "bad_value", "/@version"),
    (attr("sample", None), "missing", "/@sample"),
    (attr("sample", 3), "wrong_type", "/@sample"),
    (attr("unit_um", None), "missing", "/@unit_um"),
    (attr("unit_um", -1.0), "bad_value", "/@unit_um"),
    (attr("unit_um", "2 um"), "wrong_type", "/@unit_um"),
    (attr("origin_um", [1.0]), "wrong_length", "/@origin_um"),
    (attr("tile_size", 100), "bad_value", "/@tile_size"),
    (attr("width", 149), "out_of_bounds", "/records/pos"),
    (attr("spot_shape", "hexagon"), "bad_value", "/@spot_shape"),
    (attr("n_records", 5), "bad_total", "/@n_records"),
    (attr("total_count", 5), "bad_total", "/@total_count"),
    (drop("records"), "missing", "/records"),
    (drop("genes/name"), "missing", "/genes/name"),
    (cut("genes/name"), "wrong_length", "/genes/name"),
    (cut("genes/record_ptr"), "wrong_length", "/genes/record_ptr"),
    (poke("genes/record_ptr", 1, 99), "bad_index", "/genes/record_ptr"),
    (poke("genes/total", 1, 14), "bad_total", "/genes/total"),
    (poke("genes/exon_total", 1, 5), "bad_total", "/genes/exon_total"),
    (drop("genes/exon_total"), "missing", "/genes/exon_total"),
    (swap("blocks/tile", 0, 1), "bad_order", "/blocks/tile"),
    (poke("blocks/n", 0, 3), "bad_index", "/blocks/n"),
    (retype("blocks/tile", "i8"), "wrong_type", "/blocks/tile"),
    (swap("records/pos", 3, 4), None, None),   # 300 拆成的两条位置相同，交换后仍然有效
    (poke("records/pos", 0, 4000), "bad_order", "/records/pos"),
    (poke("records/pos", 0, 5000), "out_of_bounds", "/records/pos"),
    (retype("genes/total", ">u8"), "wrong_type", "/genes/total"),
    (retype("records/pos", "u4"), "wrong_type", "/records/pos"),
    (poke("records/count", 0, 0), "bad_value", "/records/count"),
    (poke("records/count", 0, 7), "bad_total", "/genes/total"),
    (cut("records/count"), "wrong_length", "/records/count"),
    (poke("records/exon", 2, 9), "bad_value", "/records/exon"),
    (drop("density/level_1"), "missing", "/density/level_1"),
    (poke("density/level_1", (0, 0), 1), "bad_total", "/density/level_1"),
    # 总数不变、只是放错了格子。
    (lambda f: replace(f, "density/level_0", np.roll(f["density/level_0"][:], 1, 1)), "bad_total", "/density"),
    (lambda f: replace(f, "density/level_0", f["density/level_0"][:-1]), "wrong_length", "/density/level_0"),
    (poke("capture/state", 0, 7), "bad_value", "/capture/state"),
    (poke("capture/pos", 1, 0), "bad_order", "/capture/pos"),
    (poke("capture/n", 0, 1), "bad_index", "/capture/n"),
    (attr("n_in_tissue", 1, "capture"), "bad_total", "/capture/@n_in_tissue"),
    (attr("transform", [0.0] * 6, "images/stain"), "bad_value", "/images/stain/@transform"),
    (attr("width", 76, "images/stain"), "wrong_length", "/images/stain/level_0"),
    (retype("images/stain/level_1", "f4"), "wrong_type", "/images/stain/level_1"),
    (attr("n_cells", 4, S), "bad_total", f"/{S}/@n_cells"),
    (attr("tile_origin_um", None, S), "bad_index", f"/{S}/tile"),
    (attr("max_radius_um", 1.0, S), "bad_value", f"/{S}/@max_radius_um"),
    (swap(f"{S}/tile", 0, 2), "bad_order", f"/{S}/tile"),
    (poke(f"{S}/vertices", (0, 0), np.nan), "bad_value", f"/{S}/vertices"),
    (poke(f"{S}/vertex_ptr", 1, 2), "bad_value", f"/{S}/vertices"),
    (poke(f"{S}/center", (0, 0), 5), "bad_value", f"/{S}/center"),
    (drop(f"{S}/center"), "missing", f"/{S}/center"),
    (attr("kind", "text", f"{S}/metadata/type"), "bad_value", f"/{S}/metadata/type/@kind"),
    (poke(f"{S}/metadata/type/code", 0, 2), "out_of_bounds", f"/{S}/metadata/type/code"),
    (cut(f"{S}/metadata/score/value"), "wrong_length", f"/{S}/metadata/score/value"),
    (poke("transcripts/gene", 0, 3), "out_of_bounds", "/transcripts/gene"),
    (poke("transcripts/x_um", 0, 900), "out_of_bounds", "/transcripts/x_um"),
    (poke("transcripts/text", 2, 65), "bad_index", "/transcripts/text"),
    (lambda f: replace(f, "provenance/0", texts(["not json"]), h5py.string_dtype("utf-8", 8)), "bad_value", "/provenance/0"),
]
WARNED = [
    (newer, "newer_version", "/@version"),
    (drop("provenance"), "unknown_origin", "/provenance"),
    (lambda f: replace(f, "genes/id", texts(["A", "A", "B"]), h5py.string_dtype("utf-8", 1)), "duplicate_gene", "/genes/id"),
]

def contents(path):
    out = {}
    with h5py.File(path) as f:
        def visit(name, o):
            value = (o.dtype.str, o.shape, o[()].tobytes()) if isinstance(o, h5py.Dataset) else None
            out[name] = (value, {k: np.asarray(v).tolist() for k, v in o.attrs.items()})
        visit("/", f); f.visititems(visit)
    return out

def main(isov):
    def call(*args, code=0):
        p = subprocess.run([isov, "--quiet", *map(str, args)], capture_output=True, text=True)
        assert p.returncode == code, (args, p.returncode, p.stdout, p.stderr)
        return json.loads(p.stdout)

    with tempfile.TemporaryDirectory() as d:
        path = Path(d) / "a.isov"
        for full in (False, True):
            write(path, full)
            v = call("validate", path)
            assert v["valid"] and v["errors"] == v["warnings"] == [], v
        assert v["checked"] == {"records": 7, "capture_spots": 100 * H, "cells": 3, "transcripts": 3}, v
        info = call("info", path)
        assert (info["total_umi"], info["exon_umi"], info["transcripts"]["rows"]) == (317, 286, 3), info
        rows = call("query", path, "--genes", ",".join(GENES))["rows"]
        want = {("CD3D", 3, 5): 3, ("CD3D", 149, 99): 300, ("CD3D", 70, 5): 1, ("EPCAM", 10, 70): 4, ("EPCAM", 63, 63): 9}
        assert {(g, (x - 11) / 2, (y - 1) / 2): n for g, x, y, n in rows} == want, rows
        cells = call("cells", path, "--bbox=-20,0,110,100")
        assert sorted(r[0] for r in cells["rows"]) == ["a", "left", "三角"], cells

        # 仓库里的标准样例与这个脚本写出的内容一致。
        for name, full in (("minimal", False), ("full", True)):
            write(path, full)
            sample = Path(__file__).parents[2] / f"examples/format/{name}.isov"
            assert contents(sample) == contents(path), f"{sample}: run conformance.py --write examples/format"
            assert call("validate", sample)["valid"]

        for change, code, at in BROKEN + WARNED:
            write(path)
            with h5py.File(path, "r+") as f: change(f)
            ok = code is None or any(change is w[0] for w in WARNED)
            v = call("validate", path, code=0 if ok else 3)
            found = [(e["code"], e["at"]) for e in v["errors"] + v["warnings"]]
            assert v["valid"] == ok and (code is None and not found or (code, at) in found), (code, at, v)
        # 压缩块损坏：别的部分仍然要检查完。
        write(path)
        with h5py.File(path, "r+") as f:
            data = f["records/count"][:]; del f["records/count"]
            ds = f.create_dataset("records/count", data=data, chunks=(4,), compression="gzip")
            ds.id.write_direct_chunk((0,), b"not deflate"); f.attrs["sample"] = 3
        found = {(e["code"], e["at"]) for e in call("validate", path, code=3)["errors"]}
        assert {("unreadable", "/records"), ("wrong_type", "/@sample")} <= found, found
    print(f"conformance ok: 2 valid files, {len(BROKEN)} changes to a valid file, {len(WARNED)} warnings")

if sys.argv[1] == "--write":
    out = Path(sys.argv[2]); out.mkdir(parents=True, exist_ok=True)
    write(out / "minimal.isov", False); write(out / "full.isov", True)
else:
    main(sys.argv[1])
