"""同一份数据、同一个 h5py，比较三种取数方式。每次测量都在新进程里进行，重复 5 次取中位数。

  isov    按格式文档读取 .isov：先查基因索引，再只读视野对应的区间
  gef    读取厂商 GEF：基因是连续的，但要读完整个基因再按坐标筛选
  memory 把 GEF 整体读入内存后再查询

用法：python compare.py large.gef large.isov > compare.json
"""
import json, resource, subprocess, sys, time

import h5py, numpy as np

ROI = 100.0   # µm
UNIT = 0.5


def morton(x, y):
    r = 0
    for i in range(16):
        r |= (x >> i & 1) << 2 * i | (y >> i & 1) << 2 * i + 1
    return r


class Isov:
    def __init__(self, path):
        self.f = h5py.File(path)
        a = self.f.attrs
        self.t, self.unit, self.origin = int(a["tile_size"]), float(a["unit_um"]), a["origin_um"]
        self.ptr, self.blocks = self.f["genes/record_ptr"][:], self.f["genes/block_ptr"][:]
        self.names = {n: i for i, n in enumerate(self.f["genes/name"][:])}

    def roi(self, gene, box):
        g = self.names[gene]
        b0, b1 = self.blocks[g], self.blocks[g + 1]
        tiles, n = self.f["blocks/tile"][b0:b1], self.f["blocks/n"][b0:b1]
        start = self.ptr[g] + np.r_[0, np.cumsum(n.astype("u8"))]
        lo, hi = [np.floor((np.array(p) - self.origin) / self.unit).astype(int) for p in (box[:2], box[2:])]
        total = 0
        for ty in range(lo[1] // self.t, (hi[1] - 1) // self.t + 1):
            for tx in range(lo[0] // self.t, (hi[0] - 1) // self.t + 1):
                k = np.searchsorted(tiles, morton(tx, ty))
                if k < len(tiles) and tiles[k] == morton(tx, ty):
                    s = slice(int(start[k]), int(start[k + 1]))
                    pos, c = self.f["records/pos"][s].astype(int), self.f["records/count"][s]
                    x, y = tx * self.t + pos % self.t, ty * self.t + pos // self.t
                    total += int(c[(x >= lo[0]) & (x < hi[0]) & (y >= lo[1]) & (y < hi[1])].sum())
        return total


class Gef:
    def __init__(self, path, memory=False):
        self.f = h5py.File(path)
        g = self.f["geneExp/bin1/gene"][:]
        self.range = {n: (int(o), int(c)) for n, o, c in zip(g["geneName"], g["offset"], g["count"])}
        self.e = self.f["geneExp/bin1/expression"]
        if memory:
            self.e = self.e[:]

    def roi(self, gene, box):
        o, n = self.range[gene]
        e = self.e[o:o + n]
        lo, hi = np.array(box[:2]) / UNIT, np.array(box[2:]) / UNIT
        return int(e["count"][(e["x"] >= lo[0]) & (e["x"] < hi[0]) & (e["y"] >= lo[1]) & (e["y"] < hi[1])].sum())


def measure(kind, path):
    t = time.perf_counter()
    store = Isov(path) if kind == "isov" else Gef(path, kind == "memory")
    opened = time.perf_counter() - t
    out = {"open_ms": opened * 1e3, "genes": []}
    # 按丰度均匀取 40 个基因，各看一个不同的位置。
    rng = np.random.default_rng(3)
    for g in np.unique(np.geomspace(1, 25_000, 40).astype(int)) - 1:
        x, y = rng.uniform(3000, 6500, 2).round()
        t = time.perf_counter()
        umi = store.roi(f"GENE{g:05}".encode(), (x, y, x + ROI, y + ROI))
        out["genes"].append({"rank": int(g) + 1, "ms": (time.perf_counter() - t) * 1e3, "umi": umi})
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    out["peak_mb"] = peak / (1e6 if sys.platform == "darwin" else 1e3)
    return out


if __name__ == "__main__":
    if len(sys.argv) == 4 and sys.argv[1] in ("isov", "gef", "memory"):
        print(json.dumps(measure(sys.argv[1], sys.argv[2])))
        sys.exit()
    gef, isov = sys.argv[1:3]
    result = {}
    for kind, path in (("isov", isov), ("gef", gef), ("memory", gef)):
        # 重复 5 次，逐项取中位数，避免偶然的系统负载影响结论。
        runs = [json.loads(subprocess.check_output([sys.executable, __file__, kind, path, "-"])) for _ in range(5)]
        mid = lambda v: float(np.median(v))
        result[kind] = {k: mid([r[k] for r in runs]) for k in ("open_ms", "peak_mb")} | {
            "genes": [g | {"ms": mid([r["genes"][i]["ms"] for r in runs])} for i, g in enumerate(runs[0]["genes"])]}
    # 三种方式必须得到相同的 UMI 数。
    umi = [[g["umi"] for g in r["genes"]] for r in result.values()]
    assert umi[0] == umi[1] == umi[2], umi
    print(json.dumps(result))
