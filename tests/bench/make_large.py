"""生成整张 1 cm² Stereo-seq 芯片规模的模拟数据，用来测导入、打开和切换基因的开销。

用法：python make_large.py 输出目录 [百万条记录数，默认 300]
得到 large.gef、large_mask.tif（100 万个细胞）、large_ssdna.tif，均为 20000 × 20000。
"""
import sys
from pathlib import Path

import h5py, numpy as np, tifffile

out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
total = int(float(sys.argv[2]) * 1e6) if len(sys.argv) > 2 else 300_000_000
rng = np.random.default_rng(7)
SIDE, PITCH, GENES = 20_000, 20, 25_000
N = SIDE // PITCH

centre = (np.stack(np.mgrid[0:N, 0:N][::-1], -1) + 0.5) * PITCH + rng.normal(0, 2, (N, N, 2))
radius = rng.uniform(6, 11, (N, N))
# 组织是一个椭圆，内部疏密不同。
u = (centre / SIDE - 0.5) * 2
tissue = (u[..., 0] / 0.95) ** 2 + (u[..., 1] / 0.85) ** 2 < 1
weight = tissue * (0.4 + np.sin(u[..., 0] * 9) ** 2 * np.cos(u[..., 1] * 7) ** 2)
cdf = np.cumsum((weight / weight.sum()).ravel())

# 基因丰度按对数正态，最高的基因有几百万条记录，和真实数据一样悬殊。
share = np.sort(rng.lognormal(0, 2.2, GENES))[::-1]; share /= share.sum()
want = np.minimum(share * total * 1.02, 30e6).astype(int) + 1
names = np.array([f"GENE{i:05}" for i in range(GENES)], "S64")
record = np.dtype([("x", "<i4"), ("y", "<i4"), ("count", "u1")])
table = np.zeros(GENES, [("geneID", "S64"), ("geneName", "S64"), ("offset", "<u4"), ("count", "<u4")])
table["geneID"] = table["geneName"] = names

with h5py.File(out / "large.gef", "w") as f:
    data = f.create_dataset("geneExp/bin1/expression", (0,), record, maxshape=(None,), chunks=(1 << 18,), compression="gzip", compression_opts=1)
    done, pending, size = 0, [], 0
    for g in range(GENES):
        cell = np.searchsorted(cdf, rng.random(want[g])).clip(0, N * N - 1)
        p = centre.reshape(-1, 2)[cell] + rng.normal(0, 0.5, (want[g], 2)) * radius.ravel()[cell, None]
        p = p.astype(int).clip(0, SIDE - 1)
        code, n = np.unique(p[:, 0] * SIDE + p[:, 1], return_counts=True)
        e = np.empty(len(code), record)
        e["x"], e["y"], e["count"] = code // SIDE, code % SIDE, np.minimum(n, 255)
        table["offset"][g], table["count"][g] = done + size, len(e)
        pending.append(e); size += len(e)
        if size > 8e6 or g == GENES - 1:
            data.resize(done + size, 0); data[done:] = np.concatenate(pending)
            done, pending, size = done + size, [], 0
    f.create_dataset("geneExp/bin1/gene", data=table)
print("records", done, "largest gene", table["count"].max())

def bands(kind):
    for y0 in range(0, SIDE, 400):
        yy, xx = np.mgrid[y0:y0 + 400, 0:SIDE]
        gy, gx = yy // PITCH, xx // PITCH
        d = np.hypot(xx + 0.5 - centre[gy, gx, 0], yy + 0.5 - centre[gy, gx, 1])
        r = radius[gy, gx]
        if kind == "mask":
            full = np.where(d < r, gy * N + gx + 1, 0).astype("u4")
        else:
            full = (200 + 2500 / (1 + np.exp(d - r * 0.6)) + rng.normal(0, 40, d.shape)).clip(0, 65535).astype("u2")
        for x0 in range(0, SIDE, 400):
            yield full[:, x0:x0 + 400]

for kind, dtype in (("mask", "u4"), ("ssdna", "u2")):
    tifffile.imwrite(out / f"large_{kind}.tif", bands(kind), shape=(SIDE, SIDE), dtype=dtype, tile=(400, 400), compression="zlib", compressionargs={"level": 1}, bigtiff=True)
