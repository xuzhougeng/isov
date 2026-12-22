"""生成各平台原始格式的模拟数据，真值保存在 truth.parquet。

场景取自设计讨论：小 T 细胞夹在大上皮细胞之间，厂商分割漏掉了它们，
T 细胞 marker 因此被分给周围的大细胞。
"""
import gzip, json, sys
from pathlib import Path

import h5py, numpy as np, pandas as pd, pyarrow as pa, pyarrow.parquet as pq, tifffile

out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
np.seterr(all="ignore")  # macOS Accelerate 的 matmul 会误报
rng = np.random.default_rng(1)
SIDE = 1200            # DNB 数，0.5 µm 间距，共 600 µm
GENES = ["CD3D", "CD3E", "TRAC", "CD247", "EPCAM", "KRT8", "KRT19", "VIM"] + [f"BG{i}" for i in range(40)]

# 细胞：大上皮细胞排成抖动网格，部分空隙里有小 T 细胞。单位 µm。
big, small = [], []
for gy in range(40):
    for gx in range(40):
        c = np.array([gx * 15 + 7.5 + (gy % 2) * 4, gy * 15 + 7.5]) + rng.normal(0, 0.8, 2)
        if (gx * 7 + gy * 3) % 11 == 0:
            small.append((c, 2.6 + rng.random() * 0.5))
        else:
            big.append((c, 6.2 + rng.random()))
rows = []
def scatter(c, r, gene, n):
    a, d = rng.random(n) * 2 * np.pi, r * np.sqrt(rng.random(n))
    rows.append((np.full(n, GENES.index(gene)), c[0] + d * np.cos(a), c[1] + d * np.sin(a)))
for c, r in big:
    for g in ("EPCAM", "KRT8", "KRT19"): scatter(c, r, g, rng.poisson(14))
    for g in rng.integers(8, 48, 60): scatter(c, r, GENES[g], 1)
for c, r in small:
    for g in ("CD3D", "CD3E", "TRAC", "CD247"): scatter(c, r, g, rng.poisson(6) + 2)
    for g in rng.integers(8, 48, 15): scatter(c, r, GENES[g], 1)
g, x, y = (np.concatenate(v) for v in zip(*rows))
ok = (x >= 0) & (y >= 0) & (x < SIDE / 2) & (y < SIDE / 2)
g, x, y = g[ok], x[ok], y[ok]

def lattice(unit):
    d = pd.DataFrame({"g": g, "x": (x / unit).astype(int), "y": (y / unit).astype(int)})
    return d.groupby(["g", "x", "y"]).size().reset_index(name="n")

def save_truth(name, d, unit):
    pd.DataFrame({"gene": [GENES[i] for i in d.g], "x": (d.x + .5) * unit, "y": (d.y + .5) * unit, "n": d.n}).to_parquet(out / f"{name}.truth.parquet")

# 核染色，0.5 µm/像素；厂商分割：只有大细胞，且半径偏大（漏掉 T 细胞）。
yy, xx = np.mgrid[0:SIDE, 0:SIDE] / 2
img = np.full((SIDE, SIDE), 180.0); mask = np.zeros((SIDE, SIDE), np.uint32); best = np.full((SIDE, SIDE), 9e9)
def window(c, r):
    s = [slice(max(0, int((c[k] - r) * 2)), min(SIDE, int((c[k] + r) * 2) + 2)) for k in (1, 0)]
    return tuple(s)
for c, r in big + small:
    w = window(c, r); d = np.hypot(xx[w] - c[0], yy[w] - c[1])
    img[w] += 2600 / (1 + np.exp((d - r * 0.55) * 3))
for i, (c, r) in enumerate(big):
    w = window(c, r + 3); d = np.hypot(xx[w] - c[0], yy[w] - c[1])
    hit = (d < r + 2.2) & (d < best[w]); mask[w][hit] = i + 1; best[w][hit] = d[hit]
img = (img + rng.normal(0, 40, img.shape)).clip(0, 65535).astype("u2")
tifffile.imwrite(out / "ssdna.tif", img, tile=(256, 256), compression="zlib")
tifffile.imwrite(out / "mask.tif", mask, compression="lzw")

# ---- Stereo-seq GEM / GEF / cellbin ----
d = lattice(0.5); save_truth("stereo", d, 0.5)
# 外显子 UMI 是每条记录 UMI 的一部分。用单独的随机数，不影响其他平台的数据。
d["e"] = np.random.default_rng(7).binomial(d.n, 0.7)
pd.DataFrame({"gene": [GENES[i] for i in d.g], "x": (d.x + .5) * .5, "y": (d.y + .5) * .5, "n": d.e}).to_parquet(out / "stereo.exon.truth.parquet")
with gzip.open(out / "stereo.gem.gz", "wt") as f:
    f.write("#FileFormat=GEMv0.2\n#BinSize=1\n#OffsetX=0\n#OffsetY=0\ngeneID\tgeneName\tx\ty\tMIDCount\tExonCount\n")
    s = d.sample(frac=1, random_state=0)
    for a, b, c, n, e in zip(s.g, s.x, s.y, s.n, s.e): f.write(f"ENS{a:05}\t{GENES[a]}\t{b}\t{c}\t{n}\t{e}\n")
s = d.sort_values("g", kind="stable")
cnt = np.bincount(s.g, minlength=len(GENES))
with h5py.File(out / "stereo.gef", "w", libver="earliest") as f:
    e = np.zeros(len(s), [("x", "<i4"), ("y", "<i4"), ("count", "u1")]); e["x"], e["y"], e["count"] = s.x, s.y, s.n
    k = np.zeros(len(GENES), [("geneID", "S64"), ("geneName", "S64"), ("offset", "<u4"), ("count", "<u4")])
    k["geneID"] = [f"ENS{i:05}" for i in range(len(GENES))]; k["geneName"] = GENES; k["count"] = cnt; k["offset"] = np.r_[0, np.cumsum(cnt)[:-1]]
    f.create_dataset("geneExp/bin1/expression", data=e, chunks=(5000,), compression="gzip")
    f.create_dataset("geneExp/bin1/exon", data=s.e.to_numpy("u1"), chunks=(5000,), compression="gzip")
    f.create_dataset("geneExp/bin1/gene", data=k, chunks=(20,), compression="gzip")
ang = np.linspace(0, 2 * np.pi, 16, endpoint=False)
with h5py.File(out / "stereo.cellbin.gef", "w") as f:
    c = np.zeros(len(big), [("id", "<u4"), ("x", "<i4"), ("y", "<i4"), ("offset", "<u4"), ("area", "<u2")])
    b = np.full((len(big), 32, 2), 32767, "<i2")
    for i, (p, r) in enumerate(big):
        c[i] = (i + 1, int(p[0] * 2), int(p[1] * 2), 0, 0)
        b[i, :16, 0] = np.round(np.cos(ang) * (r + 2) * 2); b[i, :16, 1] = np.round(np.sin(ang) * (r + 2) * 2)
    f["cellBin/cell"] = c; f["cellBin/cellBorder"] = b

# ---- Visium HD：图像相对方格旋转 1.2°，0.4 µm/像素 ----
d = lattice(2.0); save_truth("hd", d, 2.0)
N = SIDE // 4
root = out / "hd" / "binned_outputs" / "square_002um"; (root / "spatial").mkdir(parents=True, exist_ok=True)
codes = [f"s_002um_{r:05}_{c:05}-1" for r in range(N) for c in range(N)]
from scipy.sparse import csc_matrix
m = csc_matrix((d.n, (d.g, d.y * N + d.x)), shape=(len(GENES), N * N))
with h5py.File(root / "filtered_feature_bc_matrix.h5", "w") as f:
    for k, v in dict(data=m.data.astype("i4"), indices=m.indices.astype("i8"), indptr=m.indptr.astype("i8"), shape=np.array(m.shape, "i4"), barcodes=np.array(codes, "S")).items():
        f.create_dataset(f"matrix/{k}", data=v, chunks=True, compression="gzip")
    f["matrix/features/id"] = np.array([f"ENS{i:05}" for i in range(len(GENES))], "S"); f["matrix/features/name"] = np.array(GENES, "S")
t = np.deg2rad(1.2); R = np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]]) / 0.4; shift = np.array([60.0, 25.0])
def to_px(p): return np.asarray(p) @ R.T + shift
# 坐标表列出整块芯片：矩阵只含组织内的方格，外圈 20 行 20 列在组织外。
A = N + 20
rr, cc = np.divmod(np.arange(A * A), A); px = to_px(np.c_[(cc + .5) * 2, (rr + .5) * 2])
pq.write_table(pa.table({"barcode": [f"s_002um_{r:05}_{c:05}-1" for r, c in zip(rr, cc)], "in_tissue": ((rr < N) & (cc < N)).astype("i4"), "array_row": rr, "array_col": cc, "pxl_row_in_fullres": px[:, 1], "pxl_col_in_fullres": px[:, 0]}), root / "spatial" / "tissue_positions.parquet")
H = 1650; uu = (np.stack(np.mgrid[0:H, 0:H][::-1], -1) + .5 - shift) @ np.linalg.inv(R).T * 2
ix = uu.astype(int).clip(0, SIDE - 1); v = img[ix[..., 1], ix[..., 0]].astype(float); v[(uu < 0).any(-1) | (uu >= SIDE).any(-1)] = 0
v = (v / 3000).clip(0, 1)[..., None]; he = (255 * (1 - v * np.array([.45, .7, .25]))).astype("u1")
tifffile.imwrite(out / "hd" / "he.tif", he, photometric="rgb", tile=(512, 512), compression="jpeg" if "--jpeg" in sys.argv else "zlib")
seg = out / "hd" / "segmented_outputs"; seg.mkdir(exist_ok=True)
feats = []
for i, (p, r) in enumerate(big):
    ring = to_px(np.c_[p[0] + np.cos(ang) * (r + 2), p[1] + np.sin(ang) * (r + 2)]).tolist()
    feats.append({"type": "Feature", "geometry": {"type": "Polygon", "coordinates": [ring + ring[:1]]}, "properties": {"cell_id": i + 1}})
json.dump({"type": "FeatureCollection", "features": feats}, open(seg / "cell_segmentations.geojson", "w"))

# ---- 百创 S3000：六角排列，3.5 µm 间距，像素坐标 0.35 µm/像素 ----
pitch = 3.5; r_h = pitch * np.sqrt(.75)
rows_, cols_ = int(600 / r_h), int(600 / pitch)
pos = np.array([[c * pitch + (r % 2) * pitch / 2 + 1, r * r_h + 1] for r in range(rows_) for c in range(cols_)])
from scipy.spatial import cKDTree
_, near = cKDTree(pos).query(np.c_[x, y])
d = pd.DataFrame({"g": g, "s": near}).groupby(["g", "s"]).size().reset_index(name="n")
b = out / "bmk"; b.mkdir(exist_ok=True)
names = [f"BC{i:07}" for i in range(len(pos))]
gzip.open(b / "barcodes.tsv.gz", "wt").write("\n".join(names) + "\n")
gzip.open(b / "features.tsv.gz", "wt").write("".join(f"ENS{i:05}\t{n}\tGene Expression\n" for i, n in enumerate(GENES)))
order = rng.permutation(len(pos)); bp = np.round(pos / .35, 3)
gzip.open(b / "barcodes_pos.tsv.gz", "wt").write("".join(f"{names[i]}\t{bp[i,0]}\t{bp[i,1]}\n" for i in order)
    # 坐标表里有、矩阵里没有的 300 个捕获点。
    + "".join(f"EX{i:07}\t{round((i * pitch + 1) / .35, 3)}\t{round((rows_ * r_h + 20) / .35, 3)}\n" for i in range(300)))
with gzip.open(b / "matrix.mtx.gz", "wt") as f:
    f.write(f"%%MatrixMarket matrix coordinate integer general\n%\n{len(GENES)} {len(pos)} {len(d)}\n")
    for a, s_, n in zip(d.g, d.s, d.n): f.write(f"{a+1} {s_+1} {n}\n")
pd.DataFrame({"gene": [GENES[i] for i in d.g], "x": pos[d.s, 0], "y": pos[d.s, 1], "n": d.n}).to_parquet(out / "bmk.truth.parquet")

# ---- Xenium：单分子坐标，含低质量记录 ----
xe = out / "xenium"; xe.mkdir(exist_ok=True)
qv = np.where(rng.random(len(g)) < .1, 12.0, 35.0)
pq.write_table(pa.table({"transcript_id": np.arange(len(g)), "feature_name": pa.array([GENES[i] for i in g]).dictionary_encode(), "x_location": x.astype("f4"), "y_location": y.astype("f4"), "qv": qv.astype("f4")}), xe / "transcripts.parquet")
ids, vx, vy = [], [], []
for i, (p, r) in enumerate(big):
    for a in np.r_[ang, ang[0]]: ids.append(f"cell{i}-1"); vx.append(p[0] + np.cos(a) * (r + 2)); vy.append(p[1] + np.sin(a) * (r + 2))
pq.write_table(pa.table({"cell_id": ids, "vertex_x": np.array(vx, "f4"), "vertex_y": np.array(vy, "f4")}), xe / "cell_boundaries.parquet")
k = qv >= 20
pd.DataFrame({"gene": [GENES[i] for i in g[k]], "x": x[k], "y": y[k], "n": 1}).to_parquet(out / "xenium.truth.parquet")
json.dump({"big": [[*map(float, p), float(r)] for p, r in big], "small": [[*map(float, p), float(r)] for p, r in small]}, open(out / "cells.json", "w"))
# ---- 细胞 metadata：每个平台的编号写法不同，内容相同。故意缺最后 5 个细胞 ----
n = len(big); c = np.array([p for p, _ in big])
obs = pd.DataFrame({
    "cell_type": np.where(np.hypot(*(c - 300).T) < 150, "肿瘤", np.where(c[:, 0] < 300, "Epithelium, left", "Epithelium/right")),
    "leiden": (c[:, 1] // 50).astype(int),
    "total_umis": rng.poisson(90, n) * 7 + np.arange(n) % 5,
    "pct_mito": np.where(rng.random(n) < .1, np.nan, rng.random(n) * 12),
    "note": [f"cell number {i}" for i in range(n)],
})
obs.to_parquet(out / "obs.truth.parquet")
obs[:-5].set_axis([str(i + 1) for i in range(n - 5)]).sample(frac=1, random_state=0).to_csv(out / "stereo.obs.csv")
obs[:-5].assign(barcode=[f"cellid_{i + 1:09}-1" for i in range(n - 5)]).to_csv(out / "hd.obs.tsv.gz", sep="\t", index=False)
obs[:-5].set_axis([f"cell{i}-1" for i in range(n - 5)]).to_parquet(out / "xenium.obs.parquet")
print("cells", len(big), "missed T cells", len(small), "molecules", len(g))
