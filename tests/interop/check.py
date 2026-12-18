"""用 isov 导入各平台数据，再与真值逐条比较；另用 h5py 按格式文档独立读取一遍。

用法：python check.py DATA_DIR [ISOV_BINARY]
"""
import io, json, subprocess, sys
from pathlib import Path

import h5py, numpy as np, pandas as pd

data = Path(sys.argv[1]); isov = sys.argv[2] if len(sys.argv) > 2 else "target/release/isov"
cells = json.load(open(data / "cells.json"))

def run(*args, ok=True):
    p = subprocess.run([isov, "--quiet", *map(str, args)], capture_output=True, text=True)
    assert (p.returncode == 0) == ok, (args, p.returncode, p.stderr)
    return p

def call(*args): return json.loads(run(*args).stdout)

def morton_decode(c):
    def squash(v):
        v = v & 0x55555555
        v = (v | v >> 1) & 0x33333333
        v = (v | v >> 2) & 0x0F0F0F0F
        v = (v | v >> 4) & 0x00FF00FF
        return (v | v >> 8) & 0x0000FFFF
    return squash(c), squash(c >> 1)

def read_h5py(path):
    parts = []
    with h5py.File(path) as f:
        T, u, o = int(f.attrs["tile_size"]), f.attrs["unit_um"], f.attrs["origin_um"]
        for g, name in enumerate(f["genes/name"].asstr()[:]):
            (r0, r1), (b0, b1) = f["genes/record_ptr"][g:g+2], f["genes/block_ptr"][g:g+2]
            tx, ty = morton_decode(np.repeat(f["blocks/tile"][b0:b1], f["blocks/n"][b0:b1]))
            pos = f["records/pos"][r0:r1].astype("u4")
            parts.append(pd.DataFrame({"gene": name, "x": (tx * T + pos % T + .5) * u + o[0], "y": (ty * T + pos // T + .5) * u + o[1], "n": f["records/count"][r0:r1].astype(int)}))
        assert f["density/level_%d" % f["density"].attrs["base_level"]][:].sum() == f.attrs["total_count"]
    return pd.concat(parts)

def capture_h5py(path):
    """按格式文档独立读取捕获点：中心坐标（微米）和状态。"""
    with h5py.File(path) as f:
        if "capture" not in f: return None
        T, u, o, c = int(f.attrs["tile_size"]), f.attrs["unit_um"], f.attrs["origin_um"], f["capture"]
        tx, ty = morton_decode(np.repeat(c["tile"][:], c["n"][:])); pos = c["pos"][:].astype("u4")
        return pd.DataFrame({"x": (tx * T + pos % T + .5) * u + o[0], "y": (ty * T + pos // T + .5) * u + o[1], "state": c["state"][:]})

def check_capture(name, path, spots):
    d = capture_h5py(path)
    if name == "visium_hd":
        assert spots == {"in_tissue": 300**2, "outside_tissue": 320**2 - 300**2, "tissue_unknown": 0}, spots
        assert len(d) == 320**2 and ((d.state == 2) == ((d.x < 600) & (d.y < 600))).all()
        q = lambda b: call("query", path, "--genes", "CD3D", "--bbox", b)
        assert q("590,100,610,110")["capture_spots"] == {"in_tissue": 25, "outside_tissue": 25, "tissue_unknown": 0}
        empty = q("700,100,710,110")
        assert empty["total_rows"] == 0 and sum(empty["capture_spots"].values()) == 0
    elif name == "bmk":
        n = pd.read_csv(data / "bmk/barcodes_pos.tsv.gz", sep="\t", header=None)
        assert spots == {"in_tissue": 0, "outside_tissue": 0, "tissue_unknown": len(n)} and (d.state == 3).all(), spots
        from scipy.spatial import cKDTree
        assert cKDTree(n[[1, 2]] * .35).query(d[["x", "y"]])[0].max() < 0.15
    else:
        assert spots is None and d is None, (name, spots)

def table(d, step):
    k = pd.DataFrame({"gene": d.gene, "x": np.round(d.x / step).astype(int), "y": np.round(d.y / step).astype(int), "n": d.n})
    return k.groupby(["gene", "x", "y"]).n.sum()

def same(a, b, tol):
    """坐标只允许量化误差；逐基因比较排序后的坐标。"""
    if tol == 0:
        x, y = table(a, 0.01), table(b, 0.01)
        assert x.equals(y), (len(x), len(y))
        return
    from scipy.spatial import cKDTree
    for g, t in b.groupby("gene"):
        s = a[a.gene == g]
        assert s.n.sum() == t.n.sum(), (g, s.n.sum(), t.n.sum())
        assert cKDTree(s[["x", "y"]]).query(t[["x", "y"]])[0].max() <= tol, g

def mask_agreement(path):
    """把轮廓重新填成标签图，与导入前的 mask 逐像素比较。"""
    import tifffile
    from PIL import Image, ImageDraw
    mask = tifffile.imread(data / "mask.tif"); h, w = mask.shape; K = 4
    img = Image.new("I", (w * K, h * K)); draw = ImageDraw.Draw(img)
    for id, _, _, v in call("cells", path, "--bbox", "0,0,600,600", "--limit", 99999, "--vertices")["rows"]:
        draw.polygon([(x * 2 * K - .5, y * 2 * K - .5) for x, y in v], fill=int(id))
    got = np.asarray(img)[K // 2::K, K // 2::K]
    ok = (got == mask).mean()
    assert ok > 0.97, ok
    return ok

cases = {
    "stereo_gem": (["stereo.gem.gz", "--image", data/"ssdna.tif", "--cells", data/"mask.tif"], "stereo", 0),
    "stereo_gef": (["stereo.gef", "--image", data/"ssdna.tif", "--cells", data/"stereo.cellbin.gef"], "stereo", 0),
    "visium_hd": (["hd", "--image", data/"hd/he.tif", "--cells", data/"hd/segmented_outputs/cell_segmentations.geojson"], "hd", 0),
    "bmk": (["bmk"], "bmk", 0.15),
    "xenium": (["xenium", "--cells", data/"xenium/cell_boundaries.parquet"], "xenium", 0.08),
}
centers = np.array([c[:2] for c in cells["big"]])
for name, (args, truth, tol) in cases.items():
    out = data / f"{name}.isov"
    info = call("import", data / args[0], *args[1:], "-o", out, "--overwrite")
    want = pd.read_parquet(data / f"{truth}.truth.parquet")
    got = pd.read_csv(io.StringIO(run("query", out, "--genes", ",".join(sorted(set(want.gene))), "--format", "tsv").stdout), sep="\t").set_axis(["gene", "x", "y", "n"], axis=1)
    same(got, want, tol); same(read_h5py(out), want, tol)
    check_capture(name, out, info["capture_spots"])
    msg = f"{name:11} ok  records={info['records']} umi={info['total_umi']}"
    if info["cells"]:
        c = call("cells", out, "--bbox", "0,0,600,600", "--limit", 99999)
        # 标签图里被切成几块的细胞会有几条轮廓，按编号去重。
        ids = {r[0] for r in c["rows"]}
        assert len(ids) == len(centers), (len(ids), len(centers))
        if name == "stereo_gem":
            msg += f" cells={len(ids)} mask_pixels_matching={mask_agreement(out):.2%}"
        else:
            from scipy.spatial import cKDTree
            dist = cKDTree(np.array([r[1:3] for r in c["rows"]], float)).query(centers)[0]
            assert dist.max() < 0.6, (name, dist.max())
            msg += f" cells={len(ids)} center_error<={dist.max():.2f}um"
    if info["images"] and name == "visium_hd":
        a = np.array(info["images"][0]["pixel_to_um"]).reshape(2, 3)
        t = np.deg2rad(1.2); p = np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]]) / .4 @ [300, 200] + [60, 25]
        assert np.allclose(a @ [*p, 1], [300, 200], atol=1e-6), a
    print(msg)

def check_metadata(name, table, index_of):
    """导入 metadata，再按格式文档用 h5py 独立读取，按细胞编号逐个与真值比较。"""
    path = data / f"{name}.isov"
    info = call("add", path, "--metadata", data / table)
    layer = info["cells"][0]
    assert [c["name"] for c in layer["metadata"]] == ["cell_type", "leiden", "pct_mito", "total_umis"], layer
    assert any("note" in n for n in info["notes"]), info["notes"]
    truth = pd.read_parquet(data / "obs.truth.parquet")
    with h5py.File(path) as f:
        s = f["segmentations"][layer["name"]]
        row = np.array([index_of(i) for i in s["cell_id"].asstr()[:]])
        ptr, v = s["vertex_ptr"][:], s["vertices"][:]
        mid = np.array([(v[a:b].min(0) + v[a:b].max(0)) / 2 for a, b in zip(ptr, ptr[1:])])
        assert np.allclose(s["center"][:], mid)
        has = row < len(truth) - 5
        for c in ("cell_type", "leiden"):
            g = s["metadata"][c]; code = g["code"][:]
            assert g.attrs["kind"] == "category" and ((code == 65535) == ~has).all()
            assert (g["label"].asstr()[:][code[has]] == truth[c].astype(str).to_numpy()[row[has]]).all(), c
        for c in ("total_umis", "pct_mito"):
            g = s["metadata"][c]; got = g["value"][:]
            assert g.attrs["kind"] == "continuous" and np.isnan(got[~has]).all()
            assert np.allclose(got[has], truth[c].to_numpy()[row[has]], rtol=1e-6, equal_nan=True), c
    # 再加一次是替换，不是重复。
    assert call("add", path, "--metadata", data / table)["cells"][0]["metadata"] == layer["metadata"]
    r = call("cells", path, "--bbox", "100,100,140,140")
    i = r["columns"].index("total_umis")
    assert r["rows"] and all(q[i] == truth.total_umis[index_of(q[0])] for q in r["rows"])
    print(f"{name:11} metadata ok")

check_metadata("stereo_gem", "stereo.obs.csv", lambda i: int(i) - 1)
check_metadata("visium_hd", "hd.obs.tsv.gz", lambda i: int(i) - 1)
check_metadata("xenium", "xenium.obs.parquet", lambda i: int(i[4:-2]))

# 标记组的 UMI 等于各基因之和。
png = data / "sets.png"
one = call("render", data / "stereo_gem.isov", "--genes", "CD3D,TRAC", "-o", png)["genes"]
both = call("render", data / "stereo_gem.isov", "--markers", "T cell: TRAC, CD3D", "-o", png)["genes"]
assert both == [{"marker_set": "T cell", "genes": ["CD3D", "TRAC"], "color": one[0]["color"], "umi_in_view": sum(g["umi_in_view"] for g in one)}], both

# 几种软件的分割结果文件同名：各起名字放进同一个文件，分别取用。
import shutil, tifffile
from PIL import Image
f = data / "several.isov"
shutil.copy(data / "stereo_gem.isov", f)
alt = data / "alt"; alt.mkdir(exist_ok=True)
mask = tifffile.imread(data / "mask.tif")
half = np.where(np.arange(mask.shape[1]) < mask.shape[1] // 2, mask, 0).astype(mask.dtype)
Image.fromarray(half.astype("u2")).save(alt / "mask.png")
info = call("add", f, "--cells", f"Cellpose={alt / 'mask.png'}")
assert {c["name"]: c["source"] for c in info["cells"]} == {"mask": "mask.tif", "Cellpose": "mask.png"}, info["cells"]
with h5py.File(f) as h:
    s = h["segmentations/Cellpose"]
    assert s.attrs["source"] == "mask.png" and set(s["cell_id"].asstr()[:]) == {str(i) for i in np.unique(half) if i}
# 填充画出来的像素与原来的 mask 一致，颜色是指定的颜色。
for layer, want in [("Cellpose", half), ("mask", mask)]:
    r = call("render", f, "--bbox", "0,0,600,600", "--px", mask.shape[0], "--image", "none", "--cells", layer,
             "--cells-style", "mask", "--cells-color", "#F00", "--mask-opacity", 1, "-o", png)
    got = (np.asarray(Image.open(png)) == [255, 0, 0]).all(-1)
    assert r["cells_color"] == "#ff0000" and (got == (want > 0)).mean() > 0.97, (layer, (got == (want > 0)).mean())
g = call("render", f, "--genes", "CD3D,TRAC", "--colors", "#1030f0", "-o", png)["genes"]
assert [x["color"] for x in g] == ["#1030f0", one[1]["color"]], g
print("layers and colors ok")

# 面向 agent 的约定：错误是带稳定错误码的 JSON，退出码可区分。
def error(*args, code, exit_code):
    p = run(*args, ok=False)
    e = json.loads(p.stderr.strip().splitlines()[-1])["error"]
    assert (e["code"], p.returncode) == (code, exit_code) and p.stdout == "", (e, p.returncode)
    return e
f = data / "stereo_gem.isov"
assert "CD3D" in error("query", f, "--genes", "CD3Z", code="gene_not_found", exit_code=3)["hint"]
error("info", data / "nope", code="file_not_found", exit_code=3)
error("info", data / "cells.json", code="unrecognized_input", exit_code=3)
error("query", f, code="invalid_arguments", exit_code=2)
error("cells", f, "--bbox", "5,5,1,1", code="invalid_box", exit_code=3)
error("import", data / "stereo.gem.gz", "-o", f, code="output_exists", exit_code=3)
error("import", data / "xenium", "-o", data / "x.isov", "--image", data / "ssdna.tif", code="missing_pixel_size", exit_code=3)
error("add", data / "xenium.isov", "--metadata", data / "stereo.obs.csv", code="metadata_no_match", exit_code=3)
error("add", data / "bmk.isov", "--metadata", data / "stereo.obs.csv", code="layer_not_found", exit_code=3)
error("add", f, "--metadata", data / "stereo.obs.csv", "--metadata-layer", "nope", code="layer_not_found", exit_code=3)
error("add", f, "--cells", data / "mask.tif", code="duplicate_layer", exit_code=3)
error("add", f, "--cells", f"A={data / 'mask.tif'}", "--cells", f"A={alt / 'mask.png'}", code="duplicate_layer", exit_code=3)
error("render", f, "--genes", "CD3D", "--colors", "#f00,#0f0", "-o", png, code="too_many_colors", exit_code=3)
error("render", f, "--cells-color", "red", "-o", png, code="invalid_arguments", exit_code=2)
assert not list(data.glob("*.partial")), "失败后留下了临时文件"
assert call("info", data / "hd")["import_command"][0] == "isov"
assert call("query", f, "--genes", "EPCAM", "--limit", 5)["truncated"] is True
print("cli contract ok")
