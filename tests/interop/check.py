"""用 isov 导入各平台数据，再与真值逐条比较；另用 h5py 按格式文档独立读取一遍。

用法：python check.py DATA_DIR [ISOV_BINARY]
"""
import gzip, io, json, subprocess, sys, tempfile
from pathlib import Path

import h5py, numpy as np, pandas as pd, pyarrow.parquet as pq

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

def read_h5py(path, column="count"):
    parts = []
    with h5py.File(path) as f:
        T, u, o = int(f.attrs["tile_size"]), f.attrs["unit_um"], f.attrs["origin_um"]
        for g, name in enumerate(f["genes/name"].asstr()[:]):
            (r0, r1), (b0, b1) = f["genes/record_ptr"][g:g+2], f["genes/block_ptr"][g:g+2]
            tx, ty = morton_decode(np.repeat(f["blocks/tile"][b0:b1], f["blocks/n"][b0:b1]))
            pos = f["records/pos"][r0:r1].astype("u4")
            parts.append(pd.DataFrame({"gene": name, "x": (tx * T + pos % T + .5) * u + o[0], "y": (ty * T + pos // T + .5) * u + o[1], "n": f[f"records/{column}"][r0:r1].astype(int)}))
        assert f["density/level_%d" % f["density"].attrs["base_level"]][:].sum() == f.attrs["total_count"]
    return pd.concat(parts)

def check_origin(name, path, info):
    """来历写进了文件：读了哪些文件、丢了多少、外显子计数是否保留。并且文件符合规范。"""
    with h5py.File(path) as f:
        assert f.attrs["version"] == "1.1"
        step = json.loads(f["provenance/0"].asstr()[0])
        assert (step["action"], info["provenance"]) == ("import", [step]) and str(data) not in json.dumps(step), step
        for i in step["inputs"]:
            assert i["bytes"] == next(data.rglob(i["file"])).stat().st_size, i
        exon = f["records/exon"][:].astype(int) if "exon" in f["records"] else None
        removed = {r["reason"]: r["n"] for r in step.get("removed", [])}
        assert (exon is not None) == name.startswith("stereo") == (info["exon_umi"] is not None), name
        if exon is not None:
            want = pd.read_parquet(data / "stereo.exon.truth.parquet").query("n > 0")
            assert (exon <= f["records/count"][:]).all() and exon.sum() == info["exon_umi"] == want.n.sum()
            got = read_h5py(path, "exon").query("n > 0")
            same(got, want, 0)
        if name == "xenium":
            total = pq.read_metadata(data / "xenium/transcripts.parquet").num_rows
            assert removed == {"low_quality": total - info["total_umi"]} and step["parameters"]["min_qv"] == 20, step
            assert step["columns_not_imported"] == ["transcript_id", "qv"], step
        elif name == "bmk":
            assert step["parameters"]["pitch_um"] == 3.5 and step["assumed"] == ["pitch_um"], step
        else:
            assert not removed and "assumed" not in step, step
    v = call("validate", path)
    assert v["valid"] and not v["errors"] and not v["warnings"] and v["checked"]["records"] == info["records"], v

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
    check_origin(name, out, info)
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
    # 追加也留下来历，而且同样只有文件名，没有路径。
    step = info["provenance"][-1]
    assert (step["action"], [i["file"] for i in step["inputs"]]) == ("add", [table]) and step["columns_not_imported"] == ["note"], step
    assert str(data.resolve().parent) not in json.dumps(info["provenance"])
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

# 按 metadata 着色：每个像素的颜色对应 mask 里那个细胞的类别，类别来自原始表格。
def pixels(*args):
    r = call("render", f, "--bbox", "0,0,600,600", "--px", mask.shape[0], "--image", "none", *args, "-o", png)
    return r, np.asarray(Image.open(png)).astype(int)
fill = ["--cells", "mask", "--color-by", "cell_type", "--mask-opacity", 1, "--contour-opacity", 0]
r, flat = pixels(*fill)
assert r["color_by"]["column"] == "cell_type" and r["color_by"]["kind"] == "category", r["color_by"]
obs = pd.read_csv(data / "stereo.obs.csv", index_col=0)
id_of = obs["cell_id"] if "cell_id" in obs else pd.Series(obs.index, obs.index)
kind = dict(zip(id_of.astype(str), obs["cell_type"]))
want = np.full((*mask.shape, 3), [5, 10, 18])
for label, color in r["color_by"]["categories"]:
    ids = [int(i) for i, k in kind.items() if k == label]
    want[np.isin(mask, ids)] = [int(color[i:i+2], 16) for i in (1, 3, 5)]
same = (np.abs(flat - want).max(-1) <= 1).mean()
assert same > 0.97, same
# 顺时针转 90°：与把图转 90° 相同。比例尺始终在右下角，不参与比较。
_, turned = pixels(*fill, "--rotate", 90)
same = (np.abs(turned - np.rot90(flat, -1)).max(-1) <= 1)[:-40]
assert same.mean() > 0.99, same.mean()
# 转 30° 后只统计真正在图上的 UMI。
r = call("render", f, "--genes", "EPCAM", "--center", "300,280", "--size", 120, "--rotate", 30, "-o", png)
q = call("query", f, "--genes", "EPCAM", "--limit", 10**9)["rows"]
x, y, n = (np.array([row[i] for row in q]) for i in (1, 2, 3)); c, s = np.cos(np.pi / 6), np.sin(np.pi / 6)
inside = (np.abs(c * (x - 300) - s * (y - 280)) < 60) & (np.abs(s * (x - 300) + c * (y - 280)) < 60)
assert r["genes"][0]["umi_in_view"] == n[inside].sum() > 0, (r["genes"], n[inside].sum())

# 保存的视野与写成参数画出来的图完全相同；参数可以覆盖它；数据文件可以和它一起移动。
view = {"isov_view": 1, "file": "/gone/several.isov", "center_um": [300, 280], "size_um": 80, "width_um": 120, "rotate_degrees": 15,
        "genes": [{"name": "T", "genes": ["CD3D", "TRAC"], "color": "#FF8800"}, {"genes": ["EPCAM"], "visible": False}],
        "cells": "mask", "overlay": "Cellpose", "mask": True, "color_by": {"column": "cell_type", "hidden": [label]}}
v = data / "view.json"; v.write_text(json.dumps(view))
r = call("render", "--view", v, "-o", png); first = np.asarray(Image.open(png))
assert r["size_px"] == [1200, 800] and dict(r["color_by"]["categories"])[label] is None and [g["marker_set"] for g in r["genes"]] == ["T"], r
v.write_text(json.dumps({**view, "color_by": None, "mask": False, "overlay": None, "width_um": None}))
r = call("render", "--view", v, "--color-by", "leiden", "-o", png)
flags = ["--center", "300,280", "--size", 80, "--rotate", 15, "--markers", "T:CD3D,TRAC", "--colors", "#f80", "--cells", "mask"]
a = np.asarray(Image.open(png)); r2 = call("render", f, *flags, "--color-by", "leiden", "-o", png)
assert (a == np.asarray(Image.open(png))).all() and {**r, "output": 0} == {**r2, "output": 0}
r = call("render", "--view", v, "--cells", "Cellpose", "--genes", "CD3D", "-o", png)
assert r["cells"] == "Cellpose" and [g["gene"] for g in r["genes"]] == ["CD3D"]
print("rotation, metadata colors and saved views ok")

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
assert "cell_type" in error("render", f, "--color-by", "nope", "-o", png, code="column_not_found", exit_code=3)["hint"]
error("render", f, "--cells", "none", "--color-by", "cell_type", "-o", png, code="layer_not_found", exit_code=3)
error("render", f, "--overlay", "mask", "-o", png, code="duplicate_layer", exit_code=3)
error("render", f, "--mask-opacity", 2, "-o", png, code="invalid_arguments", exit_code=2)
error("render", "-o", png, code="invalid_arguments", exit_code=2)
error("render", "--view", data / "cells.json", "-o", png, code="invalid_view", exit_code=3)
v.write_text(json.dumps({**view, "file": "/gone/x.isov"}))
error("render", "--view", v, "-o", png, code="file_not_found", exit_code=3)
v.write_text(json.dumps({**view, "colour_by": "x"}))
assert "colour_by" in error("render", "--view", v, "-o", png, code="invalid_view", exit_code=3)["message"]
assert not list(data.glob("*.partial")), "失败后留下了临时文件"
assert call("info", data / "hd")["import_command"][0] == "isov"
assert call("query", f, "--genes", "EPCAM", "--limit", 5)["truncated"] is True
print("cli contract ok")

# Independent encoders exercise JPEG 2000 edge tiles and the targeted molecule fallback.
def check_jpeg2000(root):
    (root / "transcripts.csv.gz").write_bytes(gzip.compress(b"gene,x,y\nA,1,2\n"))
    (root / "experiment.xenium").write_text('{"pixel_size": 0.2125}')
    for dtype, chunks in [(np.uint16, {"tile": (64, 64)}), (np.uint8, {"rowsperstrip": 32})]:
        gray = np.random.default_rng(123).integers(0, np.iinfo(dtype).max, (99, 131), dtype=dtype)
        src = root / "morphology.ome.tif"
        tifffile.imwrite(src, gray, compression=34712, compressionargs={"reversible": True}, **chunks)
        out = root / "image.isov"
        info = call("import", root, "-o", out, "--overwrite", "--image", f"DAPI={src}")
        assert info["images"][0]["pixel_to_um"] == [0.2125, 0, 0, 0, 0.2125, 0]
        with h5py.File(out) as f:
            pixels = f["images/DAPI/level_0"][:]
            assert pixels.dtype == dtype and np.array_equal(pixels, gray)
    print("JPEG 2000 gray tiles and strips ok")


def check_molecules(root):
    (root / "spatial").mkdir()
    (root / "spatial/tissue_positions.csv").write_text(
        "barcode,in_tissue,array_row,array_col,pxl_row_in_fullres,pxl_col_in_fullres\n"
        "B-1,0,0,2,50,200\nA-1,1,0,0,50,0\nC-1,1,0,4,50,400\n")
    path = root / "molecule_info.h5"
    lib = {"library_type": "Gene Expression", "gem_group": 1, "target_set_name": "panel"}
    with h5py.File(path, "w") as f:
        f["library_info"] = np.array([json.dumps([lib])], dtype="S512")
        f["features/id"] = f["features/name"] = np.array([b"X", b"Y", b"Z"])
        f["features/target_sets/panel"] = [2, 1]
        f["barcodes"] = np.array([b"A", b"B", b"C"])
        f["barcode_info/pass_filter"] = [[0, 0, 0], [2, 0, 0]]
        f["barcode_idx"] = [0, 0, 0, 1, 2]
        f["feature_idx"] = [0, 1, 1, 1, 2]
        f["count"] = [3, 4, 1, 8, 2]
    out = root / "targeted.isov"
    for source in [root, path]:
        info = call("import", source, "-o", out, "--overwrite")
        assert info["total_umi"] == 3 and info["capture_spots"]["outside_tissue"] == 1
        with h5py.File(out) as f:
            assert f["genes/id"].asstr()[:].tolist() == ["Z", "Y"]
            assert f["genes/total"][:].tolist() == [1, 2]
    with h5py.File(path, "r+") as f:
        f["library_info"][0] = json.dumps([lib, lib])
    run("import", root, "-o", out, "--overwrite", ok=False)
    assert call("info", out)["total_umi"] == 3
    print("targeted Visium molecule counts and library checks ok")


with tempfile.TemporaryDirectory(dir=data) as tmp:
    check_jpeg2000(Path(tmp))
with tempfile.TemporaryDirectory(dir=data) as tmp:
    check_molecules(Path(tmp))
