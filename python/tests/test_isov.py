"""往返转换和外来 SpatialData 的转换。写出的每个文件都用 `isov validate` 核对。

    ISOV_BIN=target/release/isov uv run --with 'python/[spatialdata]' --with pytest,tifffile pytest python/tests
"""

import json
import os
import subprocess
import warnings
from pathlib import Path

import spatialdata as sd  # 旧版要求先于 dask 导入  # isort: skip
import anndata as ad
import dask.dataframe as dd
import geopandas as gpd
import numpy as np
import pandas as pd
import pytest
import scipy.sparse
import shapely
from spatialdata.models import Image2DModel, Labels2DModel, PointsModel, ShapesModel, TableModel
from spatialdata.transformations import Affine, Identity, Scale, Sequence, Translation

import isov
from isov import _write

ROOT = Path(__file__).parents[2]
BIN = Path(os.environ.get("ISOV_BIN", ROOT / "target/release/isov")).resolve()
FULL, MINIMAL = (ROOT / f"examples/format/{n}.isov" for n in ("full", "minimal"))
# 其他真实流程导入的文件，可以用环境变量追加。
MORE = [Path(p) for p in os.environ.get("ISOV_FILES", "").split(os.pathsep) if p]


def cli(*args):
    r = subprocess.run([BIN, "--quiet", *map(str, args)], capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr
    return json.loads(r.stdout)


def convert(sdata, path, **options):
    """转换并核对。返回打开的文件和说明。"""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        notes = isov.from_spatialdata(sdata, path, **options)
    cli("validate", path)
    assert not Path(f"{path}.partial").exists()
    return isov.open(path), notes


def table_of(f):
    """全部记录，合并同一位置，按基因编号和格点排序。"""
    out = []
    for part in f._parts():
        d = f._read_part(part)
        d["gene"] = np.searchsorted(f.h5["genes/record_ptr"][:], np.arange(*part[2:]), "right") - 1
        out.append(pd.DataFrame(d))
    d = pd.concat(out).astype("i8")
    d["gene"] = f.genes["id"].to_numpy()[d["gene"]]
    return d.groupby(["gene", "x", "y"], as_index=False).sum()


def pieces(f, layer):
    ids, rings = f.outlines(layer)
    return sorted((i, r.tobytes()) for i, r in zip(ids, rings))


def same(a, b):
    """两个文件的内容相同，与存储细节无关。"""
    pd.testing.assert_frame_equal(table_of(a), table_of(b))
    key = lambda f: f.genes.sort_values("id", ignore_index=True)  # noqa: E731
    pd.testing.assert_frame_equal(key(a), key(b))
    for k in ("unit_um", "spot_um", "spot_shape", "platform", "sample", "tile_size", "total_count"):
        assert getattr(a, k) == getattr(b, k), k
    assert (a.origin_um == b.origin_um).all()
    if (spots := a.capture_spots()) is None:
        assert b.capture_spots() is None
    else:
        pd.testing.assert_frame_equal(spots, b.capture_spots())
    assert a.images == b.images and a.cells == b.cells
    for name in a.images:
        np.testing.assert_allclose(a.image_transform(name), b.image_transform(name), rtol=1e-12)
        n = int(a.h5["images"][name].attrs["n_levels"])
        # 级数由写入方决定；两边都是 iSOV 自己写的时应当逐级相同。
        ours = n == int(b.h5["images"][name].attrs["n_levels"])
        for level in range(n if ours else 1):
            np.testing.assert_array_equal(a.image(name, level), b.image(name, level))
    for name in a.cells:
        assert pieces(a, name) == pieces(b, name)
        ma, mb = a.metadata(name), b.metadata(name)
        assert list(ma) == list(mb)
        for c in ma:
            va, vb = (m[~m.index.duplicated()].sort_index()[c].astype(object) for m in (ma, mb))
            pd.testing.assert_series_equal(va, vb)


# ---- 读取


def test_reads_the_reference_file():
    with isov.open(FULL) as f:
        # 数值来自 examples/format/README.md。
        got = f.expression("CD3D").groupby(["x", "y"])[["count", "exon"]].sum()
        want = {(3, 5): (3, 2), (70, 5): (1, 0), (149, 99): (300, 280)}
        assert {k: tuple(v) for k, v in got.iterrows()} == {(10 + (x + 0.5) * 2, (y + 0.5) * 2): v for (x, y), v in want.items()}
        assert f.genes["total"].tolist() == [304, 13, 0] and f.genes["exon_total"].tolist() == [282, 4, 0]
        assert f.expression("ENSG1")["count"].sum() == 13 and len(f.expression("EMPTY")) == 0
        assert f.capture_spots()["tissue"].value_counts().to_dict() == {"inside": 6000, "outside": 4000, "unknown": 0}
        assert f.metadata("cells").loc["三角"].isna().sum() + f.metadata("cells").notna().sum().sum() >= 4
        assert f.provenance[0]["action"] == "import"
        with pytest.raises(KeyError):
            f.expression("nothing")


def test_refuses_other_files(tmp_path):
    import h5py

    with h5py.File(tmp_path / "x.h5", "w") as f:
        f["a"] = [1]
    with pytest.raises(ValueError, match="not an iSOV file"):
        isov.open(tmp_path / "x.h5")
    (tmp_path / "v2.isov").write_bytes(MINIMAL.read_bytes())
    with h5py.File(tmp_path / "v2.isov", "r+") as f:
        f.attrs["version"] = "2.0"
    with pytest.raises(ValueError, match="newer"):
        isov.open(tmp_path / "v2.isov")


# ---- iSOV → SpatialData → iSOV


@pytest.mark.parametrize("source", [FULL, MINIMAL, *MORE], ids=lambda p: p.name)
@pytest.mark.parametrize("stored", [True, False])
def test_round_trip(source, stored, tmp_path):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        s = isov.to_spatialdata(source)
    if stored:
        s.write(tmp_path / "s.zarr")
        s = tmp_path / "s.zarr"
    b, notes = convert(s, tmp_path / "b.isov")
    a = isov.open(source)
    same(a, b)
    assert notes == []
    # 原来的来历留着，后面加上这一次。
    assert b.provenance[:-1] == a.provenance
    assert b.provenance[-1]["source_format"] == "spatialdata"
    assert str(tmp_path) not in json.dumps(b.provenance)
    # 命令行读到的也一样。
    va, vb = (cli("validate", p)["checked"] for p in (source, tmp_path / "b.isov"))
    # 标准样例故意把同一位置写成两条，转换后合并成一条。
    skip = {"transcripts"} | ({"records"} if source in (FULL, MINIMAL) else set())
    assert {k: v for k, v in va.items() if k not in skip} == {k: v for k, v in vb.items() if k not in skip}


def test_names_that_spatialdata_does_not_allow(tmp_path):
    """名称有空格、只差大小写、图像与边界同名，切成几块的细胞，重名的基因。"""
    import h5py

    src = tmp_path / "a.isov"
    sq = np.array([[0, 0], [5, 0], [5, 5], [0, 5]], "f4")
    with h5py.File(FULL) as i, h5py.File(src, "w", libver="earliest") as f:
        f.attrs.update(i.attrs)
        for k in i:
            i.copy(k, f)
        del f["genes/name"], f["segmentations"]
        _write._put_strings(f, "genes/name", ["DUP", "DUP", "None yet"])
        f.move("images/stain", "images/H&E 染色")
        i.copy("images/stain", f["images"], "cellpose 1")
        for name in ("cellpose 1", "Cellpose 1"):
            _write.write_cells(f, name, ["7", "7", "8"], [sq, sq + 20, sq + 40])
        _write.write_metadata(f, "cellpose 1", {
            "cell type": (["T 细胞", "B"], [0, 0, 1]), "cell_type": np.array([1, 1, np.nan]), "region": (["a"], [0, 0, 0]),
        })
    cli("validate", src)
    s = isov.to_spatialdata(src)
    assert set(s.images) == {"H_E_染色", "cellpose_1"} and set(s.shapes) == {"Cellpose_1_2", "cellpose_1_3"}
    shapes = s["cellpose_1_3"]
    assert shapes.geom_type.to_dict() == {"7": "MultiPolygon", "8": "Polygon"}
    assert s["cellpose_1_3_table"].n_obs == 2
    assert set(s["expression"]["gene"].cat.categories) == {"DUP (ENSG0)", "DUP (ENSG1)", "None yet"}
    s.write(tmp_path / "s.zarr")
    b, _ = convert(tmp_path / "s.zarr", tmp_path / "b.isov")
    same(isov.open(src), b)


def test_expression_is_read_in_parts(tmp_path, monkeypatch):
    monkeypatch.setattr("isov._read.RECORDS_PER_PART", 2)
    monkeypatch.setattr("isov._write.WRITE_ROWS", 2)
    s = isov.to_spatialdata(FULL)
    assert s["expression"].npartitions > 2
    b, _ = convert(s, tmp_path / "b.isov")
    same(isov.open(FULL), b)


def test_selection():
    s = isov.to_spatialdata(FULL, expression=False, images=[], cells="cells")
    assert {k for _, k, _ in s.gen_elements()} == {"cells", "cells_table"}
    with pytest.raises(KeyError, match="nothing"):
        isov.to_spatialdata(FULL, images=["nothing"])


def test_anndata(tmp_path):
    a = isov.to_anndata(FULL)
    f = isov.open(FULL)
    assert a.shape == (3, 0) and list(a.obs) == list(f.metadata("cells"))
    np.testing.assert_allclose(a["三角"].obsm["spatial"], [[95, 47.5]])
    a.write_h5ad(tmp_path / "a.h5ad")
    # 命令行能把它作为 metadata 加回去。
    out = tmp_path / "b.isov"
    s = isov.to_spatialdata(FULL)
    del s.tables["cells_table"]
    convert(s, out)
    cli("add", out, "--metadata", tmp_path / "a.h5ad")
    x, y = (isov.open(p).metadata("cells").sort_index().astype(object) for p in (FULL, out))
    pd.testing.assert_frame_equal(x[sorted(x)], y[sorted(y)])
    with pytest.raises(KeyError):
        isov.to_anndata(FULL, "nothing")
    with pytest.raises(ValueError, match="choose"):
        isov.to_anndata(MINIMAL)


# ---- 外来的 SpatialData

PIXEL = 0.2125


@pytest.fixture
def xenium():
    """仿照 spatialdata-io 读 Xenium 的结果：global 是像素，点和边界带缩放。"""
    rng = np.random.default_rng(1)
    n = 5000
    truth = pd.DataFrame({
        "x": rng.uniform(0, 100, n), "y": rng.uniform(0, 80, n), "z": rng.random(n),
        "feature_name": pd.Categorical(rng.choice(["A", "B", "基因"], n), ["A", "B", "基因", "UNSEEN"]),
        "qv": rng.uniform(10, 40, n), "transcript_id": np.arange(n), "cell_id": "x",
    })
    truth.loc[::50, "qv"] = np.nan
    to_pixel = Scale([1 / PIXEL, 1 / PIXEL], ("x", "y"))
    points = PointsModel.parse(
        dd.from_pandas(truth, npartitions=3), coordinates={"x": "x", "y": "y"}, feature_key="feature_name",
        transformations={"global": to_pixel},
    )
    ids = [f"aaaa{i}-1" for i in range(12)]
    boxes = [shapely.box(5 + 20 * (i % 4), 5 + 20 * (i // 4), 10 + i / 2 + 20 * (i % 4), 15 + 20 * (i // 4)) for i in range(12)]
    cells = ShapesModel.parse(gpd.GeoDataFrame(geometry=boxes, index=ids), transformations={"global": to_pixel})
    circles = gpd.GeoDataFrame({"radius": np.arange(12) + 1.0}, geometry=[b.centroid for b in boxes], index=ids)
    obs = pd.DataFrame({
        "region": pd.Categorical(["cell_boundaries"] * 12), "cell_id": ids, "type": pd.Categorical(["T", "B"] * 6),
        "area": np.arange(12.0), "text": [f"t{i}" for i in range(12)], "empty": np.nan,
    }, index=[str(i) for i in range(12)])
    obs.loc["3", "cell_id"] = "gone"
    table = TableModel.parse(
        ad.AnnData(scipy.sparse.csr_matrix(np.ones((12, 2), "f4")), obs=obs),
        region="cell_boundaries", region_key="region", instance_key="cell_id",
    )
    image = np.zeros((2, 377, 471), "u2")
    image[0, 100:110, 200:220], image[1] = 5000, np.arange(471)
    s = sd.SpatialData.init_from_elements({
        "transcripts": points, "cell_boundaries": cells, "cell_circles": ShapesModel.parse(circles, transformations={"global": to_pixel}),
        "focus": Image2DModel.parse(image, dims=("c", "y", "x"), c_coords=["DAPI", "18S"], scale_factors=[2]), "table": table,
    })
    return s, truth, boxes, image


def test_xenium_style(xenium, tmp_path):
    s, truth, boxes, image = xenium
    with pytest.raises(ValueError, match="um_per_unit"):
        isov.from_spatialdata(s, tmp_path / "a.isov")
    assert not (tmp_path / "a.isov").exists()
    f, notes = convert(s, tmp_path / "a.isov", um_per_unit=PIXEL)

    kept = truth[~(truth["qv"] < 20)]
    assert f.total_count == len(kept)
    for gene, d in kept.groupby("feature_name", observed=True):
        got = f.expression(gene)
        got = got.loc[got.index.repeat(got["count"])]
        a, b = (np.unique(np.floor(np.asarray(v) * 10 + 1e-6), axis=0, return_counts=True) for v in (got[["x", "y"]], d[["x", "y"]]))
        np.testing.assert_array_equal(a[0], b[0])
        np.testing.assert_array_equal(a[1], b[1])
    assert f.genes.set_index("name")["total"]["UNSEEN"] == 0

    ids, rings = f.outlines("cell_boundaries")
    for i, r in zip(ids, rings):
        np.testing.assert_allclose([r.min(0), r.max(0)], np.reshape(boxes[int(i[4:-2])].bounds, (2, 2)), atol=1e-4)
    m = f.metadata("cell_boundaries")
    assert list(m) == ["area", "text", "type"]
    assert m.loc["aaaa4-1", "area"] == 4 and m.loc["aaaa4-1", "type"] == "T" and m.loc["aaaa3-1"].isna().all()

    # 荧光每个通道一层，取最精细的一级。
    assert f.images == ["focus 18S", "focus DAPI"]
    np.testing.assert_array_equal(f.image("focus DAPI"), image[0])
    np.testing.assert_allclose(f.image_transform("focus DAPI"), np.diag([PIXEL, PIXEL, 1]))

    step = f.provenance[-1]
    assert step["parameters"] == {"um_per_unit": PIXEL, "coordinate_system": "global", "min_qv": 20.0}
    assert {"reason": "low_quality", "unit": "transcripts", "n": int((truth["qv"] < 20).sum())} in step["removed"]
    assert {"reason": "unknown_cell", "unit": "metadata_rows", "n": 1, "layer": "cell_boundaries"} in step["removed"]
    assert {"transcript_id", "cell_id", "qv", "empty"} <= set(step["columns_not_imported"])
    assert any("QV" in n for n in notes) and any("empty" in n for n in notes)
    with pytest.raises(FileExistsError):
        isov.from_spatialdata(s, tmp_path / "a.isov", um_per_unit=PIXEL)


def test_labels_and_image_line_up(tmp_path):
    """标签描出的轮廓与图像对齐，不差半个像素；和命令行导入同一张 mask 的结果一致。"""
    tifffile = pytest.importorskip("tifffile")
    rng = np.random.default_rng(2)
    yy, xx = np.mgrid[:300, :400]
    labels = np.zeros((300, 400), "u4")
    for i in range(60):
        cx, cy, r = 25 + 50 * (i % 8), 20 + 35 * (i // 8), rng.uniform(4, 14)
        labels[(xx - cx) ** 2 + (yy - cy) ** 2 < r * r] = i + 1
    labels[5:12, 5:9], labels[290:296, 380:395] = 99, 99  # 一个细胞切成两块
    labels[20:23, 24:27] = 0  # 孔洞
    stain = (labels > 0).astype("u1") * 200
    at = Sequence([Scale([2.0, 2.0], ("x", "y")), Translation([30.0, -14.0], ("x", "y"))])
    points = pd.DataFrame({"x": [60.0], "y": [50.0], "gene": ["A"]})
    s = sd.SpatialData.init_from_elements({
        "p": PointsModel.parse(points, coordinates={"x": "x", "y": "y"}, feature_key="gene"),
        "seg": Labels2DModel.parse(labels, dims=("y", "x"), transformations={"global": at}),
        "stain": Image2DModel.parse(stain[None], dims=("c", "y", "x"), c_coords=["r"], transformations={"global": at}),
    })
    f, _ = convert(s, tmp_path / "a.isov", um_per_unit=0.5)
    # 从图像像素推算：每块的外接矩形就是染色像素占的范围。
    m = f.image_transform("stain")
    ids, rings = f.outlines("seg")
    assert sorted(ids).count("99") == 2 and len(set(ids)) == 61 and len(ids) == 62
    for i, r in zip(ids, rings):
        if i != "99":
            y, x = np.nonzero(labels == int(i))
            want = [(m @ [x.min(), y.min(), 1])[:2], (m @ [x.max() + 1, y.max() + 1, 1])[:2]]
            np.testing.assert_allclose([r.min(0), r.max(0)], want, atol=1e-3)

    tifffile.imwrite(tmp_path / "mask.tif", labels)
    (tmp_path / "t.csv").write_text("gene,x,y\nA,30,25\n")
    cli("import", tmp_path / "t.csv", "-o", tmp_path / "b.isov", "--cells", f"seg={tmp_path / 'mask.tif'}",
        "--um-per-px", 1, "--offset-um", "15,-7")
    centers = [
        pd.DataFrame([[i, *(r.min(0) + r.max(0)) / 2] for i, r in zip(*g.outlines("seg"))]).sort_values([0, 1]).reset_index(drop=True)
        for g in (f, isov.open(tmp_path / "b.isov"))
    ]
    pd.testing.assert_frame_equal(*centers, atol=1e-3, check_exact=False)


def test_rotated_image_and_other_coordinate_system(tmp_path):
    turn = Affine(np.array([[0, -2, 100], [2, 0, 10], [0, 0, 1.0]]), ("x", "y"), ("x", "y"))
    rgb = np.random.default_rng(0).integers(0, 255, (3, 700, 1100), "u1")
    points = pd.DataFrame({"x": [-5.0, 1, 1], "y": [2.0, 3, 3], "gene": ["A", "B", "B"], "count": [1, 700, 3], "ExonCount": [0, 600, 9]})
    s = sd.SpatialData.init_from_elements({
        "p": PointsModel.parse(points, coordinates={"x": "x", "y": "y"}, feature_key="gene", transformations={"um": Identity()}),
        "he": Image2DModel.parse(rgb, dims=("c", "y", "x"), c_coords=["r", "g", "b"], transformations={"um": turn}),
        "elsewhere": Image2DModel.parse(rgb, dims=("c", "y", "x")),
    })
    with pytest.raises(ValueError, match="coordinate system"):
        isov.from_spatialdata(s, tmp_path / "a.isov", um_per_unit=1, coordinate_system="mm")
    f, _ = convert(s, tmp_path / "a.isov", um_per_unit=1, coordinate_system="um")
    assert f.images == ["he"] and int(f.h5["images/he"].attrs["n_levels"]) == 3
    np.testing.assert_array_equal(f.image("he"), np.moveaxis(rgb, 0, -1))
    np.testing.assert_allclose(f.image_transform("he")[:2], [[0, -2, 100], [2, 0, 10]])
    b = f.expression("B")
    # 703 = 255 + 255 + 193；外显子不能多于总数，9 当作 3。
    assert (b["count"].sum(), b["exon"].sum(), len(b)) == (703, 603, 3)
    np.testing.assert_allclose(f.expression("A")[["x", "y"]], [[-4.95, 2.05]])


@pytest.mark.parametrize("shape", ["circle", "square"])
def test_spots(shape, tmp_path):
    """Visium 和 Visium HD：表达在捕获点 × 基因的表里。"""
    rng = np.random.default_rng(3)
    x, y = (v.ravel() * 100.0 + 50 for v in np.meshgrid(np.arange(20), np.arange(15)))
    ids = [f"b{i}" for i in range(300)]
    if shape == "circle":
        frame = gpd.GeoDataFrame({"radius": np.full(300, 55.0)}, geometry=gpd.points_from_xy(x, y), index=ids)
    else:
        frame = gpd.GeoDataFrame(geometry=shapely.box(x - 50, y - 50, x + 50, y + 50), index=ids)
    counts = rng.poisson(0.7, (280, 4)).astype("f4")
    counts[0, 0] = 1000
    pick = rng.permutation(300)[:280]
    obs = pd.DataFrame({"region": pd.Categorical(["spots"] * 280), "spot": [ids[i] for i in pick], "in_tissue": pick % 3 == 0},
                       index=[str(i) for i in range(280)])
    table = ad.AnnData(np.log1p(counts), obs=obs, var=pd.DataFrame({"gene_ids": list("wxyz")}, index=["A", "B", "B2", "C"]),
                       layers={"raw": scipy.sparse.csr_matrix(counts)})
    s = sd.SpatialData.init_from_elements({
        "spots": ShapesModel.parse(frame), "table": TableModel.parse(table, region="spots", region_key="region", instance_key="spot"),
    })
    with pytest.raises(ValueError, match="layer="):
        isov.from_spatialdata(s, tmp_path / "a.isov", um_per_unit=0.5)
    f, _ = convert(s, tmp_path / "a.isov", um_per_unit=0.5, layer="raw")
    assert (f.spot_shape, f.spot_um, f.cells) == (shape, 55.0 if shape == "circle" else 50.0, [])
    assert f.total_count == counts.sum() and f.genes["id"].tolist() == list("wxyz")
    for k, gene in enumerate(["A", "B", "B2", "C"]):
        d = f.expression(gene)
        got = {(round(a), round(b)): c for (a, b), c in d.groupby(["x", "y"])["count"].sum().items()}
        assert got == {(round(x[i] / 2), round(y[i] / 2)): counts[j, k] for j, i in enumerate(pick) if counts[j, k]}
    state = f.capture_spots()["tissue"].value_counts()
    assert state.to_dict() == {"inside": int((pick % 3 == 0).sum()), "outside": int((pick % 3 != 0).sum()), "unknown": 20}


def test_what_is_refused(xenium, tmp_path):
    s, *_ = xenium
    out = tmp_path / "a.isov"

    def refused(match, error=ValueError, **options):
        with warnings.catch_warnings(), pytest.raises(error, match=match):
            warnings.simplefilter("ignore")
            isov.from_spatialdata(s, out, **{"um_per_unit": 1, **options})
        assert not out.exists() and not list(tmp_path.glob("*.partial"))

    refused("cells and not spots", expression="table")
    refused("which column", gene="nothing")
    refused("no points or table", KeyError, expression="nothing")
    refused("no polygons", KeyError, cells=["cell_circles"])
    refused("positive", um_per_unit=0)
    # 坐标单位弄错时，不会悄悄写出一个巨大的文件。
    refused("span more than|out of range", um_per_unit=1e6)
    s["float"] = Image2DModel.parse(np.random.rand(1, 20, 20), dims=("c", "y", "x"))
    refused("float64 pixels", images=["float"])
    with pytest.warns(UserWarning, match="float64 pixels"):
        isov.from_spatialdata(s, out, um_per_unit=PIXEL)
    assert "float" not in isov.open(out).images
    out.unlink()
    points = pd.DataFrame({"x": [1.0], "y": [1.0], "gene": ["A"], "count": [0.5]})
    s["p"] = PointsModel.parse(points, coordinates={"x": "x", "y": "y"}, feature_key="gene")
    refused("candidates are")
    refused("whole numbers", expression="p")


# ---- 写入


@pytest.mark.parametrize("exon", [False, True])
@pytest.mark.parametrize("genes", [5, 60_000])
def test_records(exon, genes, tmp_path, monkeypatch):
    """两种排序方式、重复位置、超过 255 的计数、比一次写入还大的 block。"""
    import h5py

    monkeypatch.setattr(_write, "WRITE_ROWS", 5_000)
    monkeypatch.setattr(_write, "DENSITY_MAX_SIDE", 1 << 11)
    side = 1 << 17
    rng = np.random.default_rng(4)
    n = 60_000
    g = rng.integers(0, genes, n)
    x, y = (rng.integers(0, side, n).astype("u4") for _ in range(2))
    g[: n // 3], x[: n // 3], y[: n // 3] = 1, x[: n // 3] % 200, y[: n // 3] % 200
    c = np.where(rng.random(n) < 0.01, rng.integers(200, 2000, n), rng.integers(1, 4, n))
    e = rng.binomial(c, 0.6) if exon else None
    path = tmp_path / "a.isov"
    with h5py.File(path, "w", libver="earliest") as f:
        f.attrs.update(format="iSOV", version="1.1", platform="test", sample="s", spot_shape="square", unit_um=0.5, spot_um=0.5)
        f.attrs["origin_um"] = np.zeros(2)
        for k, v in dict(width=side, height=side, tile_size=256).items():
            f.attrs[k] = np.uint32(v)
        _write.write_genes(f, *[[f"g{i}" for i in range(genes)]] * 2)
        r = _write.Records(_write.Records.rows_for(c), genes, side, side, 256, exon)
        assert r.packed == (not (exon and genes > 5))
        for s in np.array_split(np.arange(n), 7):
            r.add(g[s], x[s], y[s], c[s], e[s] if exon else None)
        r.write(f, side, side)
    cli("validate", path)
    want = pd.DataFrame({"x": x, "y": y, "count": c} | ({"exon": e} if exon else {})).astype("i8")
    want["gene"] = np.char.add("g", g.astype(str)).astype(object)
    got = table_of(isov.open(path))
    want = want.groupby(["gene", "x", "y"], as_index=False).sum()
    pd.testing.assert_frame_equal(got[want.columns], want, check_dtype=False)


def test_official_example(tmp_path):
    """spatialdata 自带的 blobs：浮点图像、整数编号、多分辨率标签、大小不一的圆。"""
    from spatialdata.datasets import blobs

    s = blobs()
    f, _ = convert(s, tmp_path / "a.isov", um_per_unit=0.5)
    assert f.total_count == len(s["blobs_points"]) and f.images == []
    assert f.cells == ["blobs_multipolygons", "blobs_polygons"]
    s["blobs_labels_table"] = s["table"]
    s["table"].obs["size"] = np.arange(s["table"].n_obs, dtype="f4")
    f, _ = convert(s, tmp_path / "b.isov", um_per_unit=0.5, cells=["blobs_labels", "blobs_multiscale_labels"], images=[])
    assert set(f.cell_ids("blobs_labels")) == set(f.cell_ids("blobs_multiscale_labels")) == set(map(str, s["table"].obs["instance_id"]))
    assert f.metadata("blobs_labels")["size"].notna().all()
