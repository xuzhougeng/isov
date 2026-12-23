"""Convert between iSOV files and AnnData or SpatialData."""

import os
import warnings
from collections import Counter

import h5py
import numpy as np
import pandas as pd

from . import _write
from ._read import IsovFile

# 与命令行的导入一致：单分子坐标量化到 0.1 µm，QV 低于 20 的转录本不要。
GRID_UM = 0.1
MIN_QV = 20.0
MAX_LABELS = 256
GENE = ("feature_name", "gene", "genes", "geneName", "gene_name", "target", "geneID", "gene_id")
COUNT = ("MIDCount", "MIDCounts", "UMICount", "count", "counts")
EXON = ("exon", "ExonCount", "ExonCounts")
TISSUE = {"outside": 1, "inside": 2, "unknown": 3}


def _warn(message):
    warnings.warn(message, UserWarning, stacklevel=4)


# ---- iSOV → AnnData / SpatialData


def _outlines(f, layer):
    """每个细胞一行。同一编号的几块合成一个 MultiPolygon，各块的形状不变。"""
    import geopandas as gpd
    import shapely

    ids, rings = f.outlines(layer)
    polygons = shapely.polygons([shapely.linearrings(r) for r in rings])
    unique, first, code = np.unique(ids.astype(str), return_index=True, return_inverse=True)
    rank = np.argsort(first)
    if len(unique) == len(ids):
        return gpd.GeoDataFrame(geometry=polygons, index=pd.Index(ids))
    pieces = [[] for _ in unique]
    for p, c in zip(polygons, code):
        pieces[c].append(p)
    shapes = [pieces[c][0] if len(pieces[c]) == 1 else shapely.MultiPolygon(pieces[c]) for c in rank]
    return gpd.GeoDataFrame(geometry=shapes, index=pd.Index(unique[rank].astype(object)))


def _obs(f, layer):
    obs = f.metadata(layer)
    # pandas 3 的字符串类型，anndata 0.12 还写不了。
    obs.index = pd.Index(obs.index.to_numpy(object), dtype=object)
    for c in obs.columns:
        if isinstance(obs[c].dtype, pd.CategoricalDtype):
            obs[c] = obs[c].cat.rename_categories(pd.Index(obs[c].cat.categories.to_numpy(object), dtype=object))
    return obs[~obs.index.duplicated()]


def _no_genes():
    return pd.DataFrame(index=pd.Index([], dtype=object))


def to_anndata(path, cells=None):
    """Cell metadata of a boundary layer as AnnData.

    `obs` holds the metadata, `obsm["spatial"]` the centers of the cells in micrometers. There are no
    genes: iSOV does not decide which cell a transcript belongs to.

    `cells` names the layer and can be left out if the file has only one.
    """
    import anndata

    with IsovFile(path) as f:
        if cells is None:
            if len(f.cells) != 1:
                raise ValueError(f"choose a boundary layer with cells=...; the file has {f.cells}")
            cells = f.cells[0]
        if cells not in f.cells:
            raise KeyError(f"no boundary layer {cells!r}; the file has {f.cells}")
        obs = _obs(f, cells)
        ids, rings = f.outlines(cells)
        lo, hi = (pd.DataFrame([op(r, 0) for r in rings], index=ids) for op in (np.min, np.max))
        # 切成几块的细胞取整体的中心。
        lo, hi = lo.groupby(level=0, sort=False).min(), hi.groupby(level=0, sort=False).max()
        center = ((lo + hi) / 2).loc[obs.index].to_numpy()
        uns = {"isov": {"sample": f.sample, "layer": cells}}
        return anndata.AnnData(obs=obs, var=_no_genes(), obsm={"spatial": center}, uns=uns)


def _unique_names(genes):
    """重名的基因写成 `名称 (编号)`。"""
    repeated = genes["name"].duplicated(keep=False)
    return genes["name"].where(~repeated, genes["name"] + " (" + genes["id"] + ")")


def _points_part(part, path, ids, names):
    with IsovFile(path) as f:
        d = f._read_part(part)
        ptr = f.h5["genes/record_ptr"][:]
        code = np.searchsorted(ptr, np.arange(part[2], part[3]), "right") - 1
        d["x"], d["y"] = f._center(d["x"], d["y"])
    d["gene"] = pd.Categorical.from_codes(code, names)
    if ids is not None:
        d["gene_id"] = pd.Categorical.from_codes(code, ids)
    return pd.DataFrame(d)


class _Pixels:
    """供 dask 按块读取，每次重新打开文件，因此可以并行，也不占着文件。"""

    def __init__(self, path, dataset):
        self.path, self.name = path, dataset
        with h5py.File(path, "r") as f:
            self.shape, self.dtype = f[dataset].shape, f[dataset].dtype
        self.ndim = len(self.shape)

    def __getitem__(self, key):
        with h5py.File(self.path, "r") as f:
            return f[self.name][key]


def _valid(name, taken, fallback):
    """SpatialData 的名称只能含字母、数字和 `_-.`，不分大小写也不能重复。"""
    name = "".join(c if c.isalnum() or c in "_-." else "_" for c in name)
    if name.startswith("__") or not name.strip("."):
        name = fallback + name.strip("_.")
    out, n = name, 2
    while out.casefold() in taken:
        out, n = f"{name}_{n}", n + 1
    taken.add(out.casefold())
    return out


def _chosen(wanted, there, what):
    if wanted is None or wanted is True:
        return there
    wanted = [wanted] if isinstance(wanted, str) else list(wanted or ())
    for name in wanted:
        if name not in there:
            raise KeyError(f"no {what} {name!r}; there are {list(there)}")
    return wanted


def to_spatialdata(path, *, expression=True, images=None, cells=None):
    """An iSOV file as a SpatialData object, with the coordinate system "global" in micrometers.

    - Expression: points `expression` at the spot centers, with `gene`, `count` and, if known, `exon`.
      One row can stand for several UMIs, so sum `count` instead of counting rows.
    - Capture spots, if the platform lists them: points `capture_spots` with the column `tissue`.
    - Images: one element each, with the original pixels and transform.
    - Cell boundaries: one shapes element per layer, and a table `<layer>_table` with its metadata.

    Expression and images are read when they are used, so keep the iSOV file until the result has been
    written or is no longer needed. `images` and `cells` select layers by name; `[]` leaves all out.

    Not converted: the index of single molecules made by `--transcript-metadata`.
    """
    # spatialdata 0.5 及以前必须在 dask.dataframe 之前导入。
    import spatialdata as sd  # isort: skip
    import anndata
    import dask.array as da
    import dask.dataframe as dd
    from spatialdata.models import Image2DModel, PointsModel, ShapesModel, TableModel
    from spatialdata.transformations import Affine, Identity

    path = os.path.abspath(os.fspath(path))
    elements, origin, taken = {}, {}, set()
    with IsovFile(path) as f:
        info = {
            "format_version": f.version,
            "um_per_unit": 1.0,
            "platform": f.platform,
            "sample": f.sample,
            "unit_um": f.unit_um,
            "origin_um": f.origin_um.tolist(),
            "tile_size": f.tile_size,
            "spot_shape": f.spot_shape,
            "spot_um": f.spot_um,
            "provenance": f.provenance,
            "elements": origin,
        }

        def add(kind, name, element, wish=None, **more):
            key = _valid(wish or name, taken, kind)
            elements[key] = element
            origin[key] = {"kind": kind, "name": name, **more}
            return key

        if expression:
            genes = f.genes
            names = _unique_names(genes)
            # 存盘再读回来以后，没有记录的基因就不在分类里了。
            absent = genes[genes["total"] == 0]
            info["genes_without_counts"] = absent[["id", "name"]].to_numpy().tolist()
            ids = None if (genes["id"] == genes["name"]).all() else genes["id"].to_numpy()
            args = {"path": path, "ids": ids, "names": names.to_numpy()}
            parts = f._parts() or [(0, 0, 0, 0)]
            meta = _points_part((0, 0, 0, 0), **args)
            frame = dd.from_map(_points_part, parts, meta=meta, **args)
            points = PointsModel.parse(
                frame, coordinates={"x": "x", "y": "y"}, feature_key="gene", transformations={"global": Identity()}
            )
            add("expression", "expression", points)
            spots = f.capture_spots()
            if spots is not None:
                spots = PointsModel.parse(
                    dd.from_pandas(spots, chunksize=4_000_000),
                    coordinates={"x": "x", "y": "y"},
                    transformations={"global": Identity()},
                )
                add("capture_spots", "capture_spots", spots)
            if "transcripts" in f.h5:
                _warn("the index of single molecules (IDs, assignments, QV) is not converted, only the expression")
        for name in _chosen(images, f.images, "image"):
            pixels = _Pixels(path, f"images/{name}/level_0")
            data = da.from_array(pixels, chunks=(2048, 2048, 3)[: pixels.ndim], name=False)
            data = data[None] if pixels.ndim == 2 else da.moveaxis(data, -1, 0)
            factors, side = [], max(pixels.shape[:2])
            while side > 2048:
                factors.append(2)
                side //= 2
            image = Image2DModel.parse(
                data,
                dims=("c", "y", "x"),
                c_coords=["r", "g", "b"] if pixels.ndim == 3 else [name],
                transformations={"global": Affine(f.image_transform(name), ("x", "y"), ("x", "y"))},
                scale_factors=factors or None,
            )
            add("image", name, image)
        for name in _chosen(cells, f.cells, "boundary layer"):
            shapes = ShapesModel.parse(_outlines(f, name), transformations={"global": Identity()})
            key = add("cells", name, shapes)
            obs = _obs(f, name)
            if obs.shape[1]:
                used = {"region", "cell_id", "_index"}
                columns = {c: _valid(c, used, "column") for c in obs.columns}
                obs = obs.rename(columns=columns)
                obs["region"] = pd.Categorical([key] * len(obs), pd.Index([key], dtype=object))
                obs["cell_id"] = pd.Series(obs.index, obs.index, dtype=object)
                table = TableModel.parse(
                    anndata.AnnData(obs=obs, var=_no_genes()), region=key, region_key="region", instance_key="cell_id"
                )
                add("metadata", name, table, wish=f"{key}_table", columns={v: k for k, v in columns.items()})
    out = sd.SpatialData.init_from_elements(elements)
    out.attrs["isov"] = info
    return out


# ---- SpatialData → iSOV


class _Source:
    """一个 SpatialData 对象，坐标换算到微米。"""

    def __init__(self, sdata, coordinate_system, um_per_unit):
        self.sdata, self.system, self.um = sdata, coordinate_system, um_per_unit

    def matrix(self, element, what):
        """元素自身坐标到微米的 2 × 3 矩阵。"""
        from spatialdata.transformations import get_transformation

        known = get_transformation(element, get_all=True)
        if self.system not in known:
            raise ValueError(f"{what} is not in the coordinate system {self.system!r}, only in {sorted(known)}")
        m = known[self.system].to_affine_matrix(("x", "y"), ("x", "y"))[:2] * self.um
        if not np.isfinite(m).all() or abs(np.linalg.det(m[:, :2])) < 1e-12:
            raise ValueError(f"the transformation of {what} cannot be inverted")
        return m

    def reaches(self, element):
        from spatialdata.transformations import get_transformation

        return self.system in get_transformation(element, get_all=True)


def _apply(m, x, y):
    x, y = np.asarray(x, "f8"), np.asarray(y, "f8")
    return m[0, 0] * x + m[0, 1] * y + m[0, 2], m[1, 0] * x + m[1, 1] * y + m[1, 2]


def _find(columns, names):
    return next((c for n in names for c in columns if str(c).lower() == n.lower()), None)


def _whole(values, what):
    """计数必须是非负整数。归一化过的值不是原始数据。"""
    v = np.asarray(values)
    if v.dtype.kind not in "iub":
        v = v.astype("f8")
        if not np.isfinite(v).all() or (v != np.floor(v)).any():
            raise ValueError(f"{what} is not whole numbers; iSOV stores raw counts, not normalized values")
    if v.size and (v.min() < 0 or v.max() > 2**31):
        raise ValueError(f"{what} is out of range")
    return v.astype("i8")


class _Genes:
    def __init__(self):
        self.code, self.names = {}, {}

    def of(self, values, names=None):
        """每行的基因编号。分类列没有出现过的取值也登记，所以零计数的基因会保留。"""
        c = pd.Categorical(values) if not isinstance(getattr(values, "dtype", None), pd.CategoricalDtype) else values.array
        if (c.codes < 0).any():
            raise ValueError("some points have no gene name")
        text = [v.decode() if isinstance(v, bytes) else str(v) for v in c.categories]
        table = np.array([self.code.setdefault(t, len(self.code)) for t in text], "i8")
        if names is not None:
            used, first = np.unique(c.codes, return_index=True)
            names = np.asarray(names, object)
            self.names.update((text[k], str(names[i])) for k, i in zip(used, first))
        return table[c.codes] if len(c) else np.empty(0, "i8")

    def lists(self):
        ids = list(self.code)
        # 去掉导出时为区分重名而加的编号。
        return ids, [self.names.get(i, i).removesuffix(f" ({i})") for i in ids]

    def restore(self, absent):
        """按原来的编号登记没有计数的基因。"""
        for i, name in absent:
            self.code.setdefault(i, len(self.code))
            self.names.setdefault(i, name)


def _geometry(lo, info, grid_um):
    """格点间距、原点和 tile 大小。来自 iSOV 的数据回到原来的格点，不损失精度。"""
    if info:
        return float(info["unit_um"]), np.array(info["origin_um"], "f8"), int(info["tile_size"])
    return grid_um, np.where(lo < 0, np.floor(lo), 0.0), 1024


def _snap(x, y, unit, origin):
    # 除法的舍入误差可能把正好在格线上的坐标推到前一格。
    out = [np.floor((v - o) / unit + 1e-6) for v, o in zip((x, y), origin)]
    for v in out:
        if v.size and (v.min() < 0 or v.max() >= 2**32 - 1):
            raise ValueError("coordinates are out of range; check um_per_unit and grid_um")
    return [v.astype("u4") for v in out]


def _points(source, name, gene, info, grid_um, min_qv, step):
    """返回写入表达的函数和几何信息。分两遍读，每次只有一个分区在内存里。"""
    frame = source.sdata.points[name]
    keys = frame.attrs.get("spatialdata_attrs", {})
    gene = gene or keys.get("feature_key") or _find(frame.columns, GENE)
    if gene is None or gene not in frame.columns:
        raise ValueError(f"which column of {name!r} holds the gene? Pass gene=...; there are {list(frame.columns)}")
    count, qv = _find(frame.columns, COUNT), _find(frame.columns, ("qv",))
    exon = _find(frame.columns, EXON) if count else None
    names = "gene" if info and gene == "gene" and "gene_id" in frame.columns else None
    ids = "gene_id" if names else gene
    used = [c for c in dict.fromkeys(("x", "y", gene, ids, count, exon, qv)) if c]
    if qv:
        step["parameters"]["min_qv"] = float(min_qv)
    left = [str(c) for c in frame.columns if c not in used or c == qv]
    if left:
        step["columns_not_imported"] = left
    m = source.matrix(frame, f"{name!r}")

    def parts(columns):
        for p in frame[columns].partitions:
            d = p.compute()
            n = len(d)
            if qv:
                q = pd.to_numeric(d[qv]).to_numpy("f8")
                d = d[np.isnan(q) | (q >= min_qv)]
            x, y = _apply(m, d["x"], d["y"])
            if not (np.isfinite(x).all() and np.isfinite(y).all()):
                raise ValueError(f"{name!r} has points without a position")
            yield d, x, y, n - len(d)

    lo, hi, rows, dropped, total = np.full(2, np.inf), np.full(2, -np.inf), 0, 0, 0
    genes = _Genes()
    for d, x, y, low in parts([c for c in used if c != exon]):
        dropped += low
        c = _whole(d[count], f"column {count!r}") if count else np.ones(len(d), "i8")
        rows += _write.Records.rows_for(c)
        total += int(c.sum())
        genes.of(d[ids], d[names] if names else None)
        if len(d):
            lo, hi = np.minimum(lo, [x.min(), y.min()]), np.maximum(hi, [x.max(), y.max()])
    if not rows:
        raise ValueError(f"{name!r} has no expression")
    genes.restore((info or {}).get("genes_without_counts", ()))
    if dropped:
        step["removed"].append({"reason": "low_quality", "unit": "transcripts", "n": dropped})
        step["notes"].append(f"transcripts with QV < {min_qv:g} omitted: {dropped}")
    unit, origin, tile = _geometry(lo, info, grid_um)
    width, height = (int(v[0]) + 1 for v in _snap(*(np.array([v]) for v in hi), unit, origin))

    def fill(records):
        for d, x, y, _ in parts(used):
            c = _whole(d[count], f"column {count!r}") if count else np.ones(len(d), "i8")
            e = np.minimum(_whole(d[exon], f"column {exon!r}"), c) if exon else None
            records.add(genes.of(d[ids]), *_snap(x, y, unit, origin), c, e)

    spot = (info["spot_shape"], float(info["spot_um"])) if info else ("point", 0.0)
    capture = None
    state = next((k for k, v in (info or {}).get("elements", {}).items() if v["kind"] == "capture_spots"), None)
    if state in source.sdata.points:
        s = source.sdata.points[state].compute()
        x, y = _snap(*_apply(source.matrix(source.sdata.points[state], state), s["x"], s["y"]), unit, origin)
        capture = x, y, s["tissue"].astype(str).map(TISSUE).to_numpy("u1")
    return dict(
        fill=fill, rows=rows, genes=genes.lists(), size=(width, height), unit=unit, origin=origin, tile=tile,
        spot=spot, exon=bool(exon), capture=capture, platform=info["platform"] if info else "transcripts", total=total,
    )


def _spot_shape(shapes):
    """大小一致的圆或方块是捕获点；其他形状是细胞。返回形状、半宽和中心。"""
    g = shapes.geometry
    kind = set(g.geom_type)
    if kind == {"Point"} and "radius" in shapes:
        r = shapes["radius"].to_numpy("f8")
        if np.ptp(r) <= 1e-3 * r.max():
            return "circle", 2 * float(np.median(r)), g.x.to_numpy(), g.y.to_numpy()
    elif kind == {"Polygon"} and (g.count_coordinates() == 5).all():
        a = g.area.to_numpy()
        if np.ptp(a) <= 1e-2 * a.max():
            c = g.centroid
            return "square", float(np.sqrt(np.median(a))), c.x.to_numpy(), c.y.to_numpy()
    return None


def _annotates(table):
    keys = table.uns.get("spatialdata_attrs")
    if not keys or keys.get("region") is None:
        return [], None, None
    region = keys["region"]
    return [region] if isinstance(region, str) else list(region), keys["region_key"], keys["instance_key"]


def _spot_table(source, name, layer, grid_um, step):
    """捕获点 × 基因的表，例如 Visium 和 Visium HD。"""
    import scipy.sparse

    table = source.sdata.tables[name]
    regions, region_key, instance_key = _annotates(table)
    shapes = [r for r in regions if r in source.sdata.shapes]
    if len(regions) != 1 or not shapes:
        raise ValueError(f"table {name!r} must describe exactly one shapes element, not {regions}")
    frame = source.sdata.shapes[shapes[0]]
    spot = _spot_shape(frame)
    if spot is None:
        raise ValueError(
            f"table {name!r} describes {shapes[0]!r}, which are cells and not spots of one size. Counts per cell do not "
            "say where the transcripts were, so they cannot be the expression of an iSOV file"
        )
    shape, side, x, y = spot
    m = source.matrix(frame, f"{shapes[0]!r}")
    side *= float(np.sqrt(abs(np.linalg.det(m[:, :2]))))
    x, y = _apply(m, x, y)
    counts = table.layers[layer] if layer else table.X
    if counts is None:
        raise ValueError(f"table {name!r} has no counts")
    counts = scipy.sparse.coo_matrix(counts)
    value = _whole(counts.data, f"the matrix of table {name!r}" + ("" if layer else " (use layer=... to choose raw counts)"))
    at = pd.Index(frame.index).get_indexer(table.obs[instance_key])
    lost = at < 0
    keep = (value > 0) & ~lost[counts.row]
    if lost.any():
        umi = int(value[lost[counts.row]].sum())
        step["removed"] += [
            {"reason": "no_position", "unit": "barcodes", "n": int(lost.sum())},
            {"reason": "no_position", "unit": "umi", "n": umi},
        ]
        step["notes"].append(f"spots without a position omitted: {int(lost.sum())}")
    if not keep.any():
        raise ValueError(f"table {name!r} has no expression")
    unit, origin, tile = _geometry(np.array([x.min(), y.min()]), None, grid_um)
    gx, gy = _snap(x, y, unit, origin)
    row, gene, value = at[counts.row[keep]], counts.col[keep], value[keep]
    state = np.full(len(gx), 3, "u1")
    if "in_tissue" in table.obs:
        inside = table.obs["in_tissue"].astype(str).str.lower().isin(["1", "1.0", "true"]).to_numpy()
        state[at[~lost]] = np.where(inside[~lost], 2, 1)
    names = [str(v) for v in table.var_names]
    ids = next((table.var[c].astype(str).tolist() for c in ("gene_ids", "gene_id") if c in table.var), names)
    step["parameters"]["spot_um"] = side

    def fill(records):
        for a in range(0, len(row), 4_000_000):
            s = slice(a, a + 4_000_000)
            records.add(gene[s], gx[row[s]], gy[row[s]], value[s])

    return dict(
        fill=fill, rows=_write.Records.rows_for(value), genes=(ids, names), size=(int(gx.max()) + 1, int(gy.max()) + 1),
        unit=unit, origin=origin, tile=tile, spot=(shape, side), exon=False, capture=(gx, gy, state),
        platform="spatialdata", total=int(value.sum()),
    )


def _full_resolution(element):
    """多分辨率图像取最精细的一级。"""
    import xarray as xr

    if isinstance(element, xr.DataArray):
        return element
    return next(iter(next(iter(element.children.values())).dataset.values()))


def _channels(name, image, auto):
    """要写的图层：`(名称, 读取函数, 形状, 类型)`。彩色图是一层，荧光每个通道各一层。"""
    data = image.transpose("c", "y", "x").data
    dtype = np.dtype(data.dtype)
    if dtype.kind == "b":
        data, dtype = data.astype("u1"), np.dtype("u1")
    if dtype not in (np.uint8, np.uint16):
        message = f"image {name!r} has {dtype} pixels; iSOV stores 8- or 16-bit unsigned integers"
        if auto:
            _warn(message + ". It was left out")
            return []
        raise ValueError(message)
    labels = [str(c) for c in image.coords["c"].values] if "c" in image.coords else [str(i) for i in range(len(data))]
    color = [c.lower() for c in labels[:3]] in (["r", "g", "b"], ["red", "green", "blue"]) or (
        len(labels) == 3 and dtype == np.uint8 and labels == ["0", "1", "2"]
    )
    shape = data.shape[1:]

    def rows(pick):
        return lambda a, b: np.asarray(pick(data, a, b))

    if color:
        return [(name, rows(lambda d, a, b: np.moveaxis(np.asarray(d[:3, a:b]), 0, -1)), (*shape, 3), dtype)]
    if len(labels) == 1:
        return [(name, rows(lambda d, a, b: d[0, a:b]), shape, dtype)]
    return [(f"{name} {c}", rows(lambda d, a, b, i=i: d[i, a:b]), shape, dtype) for i, c in enumerate(labels)]


def _trace(labels):
    """标签图中每个细胞的外轮廓，像素坐标，像素中心在 0.5。

    不用 `spatialdata.to_polygons`：它（0.9.1）把轮廓放在像素序号上，比图像偏左上半个像素。
    """
    from skimage.measure import find_contours, regionprops

    ids, rings = [], []
    for r in regionprops(labels):
        for c in find_contours(np.pad(r.image, 1).astype("f4"), 0.5):
            y, x = c[:, 0], c[:, 1]
            # 外轮廓和孔洞的走向相反。孔洞不画。
            if (x[:-1] * y[1:] - x[1:] * y[:-1]).sum() < 0:
                continue
            # 补的一圈抵消一个像素，再加半个像素到像素中心。
            rings.append(np.stack([x + r.bbox[1] - 0.5, y + r.bbox[0] - 0.5], 1))
            ids.append(str(r.label))
    return ids, rings


def _rings(shapes):
    """多边形的外环。同一细胞的几块分别是一个轮廓。返回编号、外环和带孔洞的个数。"""
    import shapely

    parts = shapes.geometry.explode(index_parts=False)
    exterior = shapely.get_exterior_ring(parts.values)
    xy, at = shapely.get_coordinates(exterior, return_index=True)
    rings = np.split(xy, np.flatnonzero(np.diff(at)) + 1) if len(xy) else []
    return [str(i) for i in parts.index[np.unique(at)]], rings, int((shapely.get_num_interior_rings(parts.values) > 0).sum())


def _columns(table, rows, instance_key, region_key, ids, restore):
    """把 obs 的列对到各个轮廓上。返回能写的列、略去的列和对不上的行数。"""
    obs = table.obs[rows] if rows is not None else table.obs
    key = pd.Index(obs[instance_key].astype(str))
    repeated = key.duplicated(keep="last")
    obs, key = obs[~repeated], key[~repeated]
    at = key.get_indexer(ids)
    unknown = len(key) - len(np.unique(at[at >= 0]))
    out, skipped = {}, []
    for c in obs.columns:
        if c in (region_key, instance_key):
            continue
        name, v = restore.get(c, str(c)).replace("/", "_"), obs[c]
        if pd.api.types.is_numeric_dtype(v) and not pd.api.types.is_bool_dtype(v):
            v = v.to_numpy("f4", na_value=np.nan)
            v = np.where(at >= 0, v[at], np.nan).astype("f4")
            v[~np.isfinite(v)] = np.nan
            usable = not np.isnan(v).all()
        else:
            cat = pd.Categorical(v)
            code = np.where(at >= 0, cat.codes[at], -1)
            seen = np.unique(code[code >= 0])
            usable = 0 < len(seen) <= MAX_LABELS
            v = ([str(cat.categories[i]) for i in seen], np.where(code >= 0, np.searchsorted(seen, code), -1))
        if usable and name not in out and name not in ("", ".", ".."):
            out[name] = v
        else:
            skipped.append(str(c))
    return out, skipped, unknown, int(repeated.sum())


def from_spatialdata(
    sdata,
    path,
    *,
    um_per_unit=None,
    coordinate_system="global",
    expression=None,
    gene=None,
    layer=None,
    images=None,
    cells=None,
    grid_um=GRID_UM,
    min_qv=MIN_QV,
    sample=None,
    overwrite=False,
):
    """Write a SpatialData object, or a `.zarr` store, to an iSOV file.

    `um_per_unit` is the size in micrometers of one unit of `coordinate_system`. SpatialData does not
    record it, and it is often a pixel and not a micrometer, so it has to be given. Only objects made by
    `to_spatialdata` can do without.

    `expression` names the points with the transcripts, or a table of counts per spot, as for Visium. It can
    be left out if there is only one candidate. `gene` is the column with the gene, `layer` the layer of the
    table with the raw counts. Counts per cell are refused: they do not say where the transcripts were.

    `images` and `cells` select elements by name; `[]` leaves all out. By default all images are written, and
    all polygons, or all labels if there are no polygons. Metadata comes from the tables that describe them.

    Transcripts with `qv` below `min_qv` are left out, as in `isov import`. What was left out is stored in the
    provenance of the file and returned as a list of notes.
    """
    import spatialdata as sd

    path = os.path.abspath(os.fspath(path))
    if os.path.exists(path) and not overwrite:
        raise FileExistsError(f"{path} exists; pass overwrite=True to replace it")
    if isinstance(sdata, (str, os.PathLike)):
        sdata = sd.read_zarr(sdata)
    if coordinate_system not in sdata.coordinate_systems:
        raise ValueError(f"no coordinate system {coordinate_system!r}; there are {sdata.coordinate_systems}")

    info = sdata.attrs.get("isov") or {}
    origin = info.get("elements", {})
    ours = coordinate_system == "global" and bool(info)
    if um_per_unit is None:
        if not ours:
            raise ValueError(
                "pass um_per_unit, the size of one unit of the coordinate system in micrometers: 1 if it is already "
                "micrometers, or the pixel size (such as 0.2125 for Xenium) if it is pixels"
            )
        um_per_unit = info["um_per_unit"]
    um_per_unit = float(um_per_unit)
    if not (np.isfinite(um_per_unit) and um_per_unit > 0 and grid_um > 0):
        raise ValueError("um_per_unit and grid_um must be positive")
    ours = ours and um_per_unit == info["um_per_unit"]
    source = _Source(sdata, coordinate_system, um_per_unit)

    from . import __version__

    step = {
        "action": "import",
        "software": f"isov (Python) {__version__}",
        "time": _write.now(),
        "source_format": "spatialdata",
        "inputs": [],
        "parameters": {"um_per_unit": um_per_unit, "coordinate_system": coordinate_system},
        "removed": [],
        "notes": [],
    }
    notes = step["notes"]
    store = os.path.basename(os.path.normpath(str(sdata.path))) if sdata.path else None

    def used(role, name, layer=None):
        # 只记文件夹的名称。完整路径里常有用户名和课题名。
        step["inputs"].append({"role": role, "file": f"{store}/{name}" if store else name} | ({"layer": layer} if layer else {}))

    # 表达
    if expression is None:
        expression = next((k for k, v in origin.items() if v["kind"] == "expression" and k in sdata.points), None)
    if expression is None:
        points = [
            k for k, v in sdata.points.items()
            if v.attrs.get("spatialdata_attrs", {}).get("feature_key") or _find(v.columns, GENE)
        ]
        spots = [
            k for k, t in sdata.tables.items()
            if (r := _annotates(t)[0]) and t.n_vars and r[0] in sdata.shapes and _spot_shape(sdata.shapes[r[0]])
        ]
        found = points or spots
        if len(found) != 1:
            raise ValueError(
                f"which element holds the expression? Pass expression=...; candidates are {found}" if found else
                "found no expression: it has to be points with a gene column, or a table of counts per spot of one size"
            )
        expression = found[0]
    if expression in sdata.points:
        kind = origin.get(expression, {}).get("kind")
        e = _points(source, expression, gene, info if ours and kind == "expression" else None, grid_um, min_qv, step)
    elif expression in sdata.tables:
        e = _spot_table(source, expression, layer, grid_um, step)
    else:
        raise KeyError(f"no points or table {expression!r}")
    used("expression", expression)

    # 图层。先决定写哪些，名称有问题时在写之前就报告。
    polygons = [k for k, v in sdata.shapes.items() if set(v.geometry.geom_type) <= {"Polygon", "MultiPolygon"}]
    spot_layer = _annotates(sdata.tables[expression])[0] if expression in sdata.tables else []
    auto = cells is None
    if auto:
        there = polygons if polygons else list(sdata.labels)
        cells = [k for k in there if k not in spot_layer and source.reaches(sdata[k])]
        for k in sdata.shapes:
            if k not in polygons and k not in spot_layer:
                _warn(f"shapes {k!r} are circles, not cell outlines. They were left out")
        far = [k for k in there if not source.reaches(sdata[k])]
        if far:
            _warn(f"{far} are not in the coordinate system {coordinate_system!r}. They were left out")
    cells = _chosen(cells, [*polygons, *sdata.labels], "polygons or labels")
    auto_images = images is None
    images = _chosen(images, list(sdata.images), "image")
    if auto_images:
        images = [k for k in images if source.reaches(sdata[k])]

    def original(key):
        return origin.get(key, {}).get("name", key)

    taken = Counter(original(k) for k in cells)
    if max(taken.values(), default=0) > 1:
        raise ValueError(f"two boundary layers have the same name: {[k for k, n in taken.items() if n > 1]}")

    partial = path + ".partial"
    try:
        with h5py.File(partial, "w", libver="earliest") as f:
            width, height = e["size"]
            if e["capture"] is not None:
                width, height = max(width, int(e["capture"][0].max()) + 1), max(height, int(e["capture"][1].max()) + 1)
            f.attrs.update(
                format="iSOV", version="1.1", platform=e["platform"], sample=sample or info.get("sample") or _stem(path),
                spot_shape=e["spot"][0],
            )
            f.attrs["unit_um"], f.attrs["spot_um"] = np.float64(e["unit"]), np.float64(e["spot"][1])
            f.attrs["origin_um"] = np.asarray(e["origin"], "f8")
            for k, v in dict(width=width, height=height, tile_size=e["tile"]).items():
                f.attrs[k] = np.uint32(v)
            _write.write_genes(f, *e["genes"])
            records = _write.Records(e["rows"], len(e["genes"][0]), width, height, e["tile"], e["exon"])
            e["fill"](records)
            records.write(f, width, height)
            del records
            if int(f.attrs["total_count"]) != e["total"]:
                raise RuntimeError("the counts written do not add up; please report this")
            if e["capture"] is not None:
                _write.write_capture(f, *e["capture"], e["tile"])

            for key in images:
                image = _full_resolution(sdata.images[key])
                m = source.matrix(sdata.images[key], f"image {key!r}")
                for name, read, shape, dtype in _channels(original(key), image, auto_images):
                    if name in f.get("images", ()):
                        raise ValueError(f"two images have the same name {name!r}")
                    _write.write_image(f, name.replace("/", "_"), read, shape, dtype, m)
                    used("image", key, name)

            for key in cells:
                name = original(key).replace("/", "_")
                m = source.matrix(sdata[key], f"{key!r}")
                if key in polygons:
                    ids, rings, holes = _rings(sdata.shapes[key])
                    if holes:
                        notes.append(f"{name}: holes in {holes} outlines were filled")
                else:
                    ids, rings = _trace(np.asarray(_full_resolution(sdata.labels[key]).data))
                rings = [np.stack(_apply(m, r[:, 0], r[:, 1]), 1) for r in rings]
                bad, ids = _write.write_cells(f, name, ids, rings, source=store)
                used("cells", key, name)
                if bad:
                    step["removed"].append({"reason": "invalid_outline", "unit": "outlines", "n": bad, "layer": name})
                    notes.append(f"{name}: invalid outlines omitted: {bad}")
                for t, table in sdata.tables.items():
                    region, region_key, instance_key = _annotates(table)
                    if key not in region:
                        continue
                    rows = (table.obs[region_key].astype(str) == key).to_numpy()
                    restore = origin.get(t, {}).get("columns", {})
                    columns, skipped, unknown, repeated = _columns(table, rows, instance_key, region_key, ids, restore)
                    done = f[f"segmentations/{name}"].get("metadata", {})
                    skipped += [c for c in columns if c in done]
                    _write.write_metadata(f, name, {c: v for c, v in columns.items() if c not in done})
                    used("metadata", t, name)
                    for n, reason, what in (
                        (unknown, "unknown_cell", "rows without an outline"),
                        (repeated, "repeated_cell", "rows that repeat a cell"),
                    ):
                        if n:
                            step["removed"].append({"reason": reason, "unit": "metadata_rows", "n": n, "layer": name})
                            notes.append(f"{name}: {what} omitted: {n}")
                    if skipped:
                        step.setdefault("columns_not_imported", []).extend(skipped)
                        notes.append(f"{name}: columns that are empty, repeated or have over {MAX_LABELS} texts omitted: {skipped}")
            for t, table in sdata.tables.items():
                region = _annotates(table)[0]
                if t != expression and region and not set(region) & set(cells) and cells and table.obs.shape[1] > 2:
                    notes.append(f"table {t!r} describes {region}, which was not written, so its metadata was left out")
            for note in notes:
                _warn(note)
            earlier = info.get("provenance", []) if ours else []
            _write.write_provenance(f, [*earlier, {k: v for k, v in step.items() if v}])
        os.replace(partial, path)
    finally:
        if os.path.exists(partial):
            os.remove(partial)
    return list(notes)


def _stem(path):
    name = os.path.basename(path)
    return name[:-5] if name.lower().endswith(".isov") else name
