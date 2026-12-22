"""用 anndata 写出 .h5ad，检查 `isov add --metadata x.h5ad` 读到的每个细胞的值。

用法：python h5ad.py ISOV_BINARY    需要 anndata、h5py
"""
import json, subprocess, sys, tempfile, warnings
from pathlib import Path

warnings.filterwarnings("ignore")
import anndata as ad, h5py, numpy as np, pandas as pd

N = 400
isov = str(Path(sys.argv[1]).resolve())

def call(*args, ok=True):
    r = subprocess.run([isov, "--quiet", *map(str, args)], capture_output=True, text=True)
    assert (r.returncode == 0) == ok, r.stderr or r.stdout
    return json.loads(r.stdout if ok else r.stderr)

def table(rng):
    """列名、写进 obs 的列、预期的种类、预期的值（文字，或 None = 没有数据）。"""
    kind = rng.choice(["T cell", "肿瘤", "B, naive"], N)
    leiden = rng.integers(0, 12, N)
    real = rng.random(N).astype("f4") * 100
    gaps = np.where(np.arange(N) % 5 == 0, np.nan, real)
    many = rng.permutation(N) * 1000 + 2**40
    kind_gaps = [None if i % 7 == 0 else k for i, k in enumerate(kind)]
    out = {
        "cell_type": (pd.Categorical(kind), "category", list(kind)),
        # 声明为分类的数字仍是分类，哪怕取值像连续的计数。
        "leiden": (pd.Categorical(leiden.astype(str)), "category", list(leiden.astype(str))),
        "batch": (pd.Categorical(np.arange(N) // 2 % 200), "category", [str(i // 2 % 200) for i in range(N)]),
        "plain_text": (np.array(kind, object), "category", list(kind)),
        "category_gaps": (pd.Categorical(kind_gaps), "category", kind_gaps),
        "score": (real, "continuous", list(real)),
        "score_gaps": (gaps, "continuous", [None if np.isnan(v) else v for v in gaps]),
        "umis": (many, "continuous", list(many.astype("f4"))),
        "is_tumor": (kind == "肿瘤", "category", [str(k == "肿瘤") for k in kind]),
        "a b (c)": (real * 2, "continuous", list(real * 2)),
    }
    if tuple(int(v) for v in ad.__version__.split(".")[:2]) >= (0, 8):
        mask = np.arange(N) % 3 == 0
        out["maybe_int"] = (pd.arrays.IntegerArray(many, mask), "continuous", [None if m else np.float32(v) for v, m in zip(many, mask)])
        out["maybe_bool"] = (pd.arrays.BooleanArray(kind == "肿瘤", mask), "category", [None if m else str(k == "肿瘤") for k, m in zip(kind, mask)])
    return out

def outlines(path, ids):
    """编号对应的轮廓，另加一个 metadata 里没有的细胞。"""
    with open(path, "w") as f:
        print("cell_id,vertex_x,vertex_y", file=f)
        for i, c in enumerate([*ids, "extra"]):
            x, y = i % 20 * 10 + 5, i // 20 * 10 + 5
            for dx, dy in ((0, 0), (6, 0), (0, 6)): print(f"{c},{x + dx},{y + dy}", file=f)

def check(isov_file, truth, ids):
    with h5py.File(isov_file) as f:
        s = f["segmentations/cells"]
        row = {c: i for i, c in enumerate(s["cell_id"].asstr()[:])}
        at = [row[c] for c in ids]
        assert set(s["metadata"]) == set(truth), set(s["metadata"]) ^ set(truth)
        for name, (_, kind, want) in truth.items():
            m = s["metadata"][name]
            assert m.attrs["kind"] == kind, (name, m.attrs["kind"])
            if kind == "continuous":
                v = m["value"][:]
                assert np.isnan(v[row["extra"]])
                np.testing.assert_array_equal(v[at], np.array([np.nan if w is None else w for w in want], "f4"), name)
            else:
                label, code = m["label"].asstr()[:], m["code"][:]
                assert code[row["extra"]] == 65535
                got = [None if c == 65535 else label[c] for c in code[at]]
                assert got == list(want), (name, got[:5], want[:5])

with tempfile.TemporaryDirectory() as d:
    d = Path(d)
    rng = np.random.default_rng(0)
    (d / "t.csv").write_text("gene,x,y\nA,1,1\n")
    truth = table(rng)
    names = [f"cell-{i}" for i in range(N)]
    obs = pd.DataFrame({k: v[0] for k, v in truth.items()}, index=names)
    shuffled = obs.iloc[rng.permutation(N)]
    done = 0
    for compression in (None, "gzip", "lzf"):
        path = d / f"{compression}.h5ad"
        ad.AnnData(np.ones((N, 3), "f4"), obs=shuffled.copy()).write_h5ad(path, compression=compression)
        outlines(d / "cells.csv", names)
        out = d / "s.isov"
        call("import", d / "t.csv", "-o", out, "--overwrite", "--cells", f"cells={d / 'cells.csv'}", "--metadata", path)
        check(out, truth, names)
        step = call("info", out)["provenance"][-1]
        assert any(i["file"] == path.name for i in step["inputs"]), step
        done += 1

    # 编号在 obs 的一列里而不在 obs_names 里，以及反过来：都用对得上的那个。
    ids = [str(2**60 + i) for i in range(N)]
    for index, column, outline in ((names, [int(i) for i in ids], ids), (ids, names, ids)):
        a = ad.AnnData(np.ones((N, 1), "f4"), obs=pd.DataFrame({"cell_id": column, "score": truth["score"][0]}, index=index))
        a.write_h5ad(d / "ids.h5ad")
        outlines(d / "cells.csv", outline)
        call("import", d / "t.csv", "-o", out, "--overwrite", "--cells", f"cells={d / 'cells.csv'}")
        call("add", out, "--metadata", d / "ids.h5ad")
        with h5py.File(out) as f: assert "score" in f["segmentations/cells/metadata"]
        extra = {"score": truth["score"]}
        with h5py.File(out, "r+") as f:
            for k in set(f["segmentations/cells/metadata"]) - {"score"}: del f["segmentations/cells/metadata"][k]
        check(out, extra, ids)
        done += 1

    # 说清楚为什么不行，而不是读出错的东西。
    e = call("import", d / "ids.h5ad", "-o", d / "x.isov", ok=False)["error"]
    assert e["code"] == "unrecognized_input" and "--metadata" in e["hint"], e
    e = call("info", d / "ids.h5ad", ok=False)["error"]
    assert "--metadata" in e["hint"], e
    ad.AnnData(np.ones((3, 1), "f4"), obs=pd.DataFrame(index=list("xyz"))).write_h5ad(d / "empty.h5ad")
    assert call("add", out, "--metadata", d / "empty.h5ad", ok=False)["error"]["code"] == "missing_column"
    with h5py.File(d / "old.h5ad", "w") as f: f["obs"] = np.zeros(3, [("index", "S4"), ("n", "f4")])
    assert call("add", out, "--metadata", d / "old.h5ad", ok=False)["error"]["code"] == "unsupported_h5ad"

print(f"h5ad ok: anndata {ad.__version__}, {done} files, {len(truth)} column types")
