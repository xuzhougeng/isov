"""Check small Atera v6 grids with NumPy, imagecodecs and h5py.

Usage: python tests/interop/check_atera.py OUTS --isov target/release/isov --grid 5,3
The default is grid 5,3 of the 10x Atera WTA fresh-frozen breast cancer sample.
Uses codeword identities independently of the Rust reader's gene offsets.
"""
import argparse
from collections import Counter
import json
from pathlib import Path
import subprocess
import tempfile
import zipfile

import h5py
import imagecodecs
import numpy as np


def array(z, key):
    spec = json.loads(z.read(key + "/.zarray"))
    shape, chunks = spec["shape"], spec["chunks"]
    assert shape[1] == chunks[1]
    data = []
    for i in range((shape[0] + chunks[0] - 1) // chunks[0]):
        buf = imagecodecs.blosc_decode(z.read(f"{key}/{i}.0"))
        data.append(np.frombuffer(buf, spec["dtype"]).reshape(chunks, order=spec["order"]))
    return np.vstack(data)[:shape[0]]


def subset(z, keys, folder):
    attrs = json.loads(z.read(".zattrs"))
    grid = json.loads(z.read("grid/.zattrs"))
    sizes = dict(zip(grid["grid_keys"], grid["grid_number_objects"], strict=True))
    counts = [sizes[k] for k in keys]
    if not 0 < sum(counts) <= 1_000_000:
        raise ValueError("Choose a nonempty set of up to one million source rows for this in-memory check")
    # Copy original compressed chunks. Restrict only the grid manifest and RNA count.
    grid.update(grid_keys=keys, grid_number_objects=counts)
    attrs["number_rnas"] = sum(counts)
    with zipfile.ZipFile(folder / "transcripts.zarr.zip", "w") as dst:
        prefixes = ("gene_category/", *(f"grid/{key}/" for key in keys))
        for name in z.namelist():
            if name.startswith(prefixes) or name in (".zgroup", "grid/.zgroup"):
                dst.writestr(name, z.read(name))
        dst.writestr(".zattrs", json.dumps(attrs))
        dst.writestr("grid/.zattrs", json.dumps(grid))
    return sum(counts)


def reference(z, keys):
    attrs = json.loads(z.read(".zattrs"))
    grid = json.loads(z.read("grid/.zattrs"))
    names = attrs["gene_names"]
    mapping = np.asarray(attrs["codeword_gene_mapping"])
    col = json.loads(z.read("gene_category/.zattrs"))["column_names"].index("is_gene")
    gene = array(z, "gene_category")[:, col].astype(bool)
    expected = {}
    for key in keys:
        n = grid["grid_number_objects"][grid["grid_keys"].index(key)]
        if not n:
            continue
        prefix = f"grid/{key}/"
        code, q, pos, ids, overlap = [array(z, prefix + c) for c in (
            "codeword_identity", "quality_score", "location", "cell_id", "overlaps_nucleus")]
        assert all(len(v) == n for v in (code, q, pos, ids, overlap))
        features = mapping[code[:, 0]]
        for i in np.flatnonzero(gene[features] & (q[:, 0] >= 20)):
            hi, lo = map(int, ids[i])
            cell = (hi << 32) + lo
            label = str(cell) if cell != 2**64 - 1 else "UNASSIGNED"
            expected[f"{key}/{i}"] = (names[features[i]], *pos[i], label, int(overlap[i, 0]), q[i, 0])
    return expected


def verify(path, expected):
    totals = Counter(v[0] for v in expected.values())
    with h5py.File(path, "r") as f:
        genes = f["genes/name"].asstr()[:]
        assert len(genes) == len(totals)
        assert dict(zip(genes, f["genes/total"][:], strict=True)) == totals
        assert int(f.attrs["total_count"]) == len(expected)
        t = f["transcripts"]
        assert t["ptr"][-1] == len(expected)
        names = t["columns"].asstr()[:]
        fields = t["text"][:].tobytes().decode().split("\0")
        assert fields.pop() == "" and len(fields) == len(names) * len(expected)
        rows = iter(fields)
        for g, x, y in zip(t["gene"][:], t["x_um"][:], t["y_um"][:], strict=True):
            row = {k: next(rows) for k in names}
            actual = (genes[g], x, y, np.float32(row["z_location"]), row["cell_id"],
                      int(row["overlaps_nucleus"]), np.float16(row["qv"]))
            assert actual == expected.pop(row["transcript_id"]), row
        assert not expected
    return len(totals)


def check(z, experiment, keys, exe):
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        source = subset(z, keys, folder)
        expected = reference(z, keys)
        kept = len(expected)
        # The vendor count applies only to the complete slide.
        experiment.pop("num_transcripts_high_quality", None)
        (folder / "experiment.spatial").write_text(json.dumps(experiment), encoding="utf-8")
        out = folder / "check.isov"
        subprocess.run([exe, "import", folder, "--quiet", "--transcript-metadata", "-o", out], check=True)
        genes = verify(out, expected)
        print(json.dumps(dict(grids=keys, source=source, kept=kept, genes=genes, mismatches=0)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("--isov", default="isov")
    parser.add_argument("--grid", action="append")
    args = parser.parse_args()
    with zipfile.ZipFile(args.source / "transcripts.zarr.zip") as archive:
        check(archive, json.loads((args.source / "experiment.spatial").read_bytes()),
              list(dict.fromkeys(args.grid or ["5,3"])), args.isov)
