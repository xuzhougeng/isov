"""Compare direct HDF5 ROI reads from a real GEF and its iSOV import.

Both readers use h5py and execute the same gene/ROI queries. This isolates the
storage layout from GUI or Python package overhead. The benchmark reports the
median of three fresh-reader runs. It needs ``numpy`` and ``h5py``.

    uv run --with numpy,h5py python tests/bench/compare_real.py \
        tissue.gef tissue.isov -o docs/paper/data/real_gef_compare.json
"""
from __future__ import annotations

import argparse
import json
import platform
import time
from pathlib import Path

import h5py
import numpy as np


ROI_UM = 100.0
GENE_RANKS = (1, 10, 100, 1_000, 10_000, 20_000)
BOXES = 8
REPEATS = 3


def morton(x: int, y: int) -> int:
    value = 0
    for bit in range(16):
        value |= ((x >> bit) & 1) << (2 * bit)
        value |= ((y >> bit) & 1) << (2 * bit + 1)
    return value


class Isov:
    def __init__(self, path: Path):
        self.file = h5py.File(path, "r")
        attrs = self.file.attrs
        self.tile_size = int(attrs["tile_size"])
        self.unit = float(attrs["unit_um"])
        self.origin = np.asarray(attrs["origin_um"], dtype=float)
        self.width = int(attrs["width"]) * self.unit
        self.height = int(attrs["height"]) * self.unit
        self.ptr = self.file["genes/record_ptr"][:]
        self.blocks = self.file["genes/block_ptr"][:]
        self.names = {name: i for i, name in enumerate(self.file["genes/name"][:])}

    def close(self) -> None:
        self.file.close()

    def roi(self, gene: bytes, box: tuple[float, float, float, float]) -> int:
        g = self.names[gene]
        b0, b1 = self.blocks[g], self.blocks[g + 1]
        tiles = self.file["blocks/tile"][b0:b1]
        counts = self.file["blocks/n"][b0:b1]
        start = self.ptr[g] + np.r_[0, np.cumsum(counts.astype("u8"))]
        lo, hi = [np.floor((np.asarray(p) - self.origin) / self.unit).astype(int) for p in (box[:2], box[2:])]
        total = 0
        for ty in range(lo[1] // self.tile_size, (hi[1] - 1) // self.tile_size + 1):
            for tx in range(lo[0] // self.tile_size, (hi[0] - 1) // self.tile_size + 1):
                key = morton(tx, ty)
                index = int(np.searchsorted(tiles, key))
                if index == len(tiles) or tiles[index] != key:
                    continue
                begin, end = int(start[index]), int(start[index + 1])
                pos = self.file["records/pos"][begin:end].astype(int)
                umi = self.file["records/count"][begin:end]
                x = tx * self.tile_size + pos % self.tile_size
                y = ty * self.tile_size + pos // self.tile_size
                total += int(umi[(x >= lo[0]) & (x < hi[0]) & (y >= lo[1]) & (y < hi[1])].sum())
        return total


class Gef:
    def __init__(self, path: Path):
        self.file = h5py.File(path, "r")
        table = self.file["geneExp/bin1/gene"][:]
        self.expression = self.file["geneExp/bin1/expression"]
        self.range = {
            name: (int(offset), int(count))
            for name, offset, count in zip(table["geneName"], table["offset"], table["count"])
        }
        self.names = list(self.range)
        self.counts = np.asarray(table["count"], dtype=np.uint64)
        self.width = float(self.expression.attrs.get("width", 0))
        self.height = float(self.expression.attrs.get("height", 0))

    def close(self) -> None:
        self.file.close()

    def roi(self, gene: bytes, box: tuple[float, float, float, float]) -> int:
        offset, count = self.range[gene]
        expression = self.expression[offset : offset + count]
        lo, hi = np.asarray(box[:2]) / 0.5, np.asarray(box[2:]) / 0.5
        mask = (expression["x"] >= lo[0]) & (expression["x"] < hi[0])
        mask &= (expression["y"] >= lo[1]) & (expression["y"] < hi[1])
        return int(expression["count"][mask].sum())


def selected_queries(gef_path: Path, isov: Isov) -> tuple[list[bytes], list[tuple[float, float, float, float]]]:
    with h5py.File(gef_path, "r") as file:
        table = file["geneExp/bin1/gene"][:]
    order = np.argsort(table["count"])[::-1]
    names = [bytes(table["geneName"][i]) for i in order]
    names = [name for name in names if name in isov.names]
    genes = [names[rank - 1] for rank in GENE_RANKS if rank <= len(names)]
    rng = np.random.default_rng(20261220)
    boxes = []
    for _ in range(BOXES):
        # Align bounds to the native 0.5 µm grid so both readers use exactly
        # the same half-open integer-bin ROI.
        x = float(np.floor(rng.uniform(0, max(0.0, isov.width - ROI_UM)) / isov.unit) * isov.unit)
        y = float(np.floor(rng.uniform(0, max(0.0, isov.height - ROI_UM)) / isov.unit) * isov.unit)
        boxes.append((x, y, x + ROI_UM, y + ROI_UM))
    return genes, boxes


def run(kind: str, path: Path, genes: list[bytes], boxes: list[tuple[float, float, float, float]]) -> dict:
    query_times: list[list[float]] = []
    values: list[list[int]] = []
    opens: list[float] = []
    for _ in range(REPEATS):
        started = time.perf_counter()
        store = Isov(path) if kind == "isov" else Gef(path)
        opens.append((time.perf_counter() - started) * 1_000)
        times, totals = [], []
        for gene in genes:
            for box in boxes:
                started = time.perf_counter()
                totals.append(store.roi(gene, box))
                times.append((time.perf_counter() - started) * 1_000)
        query_times.append(times)
        values.append(totals)
        store.close()
    return {
        "open_ms_median": float(np.median(opens)),
        "roi_ms_median": float(np.median(query_times)),
        "roi_ms_p95": float(np.percentile(query_times, 95)),
        "roi_ms_by_gene": [
            float(np.median(np.asarray(query_times)[:, i * len(boxes) : (i + 1) * len(boxes)]))
            for i in range(len(genes))
        ],
        "umi": values[0],
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("gef", type=Path)
    parser.add_argument("isov", type=Path)
    parser.add_argument("-o", "--output", type=Path)
    args = parser.parse_args()
    isov = Isov(args.isov)
    genes, boxes = selected_queries(args.gef, isov)
    isov.close()
    result = {
        "machine": platform.platform(),
        "processor": platform.processor(),
        "gef": {"file": args.gef.name, "bytes": args.gef.stat().st_size},
        "isov": {"file": args.isov.name, "bytes": args.isov.stat().st_size},
        "roi_um": ROI_UM,
        "repeats": REPEATS,
        "boxes": boxes,
        "genes": [gene.decode(errors="replace") for gene in genes],
        "isov_read": run("isov", args.isov, genes, boxes),
        "gef_read": run("gef", args.gef, genes, boxes),
    }
    result["umi_match"] = result["isov_read"]["umi"] == result["gef_read"]["umi"]
    text = json.dumps(result, indent=2)
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(text + "\n", encoding="utf-8")
    else:
        print(text)


if __name__ == "__main__":
    main()
