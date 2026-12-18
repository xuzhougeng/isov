"""生成手稿的全部配图。图 2、图 4 是软件的实际输出，图 3 来自 data/ 里的实测结果。

用法（在项目根目录）：python docs/paper/make_figures.py 模拟数据目录
数据目录由 tests/interop/make.py 和 check.py 生成。需要先 cargo build --release。
"""
import json, os, shutil, subprocess, sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle
from scipy.spatial import ConvexHull

data = Path(sys.argv[1])
here = Path(__file__).parent
work = data / "figures"; work.mkdir(exist_ok=True)
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, MUTED, GRID = "#191919", "#666666", "#e3e3e3"
plt.rcParams.update({
    "font.family": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 7.5, "axes.titlesize": 8, "axes.labelsize": 7.5,
    "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK,
    "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "pdf.fonttype": 42, "savefig.dpi": 300,
})


def isov(*args):
    p = subprocess.run(["target/release/isov", "--quiet", *map(str, args)], capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    return p.stdout


def letter(ax, s, dx=-0.02, dy=1.02):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=10, fontweight="bold", ha="right", va="bottom")


def save(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(here / "figures" / f"{name}.{ext}", bbox_inches="tight", pad_inches=0.04, facecolor="white")
    plt.close(fig)


def render(file, genes, center, size, px=900, cells=None):
    out = work / f"{Path(file).name}_{size}_{cells}.png"
    info = json.loads(isov("render", file, "--genes", ",".join(genes), "--center", f"{center[0]},{center[1]}", "--size", size, "--px", px, "-o", out, *(["--cells", cells] if cells else [])))
    return plt.imread(out), info


def scale_bar(ax, size_um, length, n):
    """图像坐标系为 n × n 像素。"""
    w = length / size_um * n
    # 盖住渲染图自带的细比例尺，换成带数字的。
    ax.add_patch(Rectangle((n - w - n * .08, n * .865), w + n * .08, n * .135, color="black", lw=0))
    ax.plot([n - w - n * .05, n - n * .05], [n * .95] * 2, color="white", lw=2, solid_capstyle="butt")
    ax.text(n - n * .05 - w / 2, n * .935, f"{length} µm", color="white", ha="center", va="bottom", fontsize=6.5)


SPOT = (281, 202.2)
T_CELL, EPITHELIAL = ["CD3D", "CD3E", "TRAC"], ["EPCAM"]
PALETTE = ["#4ADE80", "#F472B6", "#FBBF24", "#38BDF8"]

# 百创数据没有自带边界，用同一张 mask 和染色图，按像素大小放进去。
bmk = work / "bmk.isov"
shutil.copy(data / "bmk.isov", bmk)
isov("add", bmk, "--cells", data / "mask.tif", "--image", data / "ssdna.tif", "--um-per-px", 0.5, "--offset-um", "0,0")
FILES = [("Stereo-seq", "0.5 µm grid", data / "stereo_gem.isov"), ("Visium HD", "2 µm squares", data / "visium_hd.isov"),
         ("BMK S3000", "2.5 µm spots", bmk), ("Xenium", "single molecules", data / "xenium.isov")]


def figure1():
    fig = plt.figure(figsize=(7.2, 5.5))
    ax = fig.add_axes([0.03, 0.60, 0.95, 0.37]); ax.set_xlim(0, 100); ax.set_ylim(0, 40); ax.axis("off")
    def box(x, y, w, h, title, lines=(), face="#f4f6f9", edge="#c3cad3"):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=0.8", fc=face, ec=edge, lw=0.8))
        step = 3.2
        top = y + h / 2 + step * len(lines) / 2
        ax.text(x + w / 2, top, title, ha="center", va="center", fontsize=7.8, fontweight="bold")
        for i, l in enumerate(lines):
            ax.text(x + w / 2, top - step * (i + 1), l, ha="center", va="center", fontsize=6.6, color=MUTED)
    inputs = ["Stereo-seq (GEM, GEF)", "Visium HD", "BMK S3000", "Xenium, transcript tables", "Stain images", "Cell boundaries"]
    for i, t in enumerate(inputs):
        box(2, 33.2 - i * 6.6, 25, 5.2, "")
        ax.text(14.5, 35.8 - i * 6.6, t, ha="center", va="center", fontsize=7)
        ax.add_patch(FancyArrowPatch((27.4, 35.8 - i * 6.6), (37.4, 20 + (2.5 - i) * 2.6), arrowstyle="-|>", mutation_scale=6, lw=0.7, color=MUTED, shrinkA=0, shrinkB=0))
    ax.text(32.2, 37.6, "import once", ha="center", fontsize=6.6, color=MUTED)
    box(38, 5, 26, 30, "One iSOV file", ["standard HDF5, no plug-in", "native expression records", "gene × tile index", "total-expression pyramid", "stain image pyramids", "cell outlines in µm"], "#eaf2fd", BLUE)
    box(75, 22.5, 23, 12.5, "iSOV viewer", ["a person judges", "each cell outline"])
    box(75, 5, 23, 12.5, "isov command line", ["scripts and AI agents", "every answer is JSON"])
    for y in (28.75, 11.25):
        ax.add_patch(FancyArrowPatch((64.5, y), (74.5, y), arrowstyle="-|>", mutation_scale=7, lw=0.8, color=MUTED, shrinkA=0, shrinkB=0))
    ax.text(69.4, 30.1, "reads only\nthe view", ha="center", va="bottom", fontsize=6.6, color=MUTED)
    letter(ax, "a", 0.005, 0.96)

    # Morton 顺序：8 × 8 个 tile，突出一个 2 × 2 的四叉树节点。
    ax = fig.add_axes([0.05, 0.17, 0.27, 0.35]); ax.set_aspect("equal"); ax.axis("off")
    ax.set_xlim(-0.2, 8.2); ax.set_ylim(8.2, -0.2)
    code = lambda x, y: sum((x >> b & 1) << 2 * b | (y >> b & 1) << 2 * b + 1 for b in range(3))
    order = sorted(((x, y) for x in range(8) for y in range(8)), key=lambda p: code(*p))
    for i in range(9):
        ax.plot([0, 8], [i, i], color=GRID, lw=0.6); ax.plot([i, i], [0, 8], color=GRID, lw=0.6)
    node = (4, 2)
    ax.add_patch(Rectangle(node, 2, 2, fc=BLUE, alpha=0.28, lw=0))
    pts = np.array(order) + 0.5
    ax.plot(pts[:, 0], pts[:, 1], color=MUTED, lw=0.9)
    ax.plot(*pts[0], "o", color=MUTED, ms=3)
    ax.set_title("Tiles are visited in Z (Morton) order", pad=4)
    letter(ax, "b", 0.0, 1.02)

    # 记录的排列：基因 → Morton → 位置。
    ax = fig.add_axes([0.05, 0.02, 0.27, 0.12]); ax.set_xlim(0, 100); ax.set_ylim(0, 10); ax.axis("off")
    for x, w, name in ((0, 24, "gene A"), (24, 54, "gene B"), (78, 22, "gene C")):
        ax.add_patch(Rectangle((x + .4, 4), w - .8, 4, fc="#f4f6f9", ec="#c3cad3", lw=0.8))
        ax.text(x + w / 2, 9.8, name, ha="center", va="center", fontsize=6.8)
    lo = code(*node) / 64
    ax.add_patch(Rectangle((24.4 + lo * 53.2, 4), 4 / 64 * 53.2, 4, fc=BLUE, lw=0))
    ax.text(50, 1.4, "the shaded block of gene B\nis one contiguous range", ha="center", va="center", fontsize=6.6, color=MUTED)

    for i, (size, text, bar) in enumerate(((400, "0.4 mm", 100), (120, "120 µm", 20), (40, "40 µm", 10))):
        ax = fig.add_axes([0.37 + i * 0.212, 0.17, 0.2, 0.35])
        img, info = render(FILES[0][2], T_CELL + EPITHELIAL, SPOT, size)
        ax.imshow(img); ax.set_xticks([]); ax.set_yticks([]); [s.set_visible(False) for s in ax.spines.values()]
        scale_bar(ax, size, bar, img.shape[0])
        ax.set_title(f"{text} field", pad=4)
        if i == 0: letter(ax, "c", 0.0, 1.02)
    ax = fig.add_axes([0.37, 0.10, 0.62, 0.07]); ax.axis("off"); ax.set_xlim(0, 10); ax.set_ylim(0, 1)
    for k, (g, c) in enumerate(zip(T_CELL + EPITHELIAL, PALETTE)):
        ax.plot(1.2 + k * 2.2, .5, "o", color=c, ms=5); ax.text(1.45 + k * 2.2, .5, g, va="center", style="italic")
    save(fig, "figure1")


def error_layers():
    """在同一份数据上放四套边界：一套正确，三套各带一种典型错误。"""
    truth = json.loads((data / "cells.json").read_text())
    angle = np.linspace(0, 2 * np.pi, 32, endpoint=False)
    disc = lambda c: np.array(c[:2]) + np.stack([np.cos(angle), np.sin(angle)], -1) * (c[2] + 0.6)
    def hull(*cells):
        p = np.concatenate([disc(c) for c in cells]); return p[ConvexHull(p).vertices]
    big, small = truth["big"], truth["small"]
    xy = np.array([c[:2] for c in big])
    nearest = {}
    for c in small:
        nearest.setdefault(int(np.linalg.norm(xy - c[:2], axis=1).argmin()), []).append(c)
    merged, i = [disc(c) for c in small], 0
    while i < len(big):
        pair = i + 1 < len(big) and np.linalg.norm(xy[i] - xy[i + 1]) < 18
        merged.append(hull(big[i], big[i + 1]) if pair else disc(big[i])); i += 2 if pair else 1
    layers = {
        "correct": [disc(c) for c in big + small],
        "absorbed": [hull(c, *nearest.get(i, [])) for i, c in enumerate(big)],
        "merged": merged,
        "shifted": [disc(c) + [4, 3] for c in big + small],
    }
    file = work / "errors.isov"
    shutil.copy(data / "stereo_gem.isov", file)
    for name, polygons in layers.items():
        features = [{"type": "Feature", "id": i + 1, "geometry": {"type": "Polygon", "coordinates": [[*p.tolist(), p[0].tolist()]]}} for i, p in enumerate(polygons)]
        path = work / f"{name}.geojson"
        path.write_text(json.dumps({"type": "FeatureCollection", "features": features}))
        isov("add", file, "--cells", path, "--um-per-px", 1, "--offset-um", "0,0")
    return file


def figure2():
    fig = plt.figure(figsize=(7.2, 4.35))
    def panel(k, img, title):
        ax = fig.add_axes([0.005 + (k % 4) * 0.249, 0.555 - (k // 4) * 0.465, 0.24, 0.397])
        ax.imshow(img); ax.set_xticks([]); ax.set_yticks([]); [s.set_visible(False) for s in ax.spines.values()]
        ax.set_title(title, pad=3, fontsize=7.3); scale_bar(ax, 60, 10, img.shape[0])
        ax.text(0.03, 0.97, "abcdefgh"[k], transform=ax.transAxes, fontsize=10, fontweight="bold", color="white", va="top",
                bbox={"fc": "black", "ec": "none", "pad": 1.5})
    for k, (name, unit, file) in enumerate(FILES):
        panel(k, render(file, T_CELL + EPITHELIAL, SPOT, 60)[0], f"{name}, {unit}")
    file = error_layers()
    for k, (layer, title) in enumerate((("correct", "Correct outlines"), ("absorbed", "T cell absorbed by a neighbour"), ("merged", "Two cells merged"), ("shifted", "Outlines shifted by 5 µm"))):
        panel(4 + k, render(file, T_CELL + EPITHELIAL, SPOT, 60, cells=layer)[0], title)
    ax = fig.add_axes([0, 0.0, 1, 0.06]); ax.axis("off"); ax.set_xlim(0, 100); ax.set_ylim(0, 1)
    for k, (g, c) in enumerate(zip(T_CELL + EPITHELIAL, PALETTE)):
        ax.plot(12 + k * 13, .5, "o", color=c, ms=5.5); ax.text(13.6 + k * 13, .5, g, va="center", style="italic")
    ax.plot([64, 67], [.5, .5], color=INK, lw=1); ax.text(68, .5, "cell outline", va="center"); ax.text(100, .5, "simulated tissue", va="center", ha="right", color=MUTED)
    save(fig, "figure2")


def figure3():
    perf = json.loads((here / "data" / "performance.json").read_text()); cmp = json.loads((here / "data" / "compare.json").read_text())
    med = lambda runs, k: float(np.median([r[k] for r in runs]))
    n = np.array([r["records"] for r in perf["import"]]) / 1e6
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.0), gridspec_kw={"hspace": 0.5, "wspace": 0.34})
    ticks = [30, 100, 300, 1000]
    def logx(ax):
        ax.set_xscale("log"); ax.set_xlim(20, 1400); ax.set_xticks(ticks, [str(t) for t in ticks]); ax.minorticks_off(); ax.set_xlabel("Expression records (million)"); ax.grid(axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True)
    ax = axes[0, 0]; y = [med(r["runs"], "peak_footprint_mb") / 1e3 for r in perf["import"]]
    ax.plot(n, y, "-o", color=BLUE, ms=5, lw=1.6); ax.set_ylim(0, 1); logx(ax); ax.set_ylabel("Peak memory (GB)"); ax.set_title("Import memory stays constant", loc="left")
    ax.annotate(f"{y[0]:.2f}", (n[0], y[0]), xytext=(0, 6), textcoords="offset points", ha="center"); ax.annotate(f"{y[-1]:.2f}", (n[-1], y[-1]), xytext=(0, 6), textcoords="offset points", ha="center")
    ax = axes[0, 1]; y = [med(r["runs"], "seconds") for r in perf["import"]]
    ax.plot(n, y, "-o", color=BLUE, ms=5, lw=1.6); ax.set_yscale("log"); ax.set_yticks([1, 3, 10, 30], ["1", "3", "10", "30"]); ax.set_ylim(1, 60); ax.minorticks_off(); logx(ax); ax.set_ylabel("Import time (s)"); ax.set_title("Import time grows with the data", loc="left")
    for i in (0, -1): ax.annotate(f"{y[i]:.1f}", (n[i], y[i]), xytext=(0, 7), textcoords="offset points", ha="center")

    ax = axes[1, 0]
    style = {"gef": ("Vendor GEF on disk", ORANGE, "s"), "memory": ("GEF loaded into memory", AQUA, "^"), "isov": ("iSOV on disk", BLUE, "o")}
    for k, (label, c, m) in style.items():
        g = cmp[k]["genes"]; ax.plot([p["rank"] for p in g], [p["ms"] for p in g], m, color=c, ms=4.5, mec="white", mew=0.5, label=label)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.minorticks_off(); ax.set_ylim(0.002, 900)
    ax.set_xticks([1, 10, 100, 1000, 10000], ["1", "10", "100", "1,000", "10,000"]); ax.set_yticks([0.01, 0.1, 1, 10, 100], ["0.01", "0.1", "1", "10", "100"])
    ax.set_xlabel("Gene rank by abundance"); ax.set_ylabel("Time to read one gene\nin 100 × 100 µm (ms)"); ax.grid(axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True)
    ax.legend(frameon=False, fontsize=6.8, loc="upper right", handletextpad=0.2, borderaxespad=0); ax.set_title("Reading a small region", loc="left")

    ax = axes[1, 1]
    rows = [("GEF loaded\ninto memory", cmp["memory"], AQUA), ("Vendor GEF\non disk", cmp["gef"], ORANGE), ("iSOV\non disk", cmp["isov"], BLUE)]
    for i, (name, r, c) in enumerate(rows):
        ax.barh(i, r["peak_mb"], color=c, height=0.55); ax.text(r["peak_mb"] + 40, i, f"{r['peak_mb']:,.0f} MB; ready in {r['open_ms'] / 1e3:.1f} s" if r["open_ms"] > 100 else f"{r['peak_mb']:,.0f} MB; ready in {r['open_ms']:.0f} ms", va="center", fontsize=7)
    ax.set_yticks(range(3), [r[0] for r in rows]); ax.tick_params(axis="y", length=0, labelcolor=INK); ax.invert_yaxis(); ax.set_xlim(0, 5000); ax.set_xticks([0, 1000, 2000, 3000]); ax.set_xlabel("Peak memory for 40 such reads (MB)"); ax.spines["left"].set_visible(False); ax.set_title("Memory of the three approaches", loc="left")
    for a, s in zip(axes.flat, "abcd"): letter(a, s, -0.13, 1.03)
    save(fig, "figure3")


def figure4():
    shot = work / "viewer.ppm"
    subprocess.run(["target/release/isov-viewer", str(data / "stereo_gem.isov"), "--genes", ",".join(T_CELL + EPITHELIAL), "--center", "281,202.2", "--size", "85"],
                   env={**os.environ, "ISOV_SCREENSHOT": str(shot), "ISOV_LANG": "en"}, check=True, capture_output=True, timeout=60)
    from PIL import Image
    img = np.asarray(Image.open(shot))
    fig = plt.figure(figsize=(7.2, 7.2 * img.shape[0] / img.shape[1])); ax = fig.add_axes([0, 0, 1, 1]); ax.imshow(img); ax.axis("off")
    save(fig, "figure4")


for f in (figure1, figure2, figure3, figure4):
    f()
