"""生成 README 和 docs/index.html 的配图。全部是软件的实际输出，数据是模拟的。

用法（在项目根目录）：python docs/images/make.py 模拟数据目录
数据目录由 tests/interop/make.py 生成。需要先 cargo build --release。截图时会短暂弹出窗口。
"""
import json, os, subprocess, sys
from pathlib import Path

import numpy as np, pandas as pd
from PIL import Image

data, here = Path(sys.argv[1]), Path(__file__).parent
work = data / "readme"; work.mkdir(exist_ok=True)
demo = work / "demo.isov"
T_CELL = "T cell:CD3D,CD3E,TRAC"


def isov(*args):
    subprocess.run(["target/release/isov", "--quiet", *map(str, args)], check=True, stdout=subprocess.DEVNULL)


def cell_types():
    """给模拟细胞编一份细胞类型，只为展示着色。"""
    c = np.array([p[:2] for p in json.loads((data / "cells.json").read_text())["big"]])
    rng, d = np.random.default_rng(3), c - [330, 290]
    r = np.hypot(*d.T) + 22 * np.sin(np.arctan2(*d.T) * 5)
    t = np.where(c[:, 1] < 190 + 40 * np.sin(c[:, 0] / 70), "Luminal", "Basal")
    t = np.where(r < 120, "Tumor core", np.where(r < 185, "Tumor edge", t))
    mix = rng.random(len(c)) < 0.06
    t[mix] = rng.choice(["Tumor edge", "Luminal", "Basal"], mix.sum())
    pd.DataFrame({"cell_id": np.arange(len(c)) + 1, "cell_type": t}).to_csv(work / "obs.csv", index=False)


def zoom(width=760, height=428, frames=32):
    """从大范围放大到一个漏掉的 T 细胞，再退回去。"""
    target, start, near, far = np.array([281, 202.2]), np.array([300, 300]), 56, 560
    images = []
    for i in range(frames):
        t = i / (frames - 1)
        w = far * (near / far) ** (t * t * (3 - 2 * t))
        x, y = target + (start - target) * (w - near) / (far - near)
        h = w * height / width
        png = work / f"zoom{i:02}.png"
        isov("render", demo, "--genes", "EPCAM", "--markers", T_CELL, "--bbox", f"{x - w / 2},{y - h / 2},{x + w / 2},{y + h / 2}", "--px", width, "-o", png)
        images.append(Image.open(png).convert("RGB"))
    loop = images + images[-2:0:-1]
    ms = [75] * len(loop); ms[0], ms[frames - 1] = 900, 2200
    loop[0].save(here / "zoom.webp", save_all=True, append_images=loop[1:], duration=ms, loop=0, quality=50, method=6)


def screenshot(name, *args):
    for lang in ("zh", "en"):
        shot = work / "shot.ppm"
        subprocess.run(["target/release/isov-viewer", str(demo), *args], check=True, env={**os.environ, "ISOV_LANG": lang, "ISOV_SCREENSHOT": str(shot)}, timeout=60)
        # 默认的压缩方法会把面积很小的颜色（基因的点）并成灰色。
        Image.open(shot).convert("RGB").quantize(256, Image.Quantize.FASTOCTREE, dither=Image.Dither.NONE).save(here / f"{name}.{lang}.png", optimize=True)


cell_types()
isov("import", data / "stereo.gem.gz", "-o", demo, "--overwrite", "--sample", "demo", "--image", data / "ssdna.tif", "--cells", data / "mask.tif", "--metadata", work / "obs.csv")
zoom()
screenshot("missed", "--markers", T_CELL, "--genes", "EPCAM", "--center", "281,202.2", "--size", "85")
screenshot("types", "--color-by", "cell_type", "--rotate", "18", "--center", "300,300", "--size", "640")
