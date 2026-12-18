"""跑完手稿里用到的全部性能测量（含帧率），结果写成 JSON。每项重复 3 次。

用法：python run.py 工作目录 输出.json    工作目录下有 s30 mid large s1000，各含 large.gef
"""
import json, os, re, subprocess, sys
from pathlib import Path

root, out = Path(sys.argv[1]), Path(sys.argv[2])
isov, latency, viewer = (f"target/release/{n}" for n in ("isov", "examples/latency", "isov-viewer"))


def timed(args, env=None):
    p = subprocess.run(["/usr/bin/time", "-l", *map(str, args)], capture_output=True, text=True, env={**os.environ, **(env or {})})
    assert p.returncode == 0, p.stderr
    num = lambda pat: float(re.search(pat, p.stderr).group(1))
    return p, {"seconds": num(r"([\d.]+) real"), "peak_footprint_mb": num(r"(\d+)\s+peak memory footprint") / 1e6, "max_rss_mb": num(r"(\d+)\s+maximum resident") / 1e6}


result = {"machine": subprocess.check_output(["sysctl", "-n", "machdep.cpu.brand_string"], text=True).strip(), "import": [], "latency": [], "viewer": []}
for name in ("s30", "mid", "large", "s1000"):
    gef, dst = root / name / "large.gef", root / name / "bench.isov"
    runs = []
    for _ in range(3):
        p, m = timed([isov, "--quiet", "import", gef, "-o", dst, "--overwrite"])
        runs.append(m)
    info = json.loads(p.stdout)
    result["import"].append({"records": info["records"], "gef_mb": gef.stat().st_size / 1e6, "isov_mb": dst.stat().st_size / 1e6, "runs": runs})
    lat = []
    for _ in range(3):
        p, m = timed([latency, dst])
        lat.append({"steps": [json.loads(l) for l in p.stdout.splitlines()], **m})
    result["latency"].append({"records": info["records"], "runs": lat})
    print(name, runs, file=sys.stderr)

full = root / "large" / "large.isov"
_, with_layers = timed([isov, "--quiet", "import", root / "large" / "large.gef", "-o", full, "--overwrite", "--image", root / "large" / "large_ssdna.tif", "--cells", root / "large" / "large_mask.tif"])
result["import_with_layers"] = {**with_layers, "isov_mb": full.stat().st_size / 1e6}
genes = "GENE00000,GENE00100,GENE05000"
for view, args in (("whole slide", []), ("1.2 mm", ["--center", "5000,5000", "--size", "1200"]), ("90 um", ["--center", "5000,5000", "--size", "90"])):
    runs = []
    for _ in range(3):
        p, m = timed([viewer, full, "--genes", genes, *args], {"ISOV_SCREENSHOT": str(root / "shot.ppm")})
        runs.append({"settled_ms": json.loads(re.search(r'\{"settled_ms".*?\}', p.stderr).group(0))["settled_ms"], **m})
    result["viewer"].append({"view": view, "runs": runs})
# 帧率：自动平移和缩放。垂直同步下看是否掉帧，关掉后看余量。窗口要在最前面，屏幕不能休眠。
result["frames"] = []
for mode in ("vsync", "uncapped"):
    runs = [[json.loads(l) for l in timed([viewer, full, "--genes", genes], {"ISOV_FPS": mode})[0].stdout.splitlines()] for _ in range(3)]
    result["frames"].append({"mode": mode, "runs": runs})
out.write_text(json.dumps(result, indent=1))
