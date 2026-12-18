# iSOV：高分辨空间转录组的统一格式与细胞分割检查器

只做一件事：**让人用眼睛检查细胞分割对不对。**

把原始表达、核染色和细胞边界叠在一起看。如果 CD3D、TRAC 的点聚成一团却落在边界之外，
或者被划进旁边的大细胞，就是分割漏掉了这个 T 细胞。

- 各平台数据统一成一种文件 `.isov`，之后的程序不再区分平台
- 数据始终留在磁盘上，只读当前视野需要的部分
- 打开文件、切换基因、从全片放大到单个细胞都不需要等

## 支持的数据

| 平台 | 选择什么 | 需要知道的 |
|---|---|---|
| Stereo-seq | `.gem` / `.gem.gz` / `.gef` | 有 cellbin GEF 时可作为边界导入 |
| Visium HD | Space Ranger 输出文件夹 | 使用 2 µm 方格；H&E 配准自动读取 |
| 百创 S3000 | `matrix.mtx` + `barcodes_pos` 所在文件夹 | 按相邻点间距 3.5 µm 换算，可修改 |
| Xenium 等 | 输出文件夹，或含 gene、x、y 的 csv / parquet | QV < 20 的转录本会被去掉 |

染色图：TIFF（第一页）、PNG、JPEG。细胞边界：标签或二值 mask、GeoJSON、cellbin GEF、顶点表。
**不支持 JPEG2000 压缩的 TIFF**，需要先另存为其他压缩方式。

细胞 metadata：csv、tsv（可 gzip）或 parquet，每行一个细胞，用 `cell_id` 列（或 `barcode`、没有列名的行名列）
对应细胞边界。scanpy 的 `adata.obs.to_csv("obs.csv")` 可以直接用。

## 安装

不需要 Python、Conda、命令行或其他软件。从 [Releases](https://github.com/xuzhougeng/isov/releases) 下载：

| 系统 | 文件 | 怎么装 |
|---|---|---|
| macOS 12 及以上，Apple 芯片 | `iSOV-<版本>-macos-arm64.dmg` | 打开后把 iSOV 拖进“应用程序” |
| Windows 10 / 11，64 位 | `iSOV-<版本>-windows-x64.zip` | 解压整个文件夹，双击 `isov-viewer.exe` |

安装包还没有代码签名，第一次打开会被系统拦住：

- macOS：在访达里右键点“打开”；macOS 15 及以后，到“系统设置 → 隐私与安全性”里点“仍要打开”。
- Windows：点“更多信息”，再点“仍要运行”。

Windows 版是交叉编译的，还没有在真机上验证。Intel 芯片的 Mac 和 Linux 暂时没有安装包，见[从源码构建](#从源码构建)。

## 使用

打开程序，点“导入原始数据”，或直接把文件拖进窗口。导入只需做一次。

| 操作 | 方式 |
|---|---|
| 移动 | 拖动，或触控板双指滑动 |
| 缩放 | 滚轮、双指捏合、双击、`+` `-` |
| 回到全片 | `F` |
| 旋转切片 | 左上角输入角度，按住 Shift 拖动，或触控板双指旋转 |
| 临时隐藏边界和着色 | 按住空格 |
| 查看细胞编号 | 指针移到细胞上 |
| 分清空白是没测到还是没有捕获点 | 指针移到空白处（Visium HD、百创；其他平台没有捕获点清单） |

基因名可以用逗号分隔，一次粘贴多个。左下角会说明当前看到的是原始分辨率，还是合并后的表达。

**标记组**：单个基因太稀疏时，把一类细胞的几个 marker 合成一组，显示为一个颜色。点“新建标记组…”，
或在基因框里输入 `小胶质细胞: Csf1r, Cx3cr1, Tmem119`。同一位置的 UMI 会加在一起。标记组只在这次打开期间有效，不写进文件。

**细胞 metadata**：点“添加染色图、边界或 metadata…”导入后，选一列给细胞着色。细胞类型、聚类等按分类着色，
点图例可以隐藏某一类；总 UMI、基因数等按连续数值着色，颜色范围取 2%–98% 分位。
整数列会自动判断是聚类编号还是计数，判断错了可以用“按分类显示”切换。

旋转只影响显示，坐标始终是文件里的微米。

## 给 agent 用

`isov` 的每个命令在标准输出给出一个 JSON，进度和错误以 JSON 逐行写到标准错误。没有交互提问。
错误带有 `code` 和说明怎么改的 `hint`。完整约定和示例见 `isov --help`。

```bash
isov info raw_data/
```

```bash
isov import raw_data/ -o s.isov --image dapi.tif --cells mask.tif
```

```bash
isov render s.isov --genes CD3D,TRAC,EPCAM --center 5200,3100 --size 80 -o roi.png
```

```bash
isov add s.isov --metadata obs.csv
```

```bash
isov render s.isov --markers 'T cell:CD3D,CD3E,TRAC' --markers 'Epithelium:EPCAM,KRT8' -o sets.png
```

`isov info` 列出已有的 metadata，`isov cells` 给出每个细胞的值。

`isov info` 遇到原始数据时，会直接给出可执行的导入命令。需要人来判断时，把同一位置交给界面：

```bash
isov-viewer s.isov --genes CD3D,TRAC,EPCAM --center 5200,3100 --size 80
```

界面还接受 `--markers`、`--color-by 列名` 和 `--rotate 角度`。`isov render` 暂时不画 metadata 着色，也不旋转。

## 性能

模拟的 1 cm² Stereo-seq 芯片，20000 × 20000 个点，25000 个基因。Apple M6，24 GB 内存，文件已在系统缓存里。

| | 3.03 亿条记录 | 9.58 亿条记录 |
|---|---|---|
| 导入表达：时间 / 峰值内存 | 11 秒 / 0.60 GB | 35 秒 / 0.62 GB |
| 打开文件 | 3 ms | 3 ms |
| 读一个普通基因的全片（中位） | 0.3 ms | 0.3 ms |
| 读最高表达基因的全片（最慢） | 44 ms | 59 ms |

3.03 亿条记录加上 100 万个细胞和 20000 × 20000 的染色图：导入 21 秒、0.82 GB，
界面启动后约 0.1 秒显示完整画面，占用约 0.2 GB 内存。
连续平移和缩放保持 60 帧/秒（屏幕刷新率），三次测量没有掉帧；关掉垂直同步是 240–300 帧/秒。

这些数字来自**模拟数据**，还没有在真实芯片上测过。测量脚本在 `tests/bench`，原始结果在 `docs/paper/data`。

## 代码与文档

| | |
|---|---|
| [docs/FORMAT.md](docs/FORMAT.md) | 格式规范，附 Python 读取示例 |
| [docs/design/SCOPE.md](docs/design/SCOPE.md) | 功能范围，以及明确不做什么 |
| [docs/design/conversation.md](docs/design/conversation.md) | 设计讨论原文（当时的工作名称是 SEF） |
| [docs/paper/manuscript.docx](docs/paper/manuscript.docx) | 文章手稿，由 `manuscript.md` 生成 |
| `crates/isov-core` | 格式的读写 |
| `crates/isov-import` | 各平台数据的导入 |
| `crates/isov-cli`、`crates/isov-viewer` | 命令行和界面 |

## 从源码构建

需要 Rust 1.92 以上，不需要安装 HDF5 或其他系统库。

```bash
cargo build --release
```

得到 `target/release/isov-viewer` 和 `target/release/isov`。生成安装包：`scripts/package-macos.sh`（dmg）、
`scripts/package-windows.sh`（在 macOS 或 Linux 上用 zig 交叉编译出 zip）。两个脚本开头写明了各自需要的工具；
macOS 的脚本还写了正式签名和公证要设置的环境变量。

测试：`cargo test --release`。`tests/interop` 用独立的 Python 库生成各平台文件，导入后与真值逐条比较。
