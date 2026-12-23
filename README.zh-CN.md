<div align="center">

# iSOV

**把原始表达、核染色和细胞边界叠在一起，一眼看出细胞分割对不对。**

Stereo-seq、Visium HD、百创 S3000、Xenium，同一种文件，同一个界面。<br>
上亿条记录，笔记本上毫秒级打开。

[下载](https://github.com/xuzhougeng/isov/releases/latest) ·
[两分钟上手](#两分钟上手) ·
[给 agent 用](#给-agent-用) ·
[格式规范](docs/FORMAT.md) ·
[English](README.md)

![macOS](https://img.shields.io/badge/macOS-12%2B%20Apple%20silicon-1F5FBF)
![Windows](https://img.shields.io/badge/Windows-10%20%2F%2011%20x64-1F5FBF)
![Rust](https://img.shields.io/badge/Rust-1.92%2B-B7410E)
![HDF5](https://img.shields.io/badge/format-标准%20HDF5-2EA44F)

<img src="docs/images/zoom.webp" width="760" alt="从大范围一路放大到一个没有边界的 T 细胞">

<sub>粉色是 T 细胞标记 CD3D + CD3E + TRAC，绿色是 EPCAM，白线是细胞边界。停下来的地方有一个 T 细胞，却没有边界。<br>这段动画使用模拟数据。下方还有可直接拖入的 <a href="examples/atera">Atera 乳腺癌真实数据示例</a>。</sub>

</div>

## 分割错了，后面全错

分割决定每条转录本属于哪个细胞。漏掉一个 T 细胞，它的 CD3D 就会丢失，或者算到旁边的上皮细胞头上，
之后的聚类、注释、差异分析都会跟着错，而且只看表达矩阵很难发现。

在原始信号上却往往一眼就能看见：

![四种平台上的同一处漏检，以及正确、吞并、合并、偏移四种分割结果](docs/paper/figures/figure2.png)

<sub>上排：同一处漏掉的 T 细胞，在四个平台上的样子。下排：分割正确、T 细胞被邻居吞并、两个细胞被合并、边界整体偏移 5 µm。</sub>

iSOV 只做这一件事：把证据快速、如实地摆在一起，由你来判断。

## 为什么用它

- **不用等。** 3 亿条记录的芯片，打开文件 3 ms，连续缩放 60 帧/秒。
- **不挑电脑。** 数据留在磁盘上，只读当前视野。导入 9.6 亿条记录，内存峰值 0.62 GB。
- **不挑平台。** 导入一次，得到一个 `.isov` 文件，之后的操作完全一样。
- **不用写代码。** 下载、打开、把文件拖进窗口。不需要 Python 或 Conda。
- **如实显示。** 2 µm 的方格就画成 2 µm 的方格；合并显示时，屏幕上会写明。
- **不锁数据。** `.isov` 是标准 HDF5，用 `h5py` 就能读，[规范](docs/FORMAT.md)里有现成代码。文件里记着自己的来历和被过滤掉的数量。

## 两分钟上手

**1. 安装。** 从 [Releases](https://github.com/xuzhougeng/isov/releases/latest) 下载：

| 系统 | 文件 | 怎么装 |
|---|---|---|
| macOS 12 及以上，Apple 芯片 | `iSOV-<版本>-macos-arm64.dmg` | 打开后把 iSOV 拖进“应用程序” |
| Windows 10 / 11，64 位 | `iSOV-<版本>-windows-x64.zip` | 解压整个文件夹，双击 `isov-viewer.exe` |

<details>
<summary><b>第一次打开被系统拦住？</b></summary>

安装包还没有代码签名，需要手动放行一次：

- macOS：在访达里右键点“打开”；macOS 15 及以后，到“系统设置 → 隐私与安全性”里点“仍要打开”。
- Windows：点“更多信息”，再点“仍要运行”。

</details>

**2. 导入。** 把原始数据拖进窗口，平台会自动识别。每份数据只需导入一次。

**3. 看。** 输入几个标记基因，放大，找那些聚成一团却没有边界的点。

<img src="docs/images/missed.zh.png" alt="iSOV 界面：三团 T 细胞信号都没有细胞边界">

界面有中文和英文，默认跟随系统语言，可以在窗口上方随时切换。

<details>
<summary><b>手边没有数据？生成一份模拟数据试试</b></summary>

需要 [uv](https://docs.astral.sh/uv/) 和本仓库的源码。会在 `demo-data` 里生成四个平台的原始文件：

```bash
uv run --with h5py,numpy,pandas,pyarrow,tifffile,scipy,imagecodecs tests/interop/make.py demo-data
```

然后把 `demo-data/stereo.gem.gz` 拖进窗口，染色图选 `ssdna.tif`，细胞边界选 `mask.tif`。

</details>

## 支持的数据

把**一个样本文件夹**拖进窗口，核对识别出的文件和尺度，再点「开始导入」。如果文件夹中有同一平台的多份样本，先从下拉列表里选一份。默认保存在样本旁边，重名时自动加上 ` (2)` 等编号。

有明确配准信息时，查看器会预选 Stereo-seq 的配准 ssDNA、Xenium 的焦平面核染色图或 Visium 的组织图。已找到的细胞和细胞核边界会列在导入框里，Xenium 和 CosMx 的配套注释优先关联细胞边界。MERFISH 优先使用 `cell_categories.csv`。任何预选的图层都可以移除或改选。

| 平台 | 选择什么 | 需要知道的 |
|---|---|---|
| **Stereo-seq** | `.gem`、`.gem.gz`、`.gef` 或包含 `tissue.gef` 和 `cellbin.gef` 的目录 | cellbin GEF 可作为边界导入 |
| **Visium HD** | Space Ranger 输出文件夹 | 使用 2 µm 方格。自动配准图像和边界需要 `tissue_positions.parquet` |
| **Visium** | 含 `filtered_feature_bc_matrix` 或 `raw_feature_bc_matrix`（MTX）及 `spatial` 的目录 | 默认点间距 100 µm，直径 55 µm。单文库靶向基因表达数据还可用 `molecule_info.h5` 和 `spatial/tissue_positions.csv` |
| **百创 S3000、DBiT、SeekSpace** | MTX、features、barcodes 及 `barcodes_pos.tsv` 或 `cell_locations.tsv`，可用 gzip 压缩 | 百创默认间距 3.5 µm。DBiT 请核对目录名中的间距，SeekSpace 请用 `--pitch-um` 指定实际间距 |
| **Xenium** | 输出文件夹或转录本表 | 过滤 QV < 20 的转录本。有 `experiment.xenium` 时自动读取原图像素大小 |
| **Atera** | 含 `experiment.spatial` 和 `transcripts.zarr.zip` 的 Atera Onboard Analysis 1.1.1 输出文件夹 | 只解压外层 ZIP。查看器自动预选同目录的 `cells.zarr.zip` 和 2D DAPI 图像 |
| **CosMx** | 含全局像素坐标的单个 `*tx_file.csv` 或所在目录 | 从配置读取 `ImPixel_nm`，缺失时暂用 0.12028 µm，请核对或用 `--unit-um` 修改。轮廓和 metadata 按视野与细胞编号联合匹配 |
| **CosMx 细胞矩阵** | 含同前缀 `*exprMat_file.csv` 和 `*metadata_file.csv` 的目录，支持 gzip | 优先使用转录本表。仅有矩阵时，在细胞中心显示各靶标的汇总计数，不提供单分子位置。无归属的 `cell_ID=0` 计数单独报告 |
| **MERFISH** | 包含 `detected_transcripts.parquet` 或 CSV 的区域目录 | 表达投影到 XY，GeoParquet 边界按 `ZIndex` 分层，metadata 按 `EntityID` 匹配 |

| 图层 | 格式 |
|---|---|
| 染色图 | TIFF（第一页）、PNG、JPEG。JPEG 2000 压缩的 TIFF（压缩标记 34712）支持 8 位和 16 位灰度 |
| 细胞边界 | 标签或二值 mask、GeoJSON、cellbin GEF、顶点表，可以同时放几套。Cellpose、StarDist 等导出的 TIFF 或 PNG 标签图可以直接用 |
| 细胞 metadata | csv、tsv（可 gzip）、parquet，每行一个细胞；或 AnnData 的 `.h5ad`，读其中的 `obs`。scanpy 的 `adata.obs.to_csv("obs.csv")` 可以直接用 |

运行 `isov info 路径` 查看推荐导入命令和尺度提示。MERFISH 的边界和 metadata 一起导入时，所有 Z 层都会匹配。向现有文件追加 metadata 时，可用 `--metadata-layer "Cells Z3"` 指定某一层（假设原边界集名为 `Cells`）。

### Atera WTA

用 0.2.0 安装包或本次代码构建的查看器试试 [1.3 MB 的示例](examples/atera)。拖入 `examples/atera/Atera-Breast-FF`，
勾选“保留转录本 ID 和归属等信息”。导入后在“转录本着色”选择 `cell_id`，在“叠加轮廓”选择 `cells_nuclei`。

<img src="examples/atera/cell_id.png" width="760" alt="Atera 乳腺癌真实视野，按细胞归属为转录本着色，并叠加细胞和细胞核轮廓">

<sub>数据来自 10x Genomics 的 <a href="https://www.10xgenomics.com/datasets/atera-wta-ff-human-breast-cancer">Atera WTA 新鲜冷冻人乳腺癌样本</a>，按 <a href="https://creativecommons.org/licenses/by/4.0/">CC BY 4.0</a> 许可裁剪并用 iSOV 渲染。</sub>

把解压后的样本目录拖入查看器即可。程序直接分块读取原始 v6 压缩包中的 Zarr v2 数组，保留
`is_gene` 为真且 QV ≥ 20 的分子，包括未分配给细胞的分子。DAPI 像素大小取自 `experiment.spatial`。
同一份轮廓文件会生成 `cells` 和 `cells_nuclei` 两层。勾选逐分子检查时，以网格名和过滤前从零开始的行号
生成转录本编号。数十亿条记录的样本启用此选项可能需要数百 GB 临时空间。
如果 Atera 元数据提供高质量转录本数，导入框会在开始前给出保守的临时空间估算。

```sh
isov import OUTS -o sample.isov --cells OUTS/cells.zarr.zip --image OUTS/morphology_2d/ch0000_dapi.ome.tif --transcript-metadata
isov-viewer sample.isov --cells cells --overlay cells_nuclei --transcript-color cell_id
```

已用 [10x 新鲜冷冻乳腺癌样本](https://www.10xgenomics.com/datasets/atera-wta-ff-human-breast-cancer)的局部网格核对，整片导入仍待验证。
安装 NumPy、imagecodecs 和 h5py，并将 `isov` 放入 PATH 后，可运行
`python tests/interop/check_atera.py OUTS --grid 5,3` 用原始码字独立核对一个网格。

## 能做什么

<img src="docs/images/types.zh.png" alt="按细胞类型着色，并把切片旋转 18°">

**细胞 metadata 着色。** 导入细胞类型、聚类或总 UMI，选一列给细胞上色。点图例可以隐藏某一类；
连续数值的颜色范围取 2%–98% 分位。整数列会自动判断是聚类编号还是计数，判断错了可以用“按分类显示”切换。
细胞用 `cell_id` 列对应，没有时用 `barcode` 或没有列名的行名列。

**几种分割换着看。** 平台自带的、Cellpose 的、StarDist 的边界可以放进同一个文件，导入时各起一个名字，
之后在左侧勾选，就能在同一位置切换。每套可以选自己的颜色，画成轮廓、填充（mask）或两者都画，各有透明度。
只填充时，挨在一起的细胞会连成一片，要看清分界请同时打开轮廓。

**同时看两套轮廓。** 勾选主边界，在“叠加轮廓”选择另一套。填充、细胞 metadata 和鼠标拾取属于主边界。
两套轮廓可以分别改色，按住空格同时隐藏。

**逐分子检查。** 将每行一个分子的 CSV、TSV、Parquet 或样本文件夹拖入窗口，勾选“保留转录本 ID 和归属等信息”。
放大后在“转录本着色”选择列，悬停查看分子编号、基因和各列原值。无需细胞轮廓。该选项需要额外的临时空间和存储空间，
旧文件需要从原表重新导入才能补全分子信息。

每个转录本瓦片内都有小型空间索引，密集区域悬停时无需扫描整块分子。指针放在细胞上后，点击“聚焦细胞”
即可把视野移到该细胞。

同一张表中可以加入多套 `assignment_方法名` 列。若外部方法单独提供 Parquet 表，可用[合并脚本](scripts/join_assignments.py)
按唯一的 `transcript_id` 匹配。脚本使用 PyArrow 和磁盘上的临时 SQLite 数据库，方法表另需 `cell_id`。
允许方法表只覆盖部分分子，遇到重复编号或来自其他样本的未知编号会报错。

```sh
python scripts/join_assignments.py transcripts.parquet other.parquet joined.parquet --method Other
isov import joined.parquet --transcript-metadata -o review.isov
isov-viewer review.isov --transcript-color cell_id --compare-assignment assignment_Other
```

明确未分配请写 `UNASSIGNED`，空值表示缺数据。各工具若用 0 等标签表示背景，先核实含义再转换。
默认只比较有无分配。两列编号已逐细胞对应时，才勾选“两列使用同一套细胞 ID”。分配差异需要人工复核，不能直接判错。
已导入两套命名边界时，可用 `--cells First --overlay Second` 复现视图。字段规则见[逐分子检查](docs/FORMAT.md#逐分子检查)。

**暂时不看某个基因。** 点基因或标记组前的眼睛按钮，或点它的名称，就会从画面上隐藏；再点恢复，颜色和基因都还在。

**自选颜色。** 点基因或边界旁的圆点，从调色板选，或输入颜色代码（如 `#FF8800`）。
颜色和显示方式不写进数据文件；想留住它们，就保存视野。

**标记组。** 单个基因太稀疏时，把几个 marker 合成一个颜色，同一位置的 UMI 相加。
点“新建标记组…”，或在基因框里输入 `小胶质细胞: Csf1r, Cx3cr1, Tmem119`。标记组不写进数据文件；想留住它们，就保存视野。

**保存视野，以后再回来。** 点“保存视野…”，位置、旋转角度、基因、标记组、颜色、图层和 metadata 着色会存成一个很小的
JSON 文件。用“打开…”或拖入窗口，就回到同一个画面。要把发现交给别人，把 JSON 和 `.isov` 文件一起发过去即可：
原来的路径不在时，会找 JSON 旁边的同名数据文件。`isov render --view isov-view.json -o view.png` 不开界面也能画出来。

**旋转切片。** 转到你习惯的方向。只影响显示，坐标始终是文件里的微米。

**查看空白处有没有捕获点。** 对 Visium 和提供了点位表的矩阵，指针移到空白处就会显示该位置是否有捕获点。

| 操作 | 方式 |
|---|---|
| 移动 | 拖动，或触控板双指滑动 |
| 缩放 | 滚轮、双指捏合、双击、`+` `-` |
| 回到全片 | `F` |
| 旋转 | 左上角输入角度，按住 `Shift` 拖动，或触控板双指旋转 |
| 临时隐藏边界和着色 | 按住 `空格` |
| 查看细胞编号 | 指针移到细胞上 |
| 聚焦当前细胞 | 点击“聚焦细胞” |
| 保存视野 | 点击“保存视野…” |
| 回到保存的视野 | 打开那个 JSON 文件，或拖入窗口 |

基因名可以用逗号分隔，一次粘贴多个。

## 给 agent 用

命令行工具 `isov` 和界面读同一个文件。每个命令在标准输出给出一个 JSON，从不交互提问；
出错时给出稳定的 `code` 和说明怎么改的 `hint`。完整约定见 `isov --help`。

```bash
# 这是什么数据？直接给出可执行的导入命令
isov info raw_data/

# 导入，同时带上染色图、边界和细胞 metadata
isov import raw_data/ -o s.isov --image dapi.tif --cells mask.tif --metadata obs.csv

# 把任意位置画成 PNG
isov render s.isov --markers 'T cell:CD3D,CD3E,TRAC' --genes EPCAM --center 5200,3100 --size 80 -o roi.png

# 加入几种软件的分割结果，各起一个名字；再挑一套，指定颜色和画法
isov add s.isov --cells Cellpose=run1/mask.tif --cells StarDist=run2/mask.tif
isov render s.isov --genes CD3D --colors '#FF8800' --cells StarDist --cells-style both --cells-color '#FFFF00' -o stardist.png

# 按一列 metadata 给细胞着色，并转动切片；结果里列出每一类的颜色
isov render s.isov --color-by cell_type --rotate 30 -o types.png
```

让 agent 找出可疑位置，再把同一处交给人判断：

```bash
isov-viewer s.isov --genes CD3D,TRAC,EPCAM --center 5200,3100 --size 80
```

反过来也可以：人用“保存视野…”存下的画面能直接画成图，脚本也能写出视野交给人打开。
字段见[格式规范](docs/FORMAT.md#保存的视野)。

```bash
isov render --view isov-view.json -o view.png
isov-viewer isov-view.json
```

`isov info s.isov` 会列出文件的来历：由哪些原始文件、用什么参数导入，过滤掉了多少记录。
其他软件写出的 `.isov` 可以用 `isov validate s.isov` 核对是否符合规范。

还有 `query`（表达记录）、`cells`（轮廓和 metadata）、`genes`（查基因名）、`add`（追加图层）。
界面接受同样的 `--markers`、`--colors`、`--cells`、`--overlay`、`--cells-style`、`--cells-color`、`--color-by` 和 `--rotate`。
`isov render` 不画单个转录本，也不画全部基因的总表达；视野里有这些内容时，结果的 `notes` 会说明。

Windows 的 zip 里带有 `isov.exe`；macOS 的安装镜像里没有 `isov`，需要从源码构建。

## 与 SpatialData、AnnData 互转

[Python 包](python/README.md)可以读 `.isov`，也可以与 [SpatialData](https://spatialdata.scverse.org) 互转：

```python
import isov
isov.to_spatialdata("s.isov").write("s.zarr")
isov.from_spatialdata("s.zarr", "s.isov")                          # 上一行写出的
isov.from_spatialdata("xenium.zarr", "x.isov", um_per_unit=0.2125)  # 别处得到的，要说明坐标单位是多少微米
```

表达、图像、边界和 metadata 都会带过去，会丢什么见[说明](python/README.md#what-is-lost)。

在 scanpy 里注释好的细胞类型，直接把 `.h5ad` 加进来就能叠在图上看，不需要 Python：

```bash
isov add s.isov --metadata annotated.h5ad
```

只有每个细胞计数的 `.h5ad` 不能单独变成 `.isov`，因为里面没有原始表达位置。

## 性能

真实数据的比较结果和同类工具能力表见 [benchmark 报告](docs/paper/benchmark.md)。

模拟的 1 cm² Stereo-seq 芯片，20000 × 20000 个点，25000 个基因。Apple M6，24 GB 内存，文件已在系统缓存里。

| | 3.03 亿条记录 | 9.58 亿条记录 |
|---|---:|---:|
| 导入表达：时间 / 峰值内存 | 11 秒 / 0.60 GB | 35 秒 / 0.62 GB |
| 文件大小：GEF → iSOV | 1.10 → 0.70 GB | 3.25 → 1.83 GB |
| 打开文件 | **3 ms** | **3 ms** |
| 读一个普通基因的全片（中位） | **0.3 ms** | **0.3 ms** |
| 读最高表达基因的全片（最慢） | 44 ms | 59 ms |

再加上 100 万个细胞和 20000 × 20000 的染色图，界面启动后约 0.1 秒显示完整画面，占用约 0.2 GB 内存。
连续平移和缩放保持 60 帧/秒（屏幕刷新率），没有掉帧。

这些数字来自**模拟数据**，还没有在真实芯片上测过。测量脚本在 [`tests/bench`](tests/bench)，原始结果在 [`docs/paper/data`](docs/paper/data)。

## 怎么做到的

```mermaid
flowchart LR
  A[Stereo-seq] --> I
  B[Visium HD] --> I
  C[百创 S3000] --> I
  D[Xenium 等] --> I
  E[染色图 · 边界 · metadata] --> I
  I([导入一次]) --> F[(一个 .isov 文件<br/>标准 HDF5)]
  F -->|只读当前视野| G[iSOV 界面<br/>人来判断]
  F -->|JSON| H[isov 命令行<br/>脚本和 agent]
```

记录先按基因、再按空间填充曲线（Z-order）排列。于是任何基因、任何缩放层级的一块区域，在磁盘上都是连续的一段，
一次顺序读就能取出，不需要预先存很多份不同分辨率的表达。细节见[格式规范](docs/FORMAT.md)。

## 明确不做

不运行分割算法，不修改边界，不重新归属表达，不导出细胞矩阵，也不自动判断哪里错了。
边界和理由写在[功能范围](docs/design/SCOPE.md)里。

目前的限制：Windows 版是交叉编译的，还没有在真机上验证；Intel 芯片的 Mac 和 Linux 没有安装包。

## 从源码构建

需要 Rust 1.92 以上，不需要安装 HDF5 或其他系统库。

```bash
cargo build --release
```

得到 `target/release/isov-viewer` 和 `target/release/isov`。

<details>
<summary><b>测试、打包与代码结构</b></summary>

测试用 `cargo test --release`。`tests/interop` 用独立的 Python 库生成各平台文件，导入后与真值逐条比较；
`tests/interop/conformance.py` 只按格式规范写出文件和各种错误，检查 `isov validate`。

安装包用 `scripts/package-macos.sh`（dmg）和 `scripts/package-windows.sh`（在 macOS 或 Linux 上用 zig 交叉编译出 zip）生成。
脚本开头写明了各自需要的工具，以及 macOS 正式签名和公证要设置的环境变量。

| | |
|---|---|
| `crates/isov-core` | 格式的读写 |
| `crates/isov-import` | 各平台数据的导入 |
| [`python`](python/README.md) | Python 包：读取，与 SpatialData 互转 |
| `crates/isov-cli`、`crates/isov-viewer` | 命令行和界面 |
| [docs/index.html](docs/index.html) | 英文文档页：界面、命令行和格式规范 |
| [docs/FORMAT.md](docs/FORMAT.md) | 格式规范，附 Python 读取示例 |
| [examples/format](examples/format) | 两个标准样例文件，供开发读写程序时测试 |
| [docs/design/SCOPE.md](docs/design/SCOPE.md) | 功能范围，以及明确不做什么 |
| [docs/design/conversation.md](docs/design/conversation.md) | 设计讨论原文（当时的工作名称是 SEF） |
| [docs/paper/manuscript.docx](docs/paper/manuscript.docx) | 文章手稿，由 `manuscript.md` 生成 |

</details>

## 许可证

代码采用 [MIT 许可证](LICENSE)，[格式规范](docs/FORMAT.md)采用 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/deed.zh-hans)。
`examples/atera` 的数据来自 10x Genomics，按 CC BY 4.0 使用，见[说明](examples/atera/README.md)。

---

用着不顺手，或者想支持新的平台？[提一个 issue](https://github.com/xuzhougeng/isov/issues)。标记组、旋转和 metadata 着色都来自实验人员的反馈。
