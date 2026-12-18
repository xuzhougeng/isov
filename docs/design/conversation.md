# 设计空间转录组格式（完整设计讨论）

> 来源：https://chatgpt.com/share/6b24bf52-b060-83e9-b5c5-64eca69a8dbd ，2026-12-18 同步。
> 这是原始讨论的存档；实际实现范围以 [SCOPE.md](SCOPE.md) 为准。

---

# 用户

我想要为高分辨率空间转录组数据设计一个更好的on-disk格式，可以快速从on-disk格式中抽提出想要的信息，而不用把所有数据load进去。同时，我希望在bin1或者spots level展示基因表达，而核染色或ssDNA只作为一个图层叠加在上面

# ChatGPT

我认为这个方向值得做。尤其对于 Stereo-seq、BMK-S3000、Visium HD 等高分辨率空间转录组技术，传统以 cell × gene 或 spot × gene 矩阵为核心的数据组织方式，并不是最高效的原始数据存储范式。

你的需求实际上包含两个相互关联、但应该独立设计的问题：

- Storage engine：如何组织高分辨率空间表达数据，实现低内存、高速、随机访问，而不需要加载完整表达矩阵。
- Visualization engine：如何以原始捕获分辨率（bin1 / spot level）展示基因表达，并将 ssDNA、DAPI、H&E、细胞分割结果作为独立的可选图层。

我倾向于设计一种 spatial-native、gene-indexed、multi-resolution 的 on-disk 数据格式，而不是在 AnnData 或 Seurat 对象上继续增加功能。

### 1. 从第一性原理重新定义空间转录组数据

传统 scRNA-seq 的基本数据结构是二维矩阵：

$$
M_{s,g}=\operatorname{count}(s,g)
$$

但是对于高分辨率空间转录组，更自然的逻辑数据结构其实是一个稀疏的三维张量：

$$
\boxed{E(x,y,g)=\operatorname{UMI}(x,y,g)}
$$

其中：

- $x,y$：原始捕获单元的空间坐标；
- $g$：gene index；
- $E(x,y,g)$：该空间位置上对应基因的 UMI count。

逻辑数据模型：每个基因对应一个稀疏的二维空间表达平面。物理存储中不需要创建稠密三维数组。

这个结构的好处是，原始表达数据不依赖任何细胞分割、binning 或组织学图像。

Cell bin、bin20、bin50、ROI 甚至任意形状的组织区域，都可以看成对原始空间表达张量的不同聚合方式：

$$
M_{r,g}=\sum_{(x,y)\in R_r}E(x,y,g)
$$

也就是说，表达矩阵是空间原始数据的派生视图，而不是原始数据本身。

对于你之前开展的高分辨率空间组学分析，这一点尤其重要，因为不同的细胞分割方案、空间区域定义和聚合尺度，都不应该要求重新组织或复制整套原始表达数据。

### 2. 现有格式能否满足这个需求？

我查阅了几种主流的空间组学数据格式。实际上，部分设计思想已经存在，但仍然有优化空间。

| 格式 | 核心存储结构 | 单基因读取 | 空间局部读取 |
| --- | --- | --- | --- |
| H5AD | CSR / CSC sparse matrix | 取决于矩阵方向 | 取决于 spot 排序 |
| Stereo-seq GEF | Gene-indexed sparse records | 高效 | 取决于空间索引 |
| Visium HD Feature Slice H5 | 每个基因的稀疏二维平面 | 高效 | 取决于数据布局 |
| SpatialData | Zarr + Parquet + AnnData | 取决于底层布局 | 支持空间查询 |
| TileDB | Sparse N-dimensional array | 支持 | 支持 |
| 拟设计格式 | Gene × Spatial Tile | 设计目标：高效 | 设计目标：高效 |

其中，最值得参考的是以下三个格式。

Stereo-seq GEF

GEF 已经采用了 gene-first 的存储设计，通过每个基因的 offset 和 count 直接定位对应的空间表达记录。因此，提取单个基因并不需要读取整个表达矩阵。

SAW User Manual V8.2

Visium HD Feature Slice H5

10x Genomics 的设计与你的想法非常接近。每个基因具有独立的稀疏二维表达平面，由 `row`、`col`、`data` 三个数组组成，支持原始 2 μm 分辨率的读取和任意尺度的 binning。

Official 10x Genomics Support

SpatialData

SpatialData 已经实现了多模态元素的独立组织、坐标变换、空间查询和 lazy loading。但它主要是一个通用的数据模型，并没有强制规定针对超高分辨率基因表达的最优物理索引结构。

Nature

+1

因此，如果要开发一个新格式，我认为不能仅仅做到 gene-indexed storage 或 lazy loading，因为这些已经存在。

真正值得解决的是：

如何同时优化 gene-wise access、spatial-wise access 和 multi-resolution access，并且尽可能减少存储冗余和 I/O amplification？

### 3. 核心设计：Gene × Spatial Tile 双维索引

假设原始组织切片大小为 1 cm × 1 cm，捕获点间距为 0.5 μm，例如 Stereo-seq。

那么：

$$
N_{\mathrm{spots}}=20,000^2=4\times10^8
$$

如果有 30,000 个基因，即使采用 uint8 存储，稠密张量也需要 12 TB。因此必须使用稀疏存储。

但是，仅仅采用稀疏存储还不够，因为我们有两类截然不同的查询需求。

Gene-wise query

例如提取全切片的 EPCAM 表达。

Spatial-wise query

例如提取某个 ROI 的完整转录组。

GEF 的主要存储方向偏向左侧，而传统 CSR spot × gene matrix 偏向右侧的 spot-wise 查询（前提是 spot 具有合适的空间排序）。

我建议引入 Spatial Tile 作为独立的数据组织单元。

#### 3.1 Spatial tiling

将整张组织切片划分为固定大小的 tile，例如 256 × 256 个原始捕获位置。

空间查询只读取与 ROI 相交的 tile，再进行精确的坐标过滤。完全不相交的 tile 无须解压。

每个原始捕获点可以表示为：

$$
\begin{aligned}
t_x&=\lfloor x/T\rfloor\\
t_y&=\lfloor y/T\rfloor\\
l_x&=x\bmod T\\
l_y&=y\bmod T
\end{aligned}
$$

其中 $T=256$。

这样，对于规则网格，只需要一个 `uint16` 就能够记录 tile 内部的任意位置：

$$
p_{\mathrm{local}}=256l_y+l_x
$$

相比为每条记录保存两个 uint32 全局坐标，可以显著减少坐标存储开销。

不同技术的 tile 尺寸可以根据物理分辨率及数据密度调整。

#### Tile 大小计算

假设规则网格和 10 × 10 mm 捕获区域

捕获点中心间距

0.5 μm — Stereo-seq 示例

2 μm — Visium HD

3.5 μm — BMK-S3000 示例

Tile 边长（原始网格单位）

Tile 物理边长

## 128 μm

每个 tile 的潜在位置

## 65,536

全切片 tile 数量

### 6,241

局部坐标编码所需位数

### 16 bits

#### 3.2 Gene × Tile 数据块

逻辑上，每个数据块保存某个基因在某个 tile 内的所有非零表达。

例如：

| Gene ID | Tile ID | Local position | UMI count |
| --- | --- | --- | --- |
| 105 | 32 | 1002 | 1 |
| 105 | 32 | 1009 | 2 |
| 105 | 32 | 2048 | 1 |
| 105 | 33 | 1036 | 1 |
| 106 | 32 | 3016 | 3 |

在实际二进制存储中，Gene ID 和 Tile ID 不需要在每条记录中重复出现，而只需要记录在数据块的索引中。

对于高分辨率数据，如果绝大多数非零表达计数都小于 256，那么可以使用：

| 字段 | 数据类型 | 字节数 |
| --- | --- | --- |
| Local position | uint16 | 2 |
| UMI count | uint8 | 1 |
| 合计 |  | 3 |

超过 uint8 上限的数据块可以自动升级至 uint16 或 uint32，避免 count 截断。

因此，假设有 $10^9$ 条非零表达记录，基础 payload 在压缩之前理论上约为 3 GB（不含索引、元数据、溢出类型升级及其他开销）。

#### 3.3 双向索引

建立两个索引，但不一定需要保存两套表达数据。

两个索引共享同一套原始表达 payload，分别支持从基因方向和空间方向进行检索。

这样就可以同时支持：

python

```
# 单基因，全切片
data.query(genes=["EPCAM"])

# 所有基因，局部区域
data.query(bbox=(1000, 2000, 3000, 4000))

# 特定基因，局部区域
data.query(
    genes=["EPCAM", "KRT8", "VIM"],
    bbox=(1000, 2000, 3000, 4000)
)
```

需要注意的是，双索引不等于两个方向的物理 I/O 都是连续的。如果数据按照 gene-first 顺序排列，查询局部区域的所有基因可能依然需要大量随机读取。

因此，实际实现中，我建议：

将 gene × tile 作为逻辑索引单元，将多个小数据块打包成较大的独立压缩块，避免海量小块的压缩和索引开销。如果真实 benchmark 证明 ROI 查询仍然过慢，再考虑构建可选的 tile-first secondary layout。

### 4. Multi-resolution expression pyramid

我认为多分辨率存储对于交互式可视化非常重要，但需要区分数据分辨率和显示分辨率。

原始数据始终保存为 bin1。当用户观察整个组织切片时，屏幕本身无法呈现数亿个原始捕获位置，因此没有必要读取全部 bin1 数据。

可以借鉴数字病理切片和 OME-Zarr 的 image pyramid 设计，为基因表达构建稀疏的 expression pyramid。

示意：随着缩放级别变化，自动选择最合适的表达数据分辨率。

对于基因 $g$，第 $l$ 层的表达定义为：

$$
E^{(l)}(i,j,g)=
\sum_{a=0}^{2^l-1}
\sum_{b=0}^{2^l-1}
E^{(0)}(2^li+a,2^lj+b,g)
$$

所有层级保存的仍然是 count，而不是已经映射到 RGB 的图像。因此，用户仍然可以自由修改 colormap、表达量阈值及归一化方式。

不过，考虑到 bin1 数据非常稀疏，为所有基因预先生成完整的 pyramid 可能产生相当大的额外存储开销。

我的建议是采用 hybrid strategy：

- Bin1：永久保存，是唯一的权威原始数据。
- 全局 UMI density：预计算完整的 pyramid。
- 常用表达基因：预计算部分 pyramid 层级。
- 其他基因：按需聚合，并进行缓存。

这样既能获得多分辨率浏览的优势，又不会强制保存大量冗余数据。

### 5. Visualization：以基因表达为主体，而不是以组织学图像为主体

我比较认同你提出的这一点。

传统空间转录组可视化通常以组织学图像作为背景，在其上叠加细胞或 spot 的表达结果。

对于亚细胞级空间转录组，可以反过来：

把基因表达本身视为一种分子成像（molecular imaging），将组织学图像作为辅助信息。

下面是我设想的交互模式。可以调整不同图层的可见性与透明度。

#### Molecular expression viewer

模拟数据

Expression layers

EPCAM

VIM

Morphology layers

ssDNA / nuclear staining

Opacity

40%

Cell segmentation boundaries

这个 viewer 的关键是所有图层共享同一个世界坐标系统，但各自拥有独立的存储结构、分辨率和渲染参数。

| Layer | 数据结构 | 渲染方式 |
| --- | --- | --- |
| Single-gene expression | Sparse spatial records | Points / pixels |
| Multi-gene expression | Multiple sparse layers | Multicolor blending |
| Total UMI density | Multiscale raster | Heatmap |
| ssDNA / DAPI | OME-Zarr / OME-TIFF | Grayscale image |
| H&E | Multiscale RGB image | Raster |
| Cell segmentation | Polygon / label image | Boundary / mask |
| Cell type | Spatial annotation | Colored polygons |
| ROI | Polygon | Vector overlay |

Vitessce 和 TissUUmaps 已经具备类似的多图层渲染能力，并使用 WebGL 等技术支持高性能空间可视化。因此前端没有必要完全从零开发，真正需要重点优化的是后端表达数据的按需读取。

Nature

+1

### 6. 建议的 on-disk 文件结构

暂且将这个格式命名为 Spatial Expression Format（SEF），仅作为工作名称。

第一版可以采用 HDF5 作为底层容器，而不是立即开发完全自定义的二进制文件格式。

sample.sef.h5

metadata/

样本信息、坐标系统、格式版本

platform

coordinate_transform

spot_geometry

capture_mask

features/

基因字典

gene_id

gene_name

total_counts

expression/

原始表达数据

blocks

payload

gene_index

tile_index

pyramid/

可选的多分辨率数据

total_umi

gene_expression

images/

图像或外部图像引用

ssDNA

H&E

annotations/

独立的空间注释

cell_segmentation

cell_type

regions

derived/

可选的派生表达矩阵

cellbin

bin20

bin50

其中，`capture_mask` 也非常重要，因为必须在数据层区分：

- 该位置具有有效捕获点，但没有检测到表达；
- 该位置没有有效捕获点；
- 该位置位于组织外部。

此外，对于不规则排列的 beads 或真正的单分子坐标数据，可以另外定义 irregular point mode，保存显式坐标，而不是强制使用规则网格编码。

### 7. API 应该以查询为核心

我希望这个格式在 Python 中的使用方式，不是 `read_sef()` 之后返回一个巨大的内存对象，而是返回一个轻量级 file handle。

python

```
import sef

s = sef.open("sample.sef.h5")
```

打开文件时仅加载必要的 metadata 和索引信息。

python

```
# Query 1: 获取单基因原始表达
points = s.gene("EPCAM")

# Query 2: 获取局部区域的多基因表达
points = s.query(
    genes=["EPCAM", "VIM"],
    bbox=(1000, 1000, 2000, 2000)
)

# Query 3: 获取局部区域的完整表达矩阵
adata = s.query(
    bbox=(1000, 1000, 2000, 2000)
).to_anndata()

# Query 4: 动态 binning
matrix = s.bin(size=20).to_sparse()

# Query 5: 根据细胞分割聚合
adata = s.aggregate(
    regions="cell_segmentation"
).to_anndata()

# Query 6: 按图层进行可视化
s.view(
    genes=["EPCAM", "VIM"],
    resolution="native",
    image="ssDNA",
    image_opacity=0.2
)
```

上述 API 是设计草案，尚未实现。其中大规模查询还应该支持 iterator 或 streaming output，避免查询结果本身造成内存溢出。

### 8. 如何判断这个项目是否具有方法学创新性？

仅仅发布一种新文件格式是不够的。需要证明它在现有格式难以同时优化的几个维度上具有优势。

我建议将 GEF、H5AD-CSR、H5AD-CSC、Feature Slice H5、SpatialData 和 TileDB 作为候选 benchmark 对象。TileDB 本身已经支持稀疏多维数组和空间查询，因此尤其值得比较。

TileDB-SOMA-Py documentation

+1

| Benchmark task | 测试目的 |
| --- | --- |
| 打开 1–50 GB 文件 | 初始化时间与内存开销 |
| 提取单个基因 | Gene-wise access |
| 提取 100 个基因 | Batch access |
| 提取 1% 面积内所有基因 | Spatial-wise access |
| 提取 ROI 中的指定基因 | Joint access |
| 随机访问单个 spot | Fine-grained access |
| Bin1 → Bin50 | Dynamic aggregation |
| 连续缩放和平移 | Interactive rendering |
| 磁盘占用 | Storage efficiency |

每个任务都应记录 wall-clock time、peak RSS、实际读取字节数、解压数据量，并区分 cold cache 和 warm cache。

尤其值得关注的是：

$$
\text{I/O amplification}
=
\frac{\text{Bytes read from storage}}
{\text{Logical bytes of requested records}}
$$

相比单纯比较读取速度，这个指标更直接地反映了底层文件格式的设计质量。

### 9. 开发路线

Phase I — Storage engine

Gene × Tile indexing、稀疏编码、独立压缩块、GEF / GEM / H5AD 转换器。

Phase II — Query engine

Gene query、ROI query、polygon query、dynamic binning、streaming aggregation。

Phase III — Visualization engine

Multi-resolution rendering、WebGL、ssDNA 图层、多基因叠加以及交互式 ROI selection。

Phase IV — Benchmark and interoperability

多平台数据测试、存储效率、查询性能、SpatialData 与 AnnData 接口。

目前，256 × 256 tile、HDF5 容器和双向索引都是我提出的初始设计选择，并非经过 benchmark 验证后的最优方案。尤其需要验证 gene × tile 粒度所产生的索引开销和随机 I/O 问题。

### 10. 我认为这个项目最有价值的定位

我不建议将其定位成另一个 AnnData，也不建议试图替代 SpatialData。

我更倾向于将其定位成一个专门服务于高分辨率空间转录组的 on-disk spatial expression engine。

就像 FASTA 与 faidx、BAM 与 BAI、BigWig 与基因组浏览器之间的关系一样，高分辨率空间转录组也需要一个能够高效支持局部随机访问和交互式浏览的底层格式。

甚至可以把 BigWig 的二维空间推广作为这个项目的核心设计思想：

| BigWig | 拟开发格式 |
| --- | --- |
| Genomic coordinate | Spatial coordinate |
| 1D signal track | 2D gene expression track |
| Genomic interval query | Spatial ROI query |
| Zoom levels | Spatial resolution pyramid |
| Genome browser | Spatial transcriptome browser |
| Multiple tracks | Multiple gene expression layers |

这样，cell segmentation 和 binning 就不再是开始分析之前必须完成的步骤，而变成了可以随时执行的空间查询与聚合操作。

我认为这是比单纯提高数据压缩率更有价值的方向：从 matrix-centric spatial transcriptomics 转向 coordinate-centric spatial transcriptomics。

---

# 用户

我的定位不是一种新格式，新格式只是协议，我是为了实现一个GUI程序，能够让实验学家实时可视化数据，获得数据洞见：例如，细胞分割做得好不好，是不是有一些小细胞，例如T细胞的marker因为错误的细胞分割被assign到不同的细胞中了。所以没有鉴定出T细胞

# ChatGPT

明白了。这样一来，整个项目的定位应该发生根本性的变化。

你要开发的不是一种空间转录组数据格式，而是一个面向实验生物学家的高分辨率空间转录组数据探索与诊断平台（Spatial Transcriptomics Explorer）。 On-disk format 只是支撑实时交互的底层数据协议。

我认为你举的 T 细胞例子非常关键，因为它揭示了当前空间转录组分析范式的一个问题：

我们通常在完成细胞分割之后才开始探索生物学，而细胞分割本身可能已经改变甚至抹去了部分生物学信息。

目前常见的分析流程是：

原始 bin1 / spot-level expression

Cell segmentation

空间分子信息被归属到细胞

Cell × Gene matrix

Clustering & cell type annotation

Biological interpretation

一旦细胞分割出现错误，后续的 clustering、cell type annotation、细胞比例估计和 cell-cell communication analysis 都可能受到影响。

而你的 GUI 应当允许实验学家随时绕过这些中间步骤，直接回到原始空间分子证据。

### 1. 核心理念：Segmentation-independent exploration

我建议将 segmentation-independent exploration（不依赖细胞分割的数据探索） 作为这个软件最重要的设计原则。

但这并不意味着不使用细胞分割，而是将数据划分为三个证据层级：

| 层级 | 数据 | 属性 |
| --- | --- | --- |
| Primary observations | Bin1 expression、ssDNA、DAPI | 实验观测 |
| Computational inference | Cell segmentation、transcript assignment | 计算推断 |
| Biological interpretation | Cell type、cell state、spatial domain | 生物学解释 |

这三个层级在 GUI 中应该能够独立显示、相互验证，而不是被不可逆地整合成一张 cell-level expression map。

这也有明确的文献依据。2025 年 Nature Methods 发表的 Proseg 研究发现，细胞分割可以显著改变推断出的细胞类型组成，低转录本丰度的免疫细胞尤其容易受到邻近高转录本丰度细胞的影响。2026 年发表的空间转录组分割 benchmark 也系统性地评估了分割对细胞组成、表达纯度和细胞间通讯的影响。

PubMed Central (PMC)

+2

因此，你的 T 细胞例子并不是一个边缘性的应用场景，而是非常适合成为软件的第一个核心 use case。

### 2. 一个典型的探索过程：寻找被细胞分割掩盖的 T 细胞

假设实验学家在一张肿瘤组织切片中没有鉴定出足够的 T 细胞，但根据组织形态和既往知识，他怀疑存在未被正确识别的 T 细胞。

他不需要修改分析代码，也不需要重新运行整个 pipeline，只需要在 GUI 中输入：

`CD3D, CD3E, TRAC, CD247`

然后观察这些基因在原始捕获坐标上的空间分布。

#### Segmentation inspector

交互式模拟

CD3D

CD3E

TRAC

CD247

Nuclear staining

Opacity

45%

Cell type annotation overlay

模拟场景：中心小细胞未被原始分割识别，T 细胞 marker 被分配给周围细胞。切换「隐藏分割」与「候选修正」可以观察这一现象。实际数据中，marker 共定位并不足以单独证明细胞身份。

原始分割可能产生如下的表达矩阵（虚拟数据）：

| Cell ID | CD3D | CD3E | TRAC | CD247 | Total UMI |
| --- | --- | --- | --- | --- | --- |
| Cell 101 | 3 | 1 | 0 | 1 | 1,253 |
| Cell 102 | 1 | 3 | 2 | 0 | 1,842 |
| Cell 103 | 2 | 1 | 2 | 1 | 986 |
| Cell 104 | 2 | 2 | 2 | 2 | 2,176 |

没有任何一个细胞具有很强的 T 细胞转录特征。

然而，通过 GUI 直接观察原始空间位置，可能发现这些 marker 实际上都集中在同一个小细胞核附近。

重新定义该细胞区域后，可能得到：

| Cell ID | CD3D | CD3E | TRAC | CD247 | Total UMI |
| --- | --- | --- | --- | --- | --- |
| Candidate T cell | 8 | 7 | 6 | 4 | 156 |

这就是软件的核心价值：发现被数据处理过程掩盖的生物学信号，并允许实验学家追溯其原始证据。

### 3. 从被动可视化到主动数据探索

我认为软件应该具备以下六个核心功能。其中，前两个属于基础可视化，后四个才是真正能够帮助实验学家获得 biological insights 的功能。

01. Virtual in situ hybridization

输入任意基因，实时展示原始捕获位置的表达。支持多基因、多颜色、独立透明度和表达强度调整。

相当于在已有测序数据上进行虚拟 RNA-FISH。

02. Segmentation inspector

同时观察核染色、原始表达、细胞边界和 cell type。

支持隐藏分割、切换不同分割结果、检查细胞合并、过度分割及漏分割。

03. Marker-based cell search

输入一组 marker genes，在不依赖已有细胞注释的情况下，搜索全切片中符合特定分子特征的局部区域。

特别适合寻找罕见细胞、漏检细胞和特定细胞状态。

04. Interactive ROI profiling

鼠标圈选任意区域，立即获得该区域完整的表达谱、高表达基因及 marker enrichment。

支持比较两个区域的表达特征，并将选区导出用于正式的统计分析。

05. Interactive re-segmentation

手动绘制、合并、拆分细胞边界，立即查看新区域对应的转录组。

修改以独立版本保存，不改变原始数据。使实验学家可以快速验证分割假设。

06. Spatial QC maps

将未分配 UMI、marker contamination、细胞面积异常、分割不一致性等指标直接映射到组织空间。

让实验学家快速定位值得检查的区域，而不是逐个细胞检查。

### 4. 我尤其看好 Marker-based cell search

这个功能甚至可能改变实验学家寻找细胞的方式。

传统流程是：

Clustering → Cell type annotation → Finding cells

而你的软件可以提供一个反向流程：

Cell type hypothesis → Marker search → Finding spatial evidence → Defining candidate cells

例如，实验学家可以直接调用预设 marker panel：

| Target | Marker panel 示例 |
| --- | --- |
| T cell | CD3D, CD3E, TRAC, CD247 |
| B cell | CD79A, CD79B, MS4A1, CD19 |
| Plasma cell | MZB1, JCHAIN, SDC1 |
| Macrophage | LST1, TYROBP, C1QA, CD68 |
| Endothelial cell | PECAM1, VWF, CLDN5 |
| Proliferating cell | MKI67, TOP2A, UBE2C |

软件可以对原始表达做局部空间聚合：

$$
D_g(\mathbf r,h)
=
\sum_i c_{ig}
K_h(\mathbf r-\mathbf r_i)
$$

其中 $h$ 是搜索尺度，$D_g$ 是基因 $g$ 的局部表达密度。

再结合多个 marker 的局部富集程度，生成 cell-type candidate map。这里需要考虑局部测序深度、marker 特异性、细胞大小以及多个 marker 是否共同富集，而不是仅仅对 marker counts 求和。

#### Marker-based spatial search

模拟数据：搜索局部共定位的 T 细胞 marker

搜索半径

8 μm

最少共定位 marker 数

3 / 4

Candidate regions

## 4

这是交互逻辑示意，并非实际检测算法。真实实现中，改变搜索半径也会改变局部表达统计量与候选区域数量。

进一步，还可以将这些候选区域与现有 cell type annotation 进行比较，自动生成一个 potentially missed cells 列表。

这比让实验学家在整张切片上漫无目的地寻找分割错误更有价值。

### 5. 现有软件与你的定位有什么区别？

我查阅了目前比较相关的 GUI 软件，需要注意的是，市场上并非没有类似功能。

| 软件 | 主要定位 |
| --- | --- |
| Xenium Explorer | 亚细胞级转录本浏览、分割检查、ROI 分析 |
| Loupe Browser | 10x 数据探索、表达可视化、聚类和细胞注释 |
| StereoMap | Stereo-seq 图像处理、配准及空间表达探索 |
| TissUUmaps | 大规模空间点数据与组织图像可视化 |
| napari / BellaVista | 多图层科学图像与空间转录组交互浏览 |
| 你的软件 | 原始空间表达探索、计算结果审查、候选生物学发现 |

实际上，Xenium Explorer 已经明确支持原始转录本定位及细胞分割检查；Loupe Browser 9.0 也支持 Visium HD 的细胞分割数据；StereoMap v4 支持 GEF 数据和多分辨率图像。

Official 10x Genomics Support

+4

因此，单纯实现 bin1 visualization 和多图层叠加，并不足以构成很强的软件差异化。

我建议重点强调以下组合，而不是假设其他软件完全不具有这些功能：

- Platform-independent：面向不同高分辨率测序平台；
- Segmentation-independent：能够绕过已有 cell-level 分析；
- On-demand computation：交互式计算任意区域的表达谱；
- Hypothesis-driven discovery：通过 marker 主动搜索候选细胞；
- Human-in-the-loop：实验学家能够检查、验证和修正计算结果。

### 6. 重新定义软件架构

按照这个定位，底层格式的优先级应该服务于具体的 GUI 操作。

性能目标也不应该单纯是压缩率和磁盘读取速度，而应该是用户实际感受到的交互延迟。

| GUI 操作 | 建议性能目标 |
| --- | --- |
| 打开大型数据集 | 2 秒以内 |
| 切换基因，首次显示 | 500 ms 以内 |
| 切换图层 | 50 ms 以内 |
| 平移和缩放 | 30–60 FPS |
| 小型 ROI 表达统计 | 1 秒以内 |
| 局部修改分割并重新聚合 | 1 秒以内 |

这些是初始工程目标，而不是实测性能，需要根据数据规模、硬件和查询复杂度进一步调整。

### 7. 第一版 MVP 应该做什么？

我不建议一开始就做完整的空间组学分析平台，也不建议首先开发新的分割算法。

第一版只需要实现：

MVP feature checklist

0/7

原始 bin1 / spot-level 数据的 indexed on-disk storage

任意基因的实时搜索和原始分辨率显示

多基因独立颜色图层

ssDNA / DAPI 图层及透明度调整

Cell segmentation 和 cell type 图层

鼠标圈选区域并实时获取表达谱

两种 segmentation 结果的同步比较

在这些功能稳定之后，再加入 marker-based cell search、局部重分割、自动异常检测等功能。

至于开发语言和 GUI 框架，可以在明确 MVP 之后再选择。目前没有必要为了定义一种通用文件格式而过早增加开发复杂度。

### 8. 项目的科学定位

如果未来你希望将这个软件发表为一篇 Application Note，我认为可以考虑这样的标题：

Beyond Cell Segmentation: Interactive Exploration of High-Resolution Spatial Transcriptomics

或者偏软件工具型的标题：

[Software Name]: a segmentation-independent explorer for high-resolution spatial transcriptomics

文章最重要的结果不应该只是展示软件能够多快地读取数据，而应该展示实验学家使用软件发现了什么，例如：

- 识别常规分析漏掉的免疫细胞；
- 揭示错误分割造成的虚假 marker 共表达；
- 发现被 cell-level aggregation 掩盖的亚细胞表达模式；
- 揭示对细胞形态、分割参数或聚合尺度敏感的生物学结论。

当然，这些案例需要独立的组织形态学、免疫染色或其他证据支持，不能把 GUI 中观察到的共定位直接视为 ground truth。

我现在更倾向于将这个软件类比为 空间转录组领域的 IGV，而不是另一个 Seurat。

基因组学家会使用 IGV 回到 reads 层面，检查 variant calling 的可靠性；同样，空间转录组实验学家也应该能够回到原始空间表达层面，检查 cell segmentation、cell annotation 和其他计算结果的可靠性。

它不仅是一个展示分析结果的 visualization tool，更应该是实验学家审查计算结果、验证生物学假设和获得新发现的科学工作台。

---

# 用户

platform independent我认为是最重要的，不然我们总要为不同平台的数据不断配置新的软件，第二，我认为能以platform independent的方式做细胞分割，生成新的细胞分割矩阵也是很重要的

# ChatGPT

我认同，而且这两个需求结合起来之后，软件的定位就更加明确了。它不应该只是一个 Spatial Transcriptomics Viewer，而应该是一个 Platform-independent Spatial Transcriptomics Workbench。

我认为它应该有三个核心支柱，优先级从高到低分别是：

| 核心支柱 | 解决的问题 |
| --- | --- |
| Platform independence | 不再为不同测序平台配置不同的软件和分析环境 |
| Segmentation independence | 不依赖厂商提供的细胞分割结果，能够自主定义和重新构建细胞 |
| Interactive exploration | 实验学家直接观察原始表达证据，获得生物学洞见 |

其中，Platform independence 是整个软件的基础，而细胞分割是连接原始数据探索与下游生物学分析的关键功能。

### 1. Platform independence 应该深入数据层，而不是停留在文件导入层

我不建议针对 Stereo-seq、BMK-S3000、Visium HD 分别开发不同的可视化和细胞分割模块。

平台之间的差异应该尽可能在数据导入阶段解决。

只有 Adapter 层需要了解测序平台。可视化、细胞分割和表达聚合模块只与统一的数据模型交互。

这样，未来出现一种新的高分辨率空间转录组技术时，只需要增加一个 adapter，而不需要重新开发 GUI、细胞分割流程或者下游分析接口。

甚至可以让新技术的开发者自行编写 adapter，接入这个软件。

### 2. 统一数据模型：平台无关不等于忽略平台差异

我建议统一五类基础数据对象。

| Data object | 内容 | 是否必须 |
| --- | --- | --- |
| Expression | 原始空间表达记录 | 必须 |
| Geometry | 捕获单元坐标、尺寸和形状 | 必须 |
| Image | ssDNA、DAPI、H&E、膜染色 | 可选 |
| Segmentation | 核边界、细胞边界、分子归属 | 可选 |
| Annotation | Cell type、cluster、ROI 等 | 可选 |

这与 SpatialData 的基本设计理念高度一致。SpatialData 已经定义了 Images、Labels、Points、Shapes 和 Tables 五类数据元素，并通过统一坐标系统实现跨模态空间查询及聚合。

Nature

+1

因此，我们没有必要重新发明空间组学的全部数据规范。可以兼容 SpatialData 的逻辑数据模型，同时开发针对 GUI 实时交互优化的物理存储协议。

#### 2.1 Expression 的最小抽象

对于原始空间表达，可以统一抽象为：

$$
E=\{(u_i,g_i,c_i)\}_{i=1}^{N}
$$

其中：

- $u_i$：原始空间观测单元 ID；
- $g_i$：Gene ID；
- $c_i$：表达计数。

每个观测单元都有对应的空间几何信息。

| Platform | 原始观测单元 | 空间几何 |
| --- | --- | --- |
| Stereo-seq | Bin1 / DNB | 规则阵列捕获点 |
| BMK-S3000 | Bead / spot | 捕获点及其有效面积 |
| Visium HD | 2 μm bin | 正方形 |
| Slide-seq | Bead | 不规则排列的捕获点 |
| Xenium | Detected transcript | 单分子定位点 |
| MERFISH | Detected transcript | 单分子定位点 |

Regular spots

Stereo-seq

Spatial bins

Visium HD

Molecular points

Xenium / MERFISH

它们可以共享同一套查询和可视化接口，但是必须保留观测单元的物理属性。

例如，Visium HD 的一个 2 μm bin 内检测到三个 UMI，并不意味着我们知道这三个分子的精确空间位置。因此不能在底层数据中把它们简单地等同于 Xenium 的三个单分子坐标。

这一点对细胞边界附近的表达归属尤其重要。

### 3. 将细胞分割拆解为三个独立计算任务

我认为目前很多软件将 cell segmentation 和 expression aggregation 耦合得过于紧密。

实际上，生成一个 cell × gene matrix 包含三个可以独立设计的计算任务：

##### Task A — Cell boundary inference

根据图像和/或表达信息推断细胞边界。

##### Task B — Expression assignment

建立原始表达观测单元与细胞之间的归属关系。

##### Task C — Expression aggregation

根据 assignment 生成新的 cell × gene matrix。

这三个任务解耦以后，可以自由组合不同的 segmentation algorithms 和 assignment strategies，而不需要为每个平台重新实现完整流程。

#### 数学上，细胞分割矩阵是什么？

设原始捕获单元的表达矩阵为：

$$
X\in\mathbb N^{N_{\mathrm{spots}}\times N_{\mathrm{genes}}}
$$

定义一个 cell assignment matrix：

$$
A\in\{0,1\}^{N_{\mathrm{cells}}\times N_{\mathrm{spots}}}
$$

其中：

$$
A_{ci}=
\begin{cases}
1,&\text{spot }i\text{ belongs to cell }c\\
0,&\text{otherwise}
\end{cases}
$$

那么最终的细胞表达矩阵就是：

$$
\boxed{Y=AX}
$$

这意味着对于基于捕获阵列的数据：

- 原始表达 $X$ 始终不变；
- 不同的细胞分割产生不同的 $A$；
- 不同的 assignment 生成不同的 $Y$。

例如：

$$
\begin{aligned}
Y_{\mathrm{vendor}}&=A_{\mathrm{vendor}}X\\
Y_{\mathrm{Cellpose}}&=A_{\mathrm{Cellpose}}X\\
Y_{\mathrm{custom}}&=A_{\mathrm{custom}}X
\end{aligned}
$$

软件只需要一个通用的 aggregation engine。

实际计算中，不需要构建完整的 $X$ 和 $A$ 到内存中。对于 hard assignment，一个 `spot_id → cell_id` 映射就足够，可以逐个空间 tile 读取表达数据并累加。

还可以进一步支持 soft assignment，即 $A_{ci}\in[0,1]$，用于处理跨越多个细胞边界的捕获单元。不过这种方式产生的是估计表达量而非原始整数 counts，应该作为独立输出。

对于 Xenium 等单分子技术，则应该使用 molecule-level assignment，而不是强制先进行 binning。

### 4. 将细胞分割设计成可插拔的计算引擎

我不建议第一版开发自己的深度学习分割模型。已经有相当丰富的算法可供选择。

| Algorithm | 输入 | 分割策略 |
| --- | --- | --- |
| Cellpose | 核染色或细胞形态图像 | Image-based |
| StarDist | 核染色图像 | Image-based |
| Watershed | 图像、种子点、距离图 | Image-based |
| Nuclear expansion | 核分割结果 | Geometric |
| Baysor | 分子坐标、基因及可选分割先验 | Expression-based |
| SCS | 图像 + 空间表达 | Multimodal |
| BIDCell | 图像 + 表达及生物学先验 | Multimodal |

2026 年 Nature Methods 的一项细胞分割 benchmark 已经比较了 11 种算法、5 种空间转录组技术和 15 个数据集。与此同时，STCS 等方法也开始专门解决测序型空间转录组的平台无关细胞重建问题。

Nature

+1

因此，你的软件的重点可以是统一这些算法的调用、参数配置、结果审查和表达矩阵生成过程，而不是与这些算法竞争。

第一版内置 Cellpose、核扩张和手动编辑三种方法就已经具有相当大的实用价值。之后再接入 Baysor、SCS 等需要更复杂输入的算法。

需要注意，platform-independent 并不意味着所有算法都适用于所有平台。GUI 应当根据数据包含的图像类型、捕获分辨率和表达信息，自动判断哪些算法可用。

### 5. 我设想的 GUI 工作方式

整个软件可以围绕一个统一的 spatial canvas 展开，而不是让用户进入多个完全不同的分析界面。

Spatial Transcriptomics Workbench

GUI 概念原型

sample_01Native resolutionRegistered coordinates · μm

Vendor segmentation

New segmentation

Layers

Gene expression

CD3D

TRAC

EPCAM

ssDNA / DAPI

Cell boundaries

Compare segmentation

Segmentation

Preview diameter

6 μm

Cell expansion

1.5 μm

预期输出

cell_boundaries

spot_assignment

cell_matrix.h5ad

以上为使用模拟数据构建的交互界面概念，参数调整仅展示几何预览，并未实际运行 Cellpose 或 StarDist。

我认为实际工作流应该是：

1. 导入任意平台的原始空间转录组数据及图像。
2. 浏览基因表达，判断原始数据的空间特征。
3. 选择一个具有代表性的 ROI。
4. 在 ROI 内运行不同的分割算法或调整参数。
5. 比较细胞边界、原始表达及局部细胞表达谱。
6. 确定参数后运行全切片分割。
7. 生成并导出新的 cell × gene matrix。
8. 将下游 cell type annotation 重新导入 GUI 进行审查。

特别是第 3–5 步，我认为 ROI-based segmentation preview 应该成为核心功能。

不应该让用户每次调整 Cellpose diameter 或细胞核扩张距离，都必须重新运行整个组织切片。

### 6. Segmentation 应当具有版本管理

这是我认为容易被忽视、但非常重要的功能。

一个样本可以同时包含多个分割版本，而不是只有唯一的 segmentation result。

Sample

Immutable raw data

Segmentation 01 — Vendor

Imported original result

42,183 cells

Segmentation 02 — Cellpose

Nucleus diameter = 10 μm · Expansion = 2 μm

48,956 cells

Segmentation 03 — Cellpose + manual correction

Derived from Segmentation 02

49,012 cells

示例版本记录，细胞数量为虚拟数据。

每个 segmentation version 应独立保存算法名称及版本、模型权重、输入图层、坐标变换、参数、细胞边界、assignment、人工修改历史和派生表达矩阵。

这样可以进一步支持 segmentation sensitivity analysis：

| 指标 | Vendor | Cellpose | Custom |
| --- | --- | --- | --- |
| Detected cells | 42,183 | 48,956 | 49,012 |
| Assigned UMI fraction | 87.2% | 89.1% | 90.3% |
| Median cell area | 124 μm² | 98 μm² | 97 μm² |
| T cell fraction | 1.2% | 3.8% | 4.1% |
| B cell fraction | 0.8% | 1.4% | 1.5% |

以上均为模拟数据，仅用于说明功能。

实际上，实验学家真正关心的问题可能是：

我的生物学结论在多大程度上依赖于我所选择的细胞分割方案？

如果软件能直接回答这个问题，它就不仅是一个可视化工具，还成为一个空间组学数据质量审查工具。

当然，识别出更多 T 细胞或分配更多 UMI 并不一定意味着分割更加准确，仍然需要结合形态学证据、marker purity、独立验证以及避免 marker 驱动分割所带来的循环论证。

### 7. On-disk protocol 应该重新设计

基于现在明确的产品定位，我会适当弱化上一轮提出的自定义存储格式，将数据分成三个部分：

sample.project/

raw/

只读，不随分析过程改变

expression.h5 geometry features metadata.json

images/

多分辨率图像与空间配准

ssDNA.ome.zarr transforms.json

segmentations/

vendor/ cellpose_v1/ cellpose_v2/ manual_corrected/

annotations/

Cell types、clusters、ROI

cache/

可重新生成的索引及多分辨率缓存

project.json

我倾向于使用 project directory 而不是强制将全部数据塞进一个文件。因为用户会不断产生新的分割结果和注释，而原始表达数据没有必要被反复改写或复制。

原始表达数据仍然需要高效的 gene × spatial index，但这个设计应该被隐藏在软件内部，不需要让实验学家感知。

### 8. 第一版的开发优先级

根据你的新定位，我会重新排列 MVP 的开发顺序。

Development roadmap

0/10

P0 — Core functionality

Universal data importStereo-seq、BMK-S3000、Visium HD

Unified spatial data model坐标、几何、原始表达、图像

Native-resolution visualization多基因、多图层、快速缩放

Cell segmentation engineCellpose、核扩张、分割导入

Cell expression reconstructionAssignment 与 cell × gene matrix 导出

P1 — Interactive workbench

ROI segmentation preview局部参数优化与实时结果审查

Segmentation comparison多个分割版本同步比较

Interactive cell editing手动增加、删除、拆分及合并细胞

P2 — Advanced capabilities

Marker-based cell discovery自动寻找候选漏检细胞

Advanced segmentation pluginsBaysor、SCS 等

我建议第一版暂时聚焦 sequencing-based high-resolution spatial transcriptomics，即 Stereo-seq、BMK-S3000 和 Visium HD。架构上兼容 Xenium 等 imaging-based 技术，但暂不要求第一版全部实现。

这是为了控制开发范围，并不是放弃 platform independence。

### 9. 最终的产品定位

我现在认为这个软件最合适的类比不只是 IGV，而是三个成熟软件的组合：

| 软件 | 值得借鉴的设计 |
| --- | --- |
| IGV | 平台无关的原始数据审查、索引与随机访问 |
| Fiji / ImageJ | 通用图像处理、细胞分割、插件体系 |
| QuPath | 组织级浏览、细胞检测、人工修正及定量分析 |

你的软件则将这三种能力统一到高分辨率空间转录组领域。

可以用一句话定义：

A platform-independent workbench for interactive exploration, cell segmentation, and single-cell transcriptome reconstruction from high-resolution spatial transcriptomics data.

我甚至认为，未来文章的 Figure 1 就应该展示：来自三个不同测序平台的数据，在同一个 GUI 中使用相同的交互流程完成原始表达浏览、细胞分割和 cell-level expression matrix reconstruction。

输入平台可以改变，实验学家的操作方式不需要改变。

这才是整个项目最根本的价值，而高效的 on-disk protocol、统一坐标系统、实时渲染和通用分割引擎，都是为这一目标服务的技术基础。

---

# 用户

# Selected text: ## Selection 1 9. 最终的产品定位 我现在认为这个软件最合适的类比不只是 IGV，而是三个成熟软件的组合： 软件 值得借鉴的设计 IGV 平台无关的原始数据审查、索引与随机访问 Fiji / ImageJ 通用图像处理、细胞分割、插件体系 QuPath 组织级浏览、细胞检测、人工修正及定量分析 你的软件则将这三种能力统一到高分辨率空间转录组领域。 ## My request: 话说现在的确没有这样的工具对吗

# ChatGPT

思考了 28s

严格来说，不能说现在没有这样的工具。 我重新检索了截至 2026 年 12 月的相关软件，发现已经有几个相当接近你的设想，其中一些是 2026 年出现的新工具。

但现有软件仍然存在明显的功能分化：有些擅长跨平台可视化，有些擅长跨平台细胞分割，有些具备完整 GUI，但主要面向特定测序平台。

目前我尚未确认有一个成熟的、面向实验生物学家的独立 GUI 软件，能够完整实现你提出的所有功能。

尤其值得关注的不是 Loupe Browser 或 StereoMap，而是下面几个开源或学术界开发的项目。

### 1. 最值得关注的竞争工具

#### ① Sopa + sopa-companion + napari-spatialdata

技术路线最接近你的设想

Sopa 在 2024 年发表于 Nature Methods，定位本身就是 technology-invariant spatial omics analysis。

目前已经支持：

- 跨平台数据处理，包括 Visium HD、Xenium、MERSCOPE 和 CosMx；
- Cellpose、Baysor、StarDist 等分割算法；
- 细胞分割后的表达归属与矩阵重建；
- 基于 SpatialData 的统一数据模型；
- 大规模数据的低内存处理。

尤其值得注意的是，Sopa 的 Visium HD 教程已经实现了 2 μm 原始 bin 表达的 lazy loading，并在 napari 中同时显示原始基因表达和细胞分割边界。

PubMed Central (PMC)

+1

更重要的是，它最近还出现了一个名为 sopa-companion 的第三方 GUI 项目，支持实时观察 Proseg 分割过程、调整参数、选择 ROI、比较分割结果，以及将新的细胞边界和表达矩阵保存回 SpatialData。

不过，该项目目前仍处于 beta 阶段，主要从 Python notebook 启动，并非面向普通实验学家的完整独立应用。

GitHub

与你的区别： 目前更像是由多个 Python 工具组成的生态系统。是否能够在 Stereo-seq、BMK-S3000 等测序型平台上提供完整、低门槛的 GUI 工作流，仍需要进一步验证。

相关链接：[Sopa](https://prism-oncology.github.io/sopa/) · [sopa-companion](https://github.com/jackytamkc/sopa-companion)

#### ② CartoScope + CartLoader

可视化理念最接近你的设想

这是我认为你最应该亲自体验的软件之一。

CartoScope 已经明确将跨平台、高分辨率和不依赖细胞分割的数据探索作为核心定位。

支持的平台包括 Stereo-seq、Seq-Scope、Visium HD、Xenium、MERFISH、Pixel-seq 和 CosMx 等。

它已经实现：

- 原始空间基因表达浏览；
- 多基因及基因集合图层；
- 组织学图像叠加；
- Geospatial indexing；
- 任意 ROI 的表达提取及差异分析；
- 自定义细胞分割结果的导入；
- 基于 FICTURE 的 segmentation-free analysis。

它甚至采用了类似地理信息系统（GIS）的数据组织与交互方式。

Explore Spatial Omics Like Never Before

+2

与你的区别： 根据目前公开文档，其主要功能仍然是数据浏览、探索和分析已有分割结果。我没有发现它能够在 GUI 内直接重新运行通用细胞分割算法、交互式修改细胞边界并重新生成全切片 cell × gene matrix 的完整工作流。

相关链接：[CartoScope 在线应用](https://cartoscope.app/) · [CartLoader 文档](https://seqscope.github.io/cartloader/)

#### ③ MCseg

产品工作流最接近，但局限于 Visium HD

这是 2026 年新出现的项目，值得重点跟踪。

它已经实现一个本地运行的 no-code GUI，将以下任务串联起来：

ROI selection → Cell segmentation → Transcript assignment → QC → Clustering → Cell annotation → Export

它能够直接将 Visium HD 的 2 μm bin 表达分配给新分割的细胞，并生成稀疏的 cell × gene matrix。

GitHub

与你的区别： 目前主要针对 Visium HD 和 H&E 图像，并未体现广泛的 platform independence。

相关链接：[MCseg GitHub](https://github.com/ddmanyes/MCseg)

#### ④ MilliMap

MilliMap 是 2026 年出现的跨平台、code-free 桌面空间组学分析软件。

它支持 Visium HD、Xenium、MERSCOPE、CosMx 等数据，能够在 GUI 中完成基因表达探索、聚类、差异分析、ROI 分析以及结果导出。

但其公开展示的 Visium HD 分析案例主要基于 8 μm bin，整体定位更偏向下游数据分析，而不是原始捕获分辨率下的细胞重建。

MilliMap

+1

相关链接：[MilliMap](https://milliomics.com/millimap/docs/)

#### ⑤ platpy

platpy 是 2026 年发表的 Python 框架，其设计理念与你之前提出的 coordinate-centric 数据模型非常相似。

它以物理空间坐标（μm）为核心，将表达、图像、细胞和 ROI 组织为独立的 Channel，支持跨模态配准、空间聚合、细胞分割和 napari 交互。

目前主要支持 Visium HD 和 Xenium，整体仍然是一个 Python 分析框架。

PubMed Central (PMC)

相关链接：[platpy GitHub](https://github.com/maynardt/platpy)

### 2. 功能竞争矩阵

根据目前能够查阅到的公开文档，我会这样比较。

明确支持

部分支持或需额外工具

未确认

| Software | 跨平台 | 原始表达 | 重新分割 | 矩阵重建 | 独立 GUI |
| --- | --- | --- | --- | --- | --- |
| Loupe / Xenium Explorer |  |  |  |  |  |
| StereoMap |  |  |  |  |  |
| CartoScope |  |  |  |  |  |
| Sopa ecosystem |  |  |  |  |  |
| MCseg |  |  |  |  |  |
| MilliMap |  |  |  |  |  |
| platpy |  |  |  |  |  |
| QuPath + QuST |  |  |  |  |  |
| 你的软件设计目标 |  |  |  |  |  |

基于公开文档的定性评估，而非实际安装和性能测试。跨平台指支持多种空间组学采集技术，而不仅仅是支持不同操作系统；未确认不代表绝对不具备该功能。

QuPath 也已经有名为 QuST 的空间转录组扩展，于 2025 年发表，能够导入多种空间转录组数据并进行组织学分析，但尚未确认其具备通用的原始 bin-level 表达重建能力。

Nature

### 3. 真正的市场空白在哪里？

我认为目前存在的是一个产品整合层面的空白，而不是算法层面的空白。

竞争格局的概念示意。各软件的位置代表其主要设计重心，并非严格的功能集合关系。

事实上，你不需要发明：

- 新的细胞分割算法；
- 新的空间组学通用数据模型；
- 新的聚类或差异表达算法；
- 新的图像显示原理。

你真正需要解决的是，如何让实验学家在同一个软件中、以相同的方式处理来自不同技术平台的数据，并完成从原始空间表达探索到细胞重建的闭环。

### 4. 我建议重点建立的差异化优势

| 优先级 | 差异化方向 |
| --- | --- |
| P0 | 支持任意具有 `x, y, gene, count` 信息的原始数据，而不是只支持几个厂商格式 |
| P0 | 无需配置 Python、R、Conda 等分析环境的独立 GUI |
| P0 | 真正的 on-disk、低内存、原始分辨率表达浏览 |
| P0 | 通用细胞分割及 cell × gene matrix reconstruction |
| P1 | ROI 内快速试验分割参数 |
| P1 | 多个分割方案的交互式比较 |
| P1 | 修改细胞边界后局部重新计算表达谱 |
| P2 | 自动发现漏分割细胞及 marker contamination |

其中第一点尤其重要。不要仅仅将 platform independence 定义为支持 Stereo-seq、BMK-S3000 和 Visium HD 三种技术，而应该提供一个 Generic Importer。

只要用户能够提供空间坐标、基因表达、图像以及对应的坐标变换，即使是一种尚未商业化的自研空间转录组技术，也可以直接使用你的软件。

### 5. 这个项目还值得做吗？

值得，但已经不是一片没有竞争者的蓝海。

我会将三个项目作为开发前必须研究的对象：

| 竞争对象 | 需要研究的内容 |
| --- | --- |
| CartoScope | 高分辨率表达存储、索引和渲染 |
| Sopa + sopa-companion | 通用细胞分割、交互式参数调整和表达聚合 |
| MCseg | 面向实验学家的完整 no-code 工作流 |

目前这次调查基于论文、软件文档和公开仓库，尚未实际安装测试这些软件，也不能排除存在未检索到的商业软件或尚未发表的项目。因此，不建议现在就使用 the first platform-independent spatial transcriptomics workbench 这样的宣传表述。

不过，从科研软件的价值来看，已有组件能够实现某项功能，与实验学家能够方便地使用这项功能，是两件完全不同的事情。

IGV 的价值也不在于它发明了序列比对算法，而在于它让研究者能够方便地检查原始数据。

你的软件同样可以围绕这一理念展开：

Making high-resolution spatial transcriptomics accessible, inspectable, and editable across platforms.

这比再开发一个空间转录组可视化工具，或者再发表一个细胞分割算法，更符合你最初的产品定位。

---

# 用户

napari is too heavy，we do not want to build on this

# ChatGPT

我也不建议基于 napari 开发。它是一个优秀的通用科学图像浏览器，但对于你希望开发的独立科研软件，它未必是合适的技术基础。

我们的目标应该更接近 IGV：启动快、内存占用低、安装简单、按需读取数据、专注于特定领域的交互体验。

尤其不应该让实验学家为了浏览空间转录组数据而配置 Python、Conda、Qt、PyTorch 和各种插件依赖。

### 1. 重新选择技术栈

我认为有四条值得考虑的技术路线。

| 技术路线 | 运行开销 | 开发难度 | GUI 灵活性 | 推荐程度 |
| --- | --- | --- | --- | --- |
| Python + napari | 较高 | 低 | 中等 | 不推荐 |
| C++ + Qt + OpenGL | 低 | 高 | 高 | 可考虑 |
| Rust + egui + wgpu | 低 | 较高 | 中高 | 推荐 |
| Rust + Tauri + WebGL | 较低 | 中等 | 高 | 推荐 |

这里的评价是架构层面的定性判断，并不是实测 benchmark。

我最倾向于后两种方案，特别是 Rust-native architecture。

### 2. 推荐架构：Rust core + Native GUI

核心程序不依赖 Python。仅在执行特定深度学习分割任务时调用独立计算模块。

关键是将程序划分为三个相互独立的部分：

- Core engine：数据读取、索引、空间查询、表达聚合。
- Rendering engine：GPU 加速的二维空间渲染。
- Segmentation engine：可选的图像处理和深度学习计算模块。

即使没有安装任何深度学习模型，用户也应该能够完成所有基础数据浏览、ROI 分析、已有分割检查以及表达矩阵重建。

### 3. GUI 框架：egui 还是 Tauri？

Rust + egui + wgpu

Native rendering

- 不依赖 WebView
- 可直接控制 GPU buffer
- 更容易控制内存
- 适合专业科学软件

Rust + Tauri + deck.gl

Web-based rendering

- GUI 开发效率高
- 丰富的前端组件
- 更容易设计现代界面
- 未来容易扩展 Web 版本

[wgpu](https://wgpu.rs/) 是一个原生 Rust 跨平台 GPU 图形接口，可以用于直接构建高性能渲染引擎。

Rust

+1

[deck.gl](https://deck.gl/) 已经实现了空间点数据、tile-based rendering、polygon 和多图层组合，也支持直接传入 binary buffers，而不必逐个构建 JavaScript object。

deck.gl

+2

考虑到你的软件主要是一个专业的二维空间数据工作台，而不是复杂的通用数据分析网站，我个人更偏向于 Rust + egui + wgpu。不过，如果希望降低早期 GUI 开发成本，Tauri + deck.gl 也很有竞争力。

### 4. 不需要通用科学图像渲染引擎

我们的渲染需求实际上非常明确，只需要实现五种基本图层。

Expression layer

Bin1 / spot-level sparse expression

Image layer

ssDNA、DAPI、H&E

Segmentation layer

Cell boundaries、nuclear masks

Annotation layer

Cell type、cluster、spatial domain

Selection layer

ROI、手动绘制和编辑

只针对这五种图层进行优化，比构建一个类似 napari 的通用 N-dimensional viewer 更符合我们的需求。

而且，每种图层可以采用不同的 GPU 渲染策略：

| Layer | Rendering strategy |
| --- | --- |
| Expression | GPU instanced points / quads |
| Image | Tiled textures |
| Segmentation | Polygon outlines / label textures |
| Annotation | GPU color lookup table |
| Selection | Vector geometry |

所有图层共享一个二维物理坐标系统。

### 5. 真正实现轻量化的关键：Viewport-driven computation

轻量化不仅仅意味着换一种编程语言。如果仍然需要将整张切片加载到内存中，即使使用 Rust，也不会解决根本问题。

应该让整个系统由当前 viewport 驱动。

当用户移动、缩放或者切换基因时：

1. 根据 viewport 确定需要读取的 spatial tiles。
2. 根据当前显示的基因定位表达数据块。
3. 根据显示尺度选择合适的 LOD（Level of Detail）。
4. 只读取必要数据，并通过有容量上限的 LRU cache 缓存。
5. 将二进制数据上传到 GPU。

当用户关闭一个基因图层时，不需要重新读取其他图层的数据。

这样，内存占用主要由当前 viewport、可见图层和缓存大小决定，而不是由整个样本的体积决定。

### 6. 如何处理 Cellpose 这样的 Python 依赖？

我不建议为了消除 Python 依赖而重新实现 Cellpose。

更加合理的方式是 isolated segmentation worker。

Main application

Rust · Always available

IPC

ML worker

Python · On demand

Input

Image ROI + Model + Parameters

Output

Segmentation mask

Tauri 本身已经支持将外部二进制程序作为 sidecar 打包和调用；原生 Rust 应用也可以采用类似的独立进程机制。

Tauri

软件可以设计成：

| 模块 | 实现方式 | 默认安装 |
| --- | --- | --- |
| Expression viewer | Rust | 是 |
| Cell assignment | Rust | 是 |
| Expression aggregation | Rust | 是 |
| Nuclear expansion | Rust | 是 |
| Watershed | Rust | 是 |
| Manual segmentation editing | Rust | 是 |
| Cellpose | Python worker | 可选 |
| StarDist | 独立 worker | 可选 |
| Baysor | 独立 executable | 可选 |

未来也可以探索通过 ONNX Runtime 直接进行部分模型推理，但模型导出、预处理及后处理的兼容性需要单独验证。

### 7. 建议的性能设计目标

我会从项目开始就定义明确的资源约束。

| Metric | Design target |
| --- | --- |
| 基础安装包 | < 50 MB |
| 空载内存 | < 150 MB |
| 软件启动时间 | < 2 s |
| 浏览 50 GB 数据集的内存 | < 1 GB |
| 基因切换延迟 | < 500 ms |
| 平移和缩放 | 60 FPS |
| 是否需要 Python 环境 | 基础功能不需要 |
| 是否需要网络连接 | 不需要 |
| 是否需要独立服务器 | 不需要 |

这些是建议的工程目标，并非已经验证的性能指标；安装包大小也不包含可选的深度学习运行环境和模型权重。

### 8. 整体开发原则

我希望这个项目最终具备四个特征：

- Platform-independent：不依赖空间转录组厂商。
- Dependency-light：不依赖复杂的科研软件环境。
- Local-first：完全在本地处理数据。
- Out-of-core：数据规模不直接决定内存占用。

我甚至建议把 GUI 和 core engine 设计成两个独立的软件包：

text

```
spatial-workbench/
├── core/              # Rust storage and query engine
├── renderer/          # GPU rendering
├── desktop/           # GUI application
├── importers/         # Platform adapters
├── segmentation/      # Native segmentation utilities
├── workers/           # Optional ML backends
└── cli/               # Headless batch processing
```

这样，实验学家使用 GUI，而生信人员可以通过 CLI 批量调用同一个分割和表达聚合引擎，保证两者计算结果一致。

不基于 napari，不代表要从零开发所有技术组件，而是要掌握软件自己的数据模型、内存管理、渲染逻辑和交互工作流。 这对于一个希望长期维护、真正被实验学家使用的科研软件非常重要。

---

# 用户

而且我看了，你推荐的那些方法的安装都太复杂了，对于生物学家来说。

# ChatGPT

这实际上是一个非常重要的产品差异化方向。现有工具的主要问题可能不是功能不足，而是功能的可及性（accessibility）不足。

很多 bioinformatics software 所谓的 user-friendly，实际上是 bioinformatician-friendly，而不是 biologist-friendly。

例如，一款软件即使提供了 GUI，但要求用户先安装 Miniconda、配置 Python 环境、解决依赖冲突、安装 CUDA、运行 Jupyter Notebook，那么它仍然不是一款真正面向实验生物学家的软件。

### 1. 应该重新定义目标用户

我认为你应该假定目标用户：

- 不会使用 Linux command line；
- 不理解 Conda、Docker 和 Python environment；
- 不知道 HDF5、Zarr、CSR matrix 是什么；
- 使用普通 Windows 或 macOS 笔记本电脑；
- 了解组织形态、细胞类型及 marker genes；
- 希望独立探索数据，而不是每次产生新想法都去找生信合作者。

最后一点尤其重要。生物学家的领域知识往往能够帮助他们发现计算分析中被忽略的问题，但现有工具的使用门槛限制了这种探索。

### 2. 用户体验应该像 IGV 一样简单

Step 1. Download

下载 Windows 或 macOS 安装包，无需配置环境。

Step 2. Import

选择测序平台，导入原始表达数据和组织图像。

Step 3. Explore

输入 gene name，立即浏览空间表达，叠加核染色和细胞边界。

Step 4. Segment

选择分割算法，调整参数，预览结果，完成全切片分割。

Step 5. Export

导出新的细胞表达矩阵、分割结果以及 publication-ready figures。

整个过程中，用户不应该接触 terminal。

### 3. Zero-configuration 应该是硬性设计原则

我建议从项目立项开始，就规定以下 non-functional requirements。

| Requirement | 设计目标 |
| --- | --- |
| Python installation | 不需要 |
| Conda environment | 不需要 |
| Command line | 不需要 |
| Docker | 不需要 |
| Web server | 不需要 |
| GPU | 浏览数据不需要 |
| Internet connection | 核心功能不需要 |
| Vendor software | 核心功能不依赖 |
| Administrator privileges | 尽可能不需要 |
| Dataset size | 支持大于物理内存的数据 |

对于深度学习分割算法，可以通过独立、预打包的计算模块实现一键安装，由主程序管理依赖。

例如，用户第一次选择 Cellpose 时，软件自动检测所需运行环境和模型权重，并提供安装选项，而不是弹出一个 GitHub 页面让用户阅读 installation instructions。

依赖管理是软件开发者的责任，而不是实验学家的责任。

当然，真正实现跨操作系统的深度学习模块分发并不简单，尤其涉及 CUDA、Apple Silicon 和不同 CPU 架构。这需要在早期作为工程问题单独验证。

### 4. GUI 不应该试图替代整个生信分析流程

我反而建议严格控制功能范围。

| 应该重点开发 | 暂时不应该开发 |
| --- | --- |
| 原始空间表达浏览 | 完整的 Seurat pipeline |
| 多基因、多图层叠加 | Batch correction |
| 图像配准及浏览 | Trajectory inference |
| 通用细胞分割 | Cell-cell communication |
| 分割质量检查 | Gene regulatory network |
| 手动细胞边界修正 | Foundation model |
| ROI 表达分析 | 大规模多样本整合 |
| Cell-level matrix reconstruction | 通用统计分析平台 |

软件的价值不是让实验学家在 GUI 中完成所有生物信息学分析，而是让他们能够独立探索原始数据、审查计算结果，并生成更可靠的分析输入。

这也是 IGV 成功的一个重要原因：它没有试图替代 GATK、SAMtools 或整个基因组分析流程。

### 5. 四个不可妥协的产品原则

Platform-independent

任何空间转录组平台的数据，都能使用同一套软件和操作流程。

Zero-configuration

下载安装即可使用，不要求用户具有编程或环境配置能力。

Out-of-core

使用普通个人电脑，即可交互式浏览超大型空间转录组数据。

Segmentation-editable

细胞分割不是不可修改的上游结果，而是可以探索、比较、编辑和重新计算的数据层。

### 6. 软件的学术价值也应该重新衡量

如果未来发表 Application Note，我建议除了常规的性能 benchmark，再增加一个 usability benchmark。

| Evaluation metric | 衡量内容 |
| --- | --- |
| Time to first visualization | 从下载软件到看到第一张表达图的时间 |
| Installation complexity | 所需安装步骤及手动配置次数 |
| Time to cell reconstruction | 从原始数据到新细胞表达矩阵的时间 |
| Peak memory usage | 普通电脑能否承担 |
| Cross-platform consistency | 不同测序平台的操作流程是否一致 |
| Task completion rate | 无编程背景的实验学家能否独立完成任务 |
| Biological discovery | 能否发现常规分析遗漏的生物学信号 |

尤其是让几位没有编程背景的实验学家独立完成一个真实任务，例如寻找漏检的 T 细胞、调整细胞分割并导出新矩阵。这可能比单纯展示读取速度快多少倍更有说服力。

### 7. 最终产品定位

我建议将项目定位正式修改为：

A lightweight, standalone, platform-independent desktop workbench for interactive exploration and cell reconstruction of high-resolution spatial transcriptomics data.

甚至可以把项目的长期愿景概括为：

Making spatial transcriptomics as accessible as microscopy.

让实验学家探索空间转录组数据，就像他们使用 ImageJ 观察荧光显微镜图像一样自然。

我认为这才是项目真正值得投入的地方。底层格式、Rust、GPU 加速、空间索引、细胞分割算法都只是实现手段。

最终要消除的，是实验学家与原始空间组学数据之间的技术壁垒。

---

# 用户

最近nature genetics上有一篇Yang Jian Lab的3D空转数据浏览器，帮我找到它

# ChatGPT

找到了，是西湖大学 Jian Yang Lab 开发的 SpatialVista。

### SpatialVista

SpatialVista as a unified ecosystem for high-performance visualization and exploration of 3D spatial transcriptomics data

Wenjie Wei, Lounan Li, Liyang Song, Wenhao Chen, Kai Wang, Minmin Guo & Jian Yang

Nature Genetics, 58, 2063–2065 (2026)

2026 年 8 月 14 日在线发表。

Nature Genetics

+1

- [Nature Genetics 原文](https://www.nature.com/articles/s41588-026-02696-7)
- [SpatialVista 官方网站及桌面客户端下载](https://yanglab.westlake.edu.cn/spatialvista/)
- [在线交互式浏览器](https://yanglab.westlake.edu.cn/spatialvista/vis)
- [GitHub — spatial-vista-py](https://github.com/JianYang-Lab/spatial-vista-py)

### 为什么值得我们关注？

SpatialVista 提供三种使用方式：

- Desktop application：独立桌面客户端。
- Web browser：网页端交互式数据浏览。
- Python package：支持直接打开 H5AD 文件，并嵌入 Jupyter Notebook。

它支持二维和三维空间转录组数据的交互式探索。

Nature Genetics

+1

这篇文章与你正在构思的软件具有很强的相关性，尤其是独立客户端、低门槛使用、高性能渲染、大规模数据交互这几个方面。

不过，两者的核心定位可能有所不同：

|  | SpatialVista | 你构思的软件 |
| --- | --- | --- |
| 核心定位 | 2D/3D 空间转录组探索 | 原始空间表达探索与细胞重建 |
| 重点数据 | 已组织的空间表达数据 | Native-resolution bin1 / spots |
| 核心操作 | 空间可视化 | 可视化、分割、表达重新归属 |
| 产品形式 | 桌面端、Web、Python | 轻量级独立桌面端 |
| 细胞分割及矩阵重建 | 尚未确认 | 核心功能 |

我建议把 SpatialVista 加入我们的重点竞品调研名单，尤其研究它的桌面端技术栈、on-disk 数据组织方式、GPU 渲染机制和安装包分发方式。

目前我已经确认了论文和软件入口，但还没有深入审查其源码及存储协议，暂时不能判断它是否已经解决了我们讨论的 bin1 级别随机访问和通用细胞分割问题。

---

# 用户

好的，我们了解一下SpatialVista

# ChatGPT

思考了 1m 13s

### 1. SpatialVista 的基本定位

SpatialVista as a unified ecosystem for high-performance visualization and exploration of 3D spatial transcriptomics data

Wei et al., Nature Genetics, 58, 2063–2065 (2026).

- [论文原文](https://www.nature.com/articles/s41588-026-02696-7)
- [官方网站及软件下载](https://yanglab.westlake.edu.cn/spatialvista/)
- [GitHub 源码](https://github.com/JianYang-Lab/spatial-vista-py)
- [开发文档](https://jianyang-lab.github.io/spatial-vista-py/)

SpatialVista 的主要目标是让研究者能够交互式探索大规模二维和三维空间转录组数据，尤其是由连续组织切片构建的 3D spatial transcriptomic atlas。

它提供三种使用入口：

| 使用方式 | 面向用户 |
| --- | --- |
| Desktop application | 实验生物学家、本地数据探索 |
| Online browser | 公共数据共享与浏览 |
| Python/Jupyter widget | 生物信息学研究者 |

它并没有将软件限制在 Python ecosystem 中，而是采用独立桌面程序、Web 应用和 Python 接口相结合的产品设计。其 Python/Jupyter 组件采用 BSD 3-Clause 开源许可证。

Nature Genetics

+1

这一点非常符合我们之前讨论的产品理念。

### 2. SpatialVista 的主要功能

根据公开文档和 GitHub 仓库，SpatialVista 已经实现了以下功能。

GitHub

| 功能 | 说明 |
| --- | --- |
| 3D point cloud | 数百万个细胞或 spot 的 GPU 加速渲染 |
| 2D/3D switching | 在三维组织和二维切片之间切换 |
| Gene expression query | 查询任意基因的空间表达 |
| Cell annotation | 按细胞类型、cluster 等分类着色 |
| Continuous values | 展示连续数值型特征 |
| Interactive filtering | 按表达量、细胞类型等进行筛选 |
| Lasso selection | 在二维或三维视图中圈选细胞 |
| Section alignment | 切片平移、旋转、缩放、翻转与配准 |
| Slice spacing | 交互式调整 Z 轴切片间距 |
| Screenshot export | 导出当前可视化结果 |

其中切片配准是一个比较有价值的功能。它不只是对已经构建好的三维数据进行渲染，还允许用户参与三维组织重建中的坐标调整。

不过，这里的 reconstruction 是 3D tissue reconstruction，与我们讨论的 single-cell transcriptome reconstruction 是两个不同的概念。

### 3. SpatialVista 的数据模型

这一部分是我们最需要关注的。

SpatialVista 的公开 Python 接口和 CLI 以 AnnData（`.h5ad`）作为主要输入格式。

python

```
import scanpy as sc
import spatialvista as spv

adata = sc.read_h5ad("spatial_data.h5ad")

spv.vis(
    adata,
    position="spatial",
    color="celltype",
    mode="3D"
)
```

其数据模型主要依赖 AnnData 的以下字段：

| AnnData field | 用途 |
| --- | --- |
| `X` / `layers` | 表达矩阵 |
| `obsm["spatial"]` | 二维或三维空间坐标 |
| `obs["celltype"]` | 细胞类型 |
| `obs["section"]` | 组织切片标识 |
| `obs` | 其他细胞级数值与分类注释 |
| `var` | 基因信息 |

官方文档还支持自动发现空间坐标、分类注释、连续变量和切片编号，因此不需要用户逐一手动指定。

SpatialVista Documentation

+1

这意味着 SpatialVista 的基本数据抽象仍然是：

$$
\text{Observation}\times\text{Gene}
$$

每一个 observation 对应一个带有空间坐标的点。

而我们此前讨论的数据模型更倾向于：

$$
\{(x_i,y_i,g_i,c_i)\}_{i=1}^{N}
$$

加上独立的图像、捕获单元几何信息和细胞分割层。

SpatialVista

主要围绕具有表达特征的空间 observation 展开。

我们的 Workbench

围绕原始捕获位置、分子表达和可修改的细胞边界展开。

当然，AnnData 理论上也可以保存 bin1 数据。因此不能说 SpatialVista 无法显示 bin1，而是目前尚未看到它专门针对 bin1 级数据设计的空间索引、图像金字塔以及细胞归属机制。

### 4. 技术架构：SpatialVista 如何实现高性能？

从公开的 Python 仓库来看，它采用了前后端分离的技术架构。

目前可以确认的技术组件包括：

| Component | Technology |
| --- | --- |
| Rendering | WebGL |
| Frontend | JavaScript 前端 |
| Python integration | anywidget、traitlets |
| Data model | AnnData |
| Numerical computation | NumPy、Pandas |
| Point cloud support | laspy、lazrs |
| Local browser access | Python local server |

其中 `laspy` 和 `lazrs` 特别值得注意，它们来自 LiDAR 和地理空间点云处理领域，支持 LAS / LAZ 点云数据格式。这意味着其技术路线借鉴了大规模点云处理，而不完全局限于传统的生物信息学矩阵可视化。

GitHub

根据公开仓库及文档整理的 Python / CLI 组件架构，不代表独立桌面端的内部实现。

需要特别区分三个层面的性能：

- Rendering efficiency：能够快速绘制数百万个点。
- Data access efficiency：能够快速从磁盘提取指定基因和空间区域的数据。
- Memory efficiency：不需要将整个数据集或全部空间坐标加载到内存。

目前可以确认 SpatialVista 重点解决了第一个问题，但后两个问题仍需要进一步检查源码才能判断。

这三个性能指标并不等价。一个可以流畅渲染 500 万个细胞的程序，未必能够在普通笔记本上交互式处理数亿个原始捕获位置。

### 5. 进一步检查源码：两个重要发现

我查看了 SpatialVista 的 `package.json` 和 `cli.py`，发现两个对我们项目非常有参考价值的信息。

#### 5.1 它的技术栈确实非常接近我们之前讨论的方案

其前端依赖文件中包含以下组件：

| Technology | 用途 |
| --- | --- |
| Tauri 2 | 桌面应用框架相关工具 |
| React 19 | GUI |
| TypeScript | 前端开发 |
| deck.gl 9 | GPU 加速空间数据渲染 |
| Three.js | 三维渲染 |
| regl-scatterplot | 大规模散点图 |
| loaders.gl | 点云数据加载 |
| Tailwind CSS | 界面样式 |
| Radix UI / shadcn | GUI 组件 |
| Vite | 前端构建 |

来源：[SpatialVista frontend/package.json](https://github.com/JianYang-Lab/spatial-vista-py/blob/main/frontend/package.json)。

GitHub

这很有意思。我们之前讨论了两种可能的开发路线：

- Rust + egui + wgpu
- Rust + Tauri + deck.gl

SpatialVista 的公开前端依赖已经包含第二种方案中的关键组件。虽然尚不能仅凭依赖文件完全确认发布版桌面客户端的内部实现，但这说明该技术路线具有实际的科研软件应用基础。

我现在会更加认真地考虑 Tauri + deck.gl，而不是完全从零开发 native renderer。

#### 5.2 Python CLI 目前并非真正的 out-of-core architecture

这是我发现的另一个重要区别。

在 SpatialVista 的 `cli.py` 中，读取数据的代码是：

python

```
adata = ad.read_h5ad(input_path)
```

而不是：

python

```
adata = ad.read_h5ad(input_path, backed="r")
```

随后，程序构建点云和其他二进制数据，供本地 HTTP server 使用。

GitHub

因此，至少对于当前公开的 Python CLI 实现，整个 AnnData 对象会被读取到内存中。

其数据传输流程可以概括为：

SpatialVista CLI

H5AD on disk

AnnData in RAM

LAZ + binary payload

WebGL renderer

我们设想的架构

Indexed data on disk

Gene × ROI query

Bounded tile cache

GPU renderer

左侧依据公开 CLI 源码，右侧为拟开发架构。独立桌面版是否采用其他读取机制尚未确认。

这个区别对于 cell-level 数据可能不太重要，但对于 bin1 数据非常重要。

假设一个 Stereo-seq 数据集具有 $10^8$ 个有效空间位置，仅保存二维 float32 坐标就需要约 800 MB，还没有考虑表达矩阵、注释、索引以及 GPU buffers。

因此，我们的软件需要从一开始就将 out-of-core 作为架构约束，而不能仅仅依靠 GPU 加速解决大数据问题。

### 6. SpatialVista 与我们的产品定位比较

| Feature | SpatialVista | 我们的软件设计目标 |
| --- | --- | --- |
| Standalone desktop application | 支持 | 支持 |
| Zero-configuration | 桌面版支持免 Python 环境配置 | 核心原则 |
| Technology independence | 基于统一 AnnData 输入 | 原始数据级别的平台无关 |
| GPU rendering | 支持 | 支持 |
| 3D visualization | 核心功能 | 暂非重点 |
| Section alignment | 支持 | 后续考虑 |
| Cell-level visualization | 支持 | 支持 |
| Native bin1 visualization | 未确认专项优化 | 核心功能 |
| Gene × spatial indexing | 未确认 | 核心基础设施 |
| Out-of-core expression query | 公开 CLI 未实现 | 核心原则 |
| Histology image layers | 未确认完整支持 | 核心功能 |
| Cell segmentation | 未发现相关功能 | 核心功能 |
| Manual boundary editing | 未发现相关功能 | 支持 |
| Cell matrix reconstruction | 未发现相关功能 | 核心功能 |
| Segmentation version management | 未发现相关功能 | 支持 |

### 7. SpatialVista 对我们的启发

#### 产品层面：独立 GUI 本身具有学术价值

SpatialVista 能够作为一篇 Letter 发表在 Nature Genetics，至少说明大规模空间组学数据的交互式可视化与易用性，本身就是值得关注的科研软件问题。

并非每一个软件项目都必须发明新的统计模型或者深度学习算法。

#### 工程层面：可以借鉴其前端技术栈

我建议我们进一步考虑以下组合：

| Module | 推荐方案 |
| --- | --- |
| Desktop shell | Tauri |
| GUI | React + TypeScript |
| Rendering | deck.gl |
| Core engine | Rust |
| Expression storage | Indexed sparse binary data |
| Image storage | OME-Zarr / tiled TIFF |
| Segmentation | Native algorithms + optional ML workers |
| Output | H5AD / MTX / GeoJSON |

但不需要引入 SpatialVista 使用的全部组件。例如，如果第一版只做二维空间数据，就没有必要引入 Three.js。

#### 科学层面：我们不应与 SpatialVista 竞争 3D

两个软件可以处于空间转录组数据生命周期的不同阶段。

Raw spatial expression + morphology

Our Workbench

Exploration · Segmentation · Cell reconstruction · QC

Cell-level AnnData

Clustering · Annotation · Spatial analysis

SpatialVista

Large-scale 2D/3D exploration · Tissue atlas

甚至我们的软件生成的 cell-level H5AD，可以直接作为 SpatialVista 的输入。

### 8. 另一个值得关注的新软件：Odon

在检索 SpatialVista 的过程中，我还发现了一款 2026 年发表在 Bioinformatics 上的软件：

Odon: an ultra-fast viewer for spatial proteomics

它采用了我们之前讨论的另一条技术路线：

- Native Rust desktop application；
- 普通笔记本电脑运行；
- OME-Zarr 图像存储；
- Viewport-driven tile loading；
- 本地及远程数据流式读取；
- 支持 SpatialData、Xenium、TIFF。

OUP Academic

[Odon 论文原文](https://academic.oup.com/bioinformatics/article/42/7/btag514/8732672)

我认为这两个软件值得结合起来研究：

| 参考对象 | 重点借鉴 |
| --- | --- |
| SpatialVista | 独立 GUI、交互设计、GPU point cloud rendering |
| Odon | Native Rust、out-of-core、viewport-driven image rendering |
| Sopa | Platform-independent cell segmentation |
| CartoScope | 原始空间表达索引与查询 |
| QuPath | 细胞边界编辑和组织学交互 |

总体判断：SpatialVista 并没有明显改变我们项目的立项价值，反而提供了一个很好的工程和发表参考。

SpatialVista 的核心是让研究者更容易探索空间组学分析结果；而我们的核心是让实验学家直接探索原始数据，并且能够修改细胞分割、重新生成分析结果。

目前我的判断基于公开文档、Python CLI 源码及前端依赖文件。Nature Genetics 正文和独立桌面端的完整源码未能直接获取，也尚未进行实际安装和内存性能测试，因此关于桌面端数据读取机制的结论仍需验证。

---

# 用户

我们继续了解一下Odon

# ChatGPT

深入了解 Odon 之后，我发现它可能比 SpatialVista 更适合作为我们这个项目的软件工程参考对象。

你之前强调的几个需求——轻量级、独立安装、无需配置环境、out-of-core 数据访问、实时多图层渲染——恰好也是 Odon 试图解决的问题。而且，它从一开始就将普通笔记本电脑作为目标运行环境，而不是高性能工作站。

不过，它在数据模型和细胞重建方面与你的设想存在重要区别。我们可以分别来看哪些部分值得借鉴，哪些部分需要自己开发。

### 1. Odon 的基本信息

Odon: an ultra-fast viewer for spatial proteomics

Alexander Coulton & Nicholas McGranahan

UCL Cancer Institute

Bioinformatics, Volume 42, Issue 7, btag514，2026 年 7 月 11 日发表。

PubMed Central (PMC)

+1

- [正式发表论文](https://doi.org/10.1093/bioinformatics/btag514)
- [GitHub 源码及安装包](https://github.com/alexcoulton/odon)
- [官方使用文档](https://alexcoulton.github.io/odon/)
- [Benchmark 源码](https://github.com/alexcoulton/odon_benchmark/)

Odon 的开发动机与你之前指出的问题非常相似。空间蛋白组学可以产生数十甚至上百个亚细胞分辨率的图像通道，而传统软件的资源消耗使得实验学家不得不依赖实验室的高性能工作站。

Odon 通过两个核心设计来解决这个问题：

- 使用 Rust 开发独立桌面应用。
- 利用 OME-Zarr 实现基于当前视野的按需数据读取和 GPU 图层合成。

用户可以直接下载编译好的安装包，不需要自行搭建 Python 环境。

不过，我在论文中注意到了一个特别重要的细节：作者明确说明，Odon 不提供运行细胞分割算法的功能。 其推荐工作流仍然是在计算集群上完成分割，再将结果交给 Odon 进行浏览和审查。

PubMed Central (PMC)

这恰好是你的软件希望解决、而 Odon 尚未解决的问题。

### 2. Odon 的技术栈：纯 Rust Native GUI

我特意检查了 Odon 的 `Cargo.toml`，发现它没有使用 Tauri，也没有使用 WebView，而是采用了真正的 native Rust architecture。

具体依赖如下：

| Component | Library | 功能 |
| --- | --- | --- |
| GUI framework | `eframe 0.33.3` | 原生桌面应用框架 |
| GUI rendering | `egui_glow 0.33.3` | GUI 的 OpenGL 渲染 |
| GPU interface | `glow 0.16.0` | OpenGL API |
| Image processing | `image` | 图像处理 |
| OME-Zarr | `zarrs` | Zarr 数据读取与解压 |
| Cache | `lru` | LRU 缓存 |
| Multithreading | `crossbeam-channel` | 线程间通信 |
| Async runtime | `tokio` | 异步任务 |
| Geometry | `lyon_path` | 矢量路径 |
| Tessellation | `lyon_tessellation` | 多边形三角剖分 |
| Binary buffers | `bytemuck` | 二进制数据类型转换 |
| Tabular data | `arrow` / `parquet` | 表格与空间对象 |
| Remote storage | `object_store` | HTTP / S3 数据访问 |
| Native dialogs | `rfd` | 系统文件选择窗口 |

来源：[Odon Cargo.toml](https://github.com/alexcoulton/odon/blob/main/Cargo.toml)。

GitHub

这意味着，我们之前讨论的 Rust + egui + native GPU renderer 并不只是一种理论上的技术选型，已经有实际发表的空间组学软件采用了这条路线。

值得注意的区别是，Odon 使用的是 OpenGL（glow），而不是我们之前讨论的 wgpu。

#### 与 SpatialVista 的技术路线比较

SpatialVista 公开前端

React + TypeScript

deck.gl / Three.js

WebGL

基于 Web 技术的 GUI 和渲染体系

Odon

Rust + egui

Native rendering

OpenGL

不依赖浏览器的原生渲染体系

对于你希望开发的二维空间转录组工作台，我们需要精确控制内存、磁盘 I/O、GPU buffers 和图层渲染行为。从这些需求出发，我会更认真地考虑 Odon 的技术路线。

### 3. Odon 为什么能够做到低内存、高性能？

这里有一个值得我们深入理解的问题：Odon 的性能优势究竟来自 Rust，还是来自数据组织方式？

实际上，更重要的是整个数据访问与渲染 pipeline 的协同设计。

#### 3.1 OME-Zarr：按需读取图像

假设一张组织切片包含 36 个蛋白 marker，每个 marker 都对应一张高分辨率图像。

传统的数据逻辑是：

$$
I\in\mathbb R^{C\times H\times W}
$$

Odon 使用 OME-Zarr 将图像组织成不同分辨率的金字塔，并在每个分辨率下进一步进行 chunking。

OME-Zarr 的多分辨率、分块读取机制示意。

Odon 的仓库还提供了专门的 rechunking 工具，建议使用适合二维浏览的 chunk layout：

text

```
C chunk = 1
Z chunk = 1
Y chunk = 512
X chunk = 512
```

也就是每次访问一个通道的一小块二维图像。

GitHub

你会发现，这与我们最初讨论的 Gene × Spatial Tile 数据组织方式非常相似。只是这里的 channel 对应的是蛋白 marker，而不是基因。

#### 3.2 Viewport-driven tile loading

用户打开数据时，Odon 不需要读取完整图像。它首先关心的是用户正在观察什么位置、什么尺度，以及开启了哪些图层。

其整体设计可以抽象为：

Viewport

当前视野及缩放比例

Tile selection

选择分辨率及空间数据块

I/O workers

读取并解压所需的数据

Tile cache

复用已读取的数据

GPU textures

上传图像纹理

GPU compositing

颜色映射与图层合成

这套运行机制非常适合我们的软件。区别在于，你需要同时加载图像 tile 和稀疏的 gene expression tile，并让它们在统一坐标系统中显示。

#### 3.3 GPU compositing

对于多个蛋白 marker，Odon 通过 GPU 完成多通道图像合成。

这样，当实验学家调整颜色、透明度及表达强度阈值时，可以避免重新读取原始图像，也减少了 CPU 端重复计算。

对应到我们自己的项目：

| Odon | 我们的软件 |
| --- | --- |
| Protein channel | Gene expression layer |
| Image intensity | UMI count |
| Multichannel composition | Multi-gene composition |
| Image tile | Sparse expression tile |
| Segmentation overlay | Editable segmentation layer |

例如，你之前提到的寻找漏分割 T 细胞的场景，就非常适合这种渲染方式：用户可以同时开启 CD3D、CD3E、TRAC 和 ssDNA，并快速调整各个图层的颜色和透明度，而无须反复生成表达图。

### 4. Odon 的性能表现

我比较关注这篇文章的 benchmark，因为它并没有使用一台实验学家难以获得的高性能服务器。

正式发表版本使用的是一台普通个人电脑：

| Hardware | Configuration |
| --- | --- |
| Computer | MacBook Pro 2024 |
| CPU | Apple M4 |
| RAM | 16 GB |
| SSD | 1 TB |
| Odon | v0.1.5 |
| napari | v0.6.6 |
| QuPath | v0.7.0 |

测试数据为包含 24 个通道的合成 OME-Zarr 图像，规模从 1 万到 100 万个模拟细胞。

论文报告，在这些测试条件下，Odon 相较于 napari 和 QuPath 具有更低的峰值内存占用、更平滑的缩放以及更短的 warm-start image loading time，并且能够交互式显示超过 100 万个细胞对象。

PubMed Central (PMC)

其早期预印本还报告了一个很直观的测试结果：

#### 32 GB、36-channel OME-Zarr 图像加载时间

Odon

< 1 s

QuPath

10.14 s

napari

35 s

数据来自 2026 年 3 月预印本，而非正式发表版本的修订 benchmark。Odon 使用 1 秒作为绘图上界。

biorxiv.org

这里的快速加载指的是图像进入可浏览状态，而不是将 32 GB 数据全部读取到内存。

我认为这一指标也很适合你的软件。对于实验学家来说，真正重要的不是程序何时完成了全部数据读取，而是打开数据后，多久能够开始观察组织、切换基因和探索细胞。

这正是 out-of-core architecture 的产品价值。

### 5. 软件安装体验

你之前特别强调了现有空间组学软件的安装门槛，而 Odon 在这一点上的设计值得借鉴。

其 GitHub 仓库提供预编译的桌面安装包：

Windows

EXE 安装程序

无需 Python

macOS

DMG 安装包

无需 Python

Linux

DEB 安装包

无需 Conda

截至此次查询，GitHub Releases 显示的最新正式版本为 v0.1.5。

GitHub

不过，我也发现了一个我们在开发时应该避免的问题：对于不直接兼容的显微图像格式，Odon 的文档仍然推荐用户通过 Conda 安装 `bioformats2raw` 进行格式转换。

GitHub

这实际上暴露了一个容易被忽视的产品问题：

Zero-configuration installation ≠ Zero-configuration workflow.

如果实验学家虽然能够顺利安装软件，却仍然需要找生信人员帮忙准备输入文件，那么技术壁垒并没有被彻底消除。

因此，我们不仅要提供简单的安装包，还应该让数据导入、格式转换、索引构建和图像金字塔生成全部能够在 GUI 内完成。

### 6. Odon 的数据模型与我们的根本区别

这是我认为整个调研中最值得关注的技术问题。

Odon：Dense image channels

几十至上百个连续图像通道。

Our workbench：Sparse gene channels

数万基因对应的稀疏空间表达平面。

Odon 主要处理的是：

$$
I(c,x,y)
$$

我们的软件主要处理的是：

$$
E(g,x,y)
$$

虽然两者在数学上都是三维张量，但统计属性完全不同。

| Property | Spatial proteomics | High-resolution spatial RNA |
| --- | --- | --- |
| Channel 数量 | 数十至上百 | 数千至数万 |
| 数据类型 | 图像强度 | UMI count |
| Sparsity | 相对较低 | 极高 |
| 空间观测 | 连续像素 | 离散捕获点 |
| 常见查询 | 多通道图像叠加 | 指定基因与空间区域 |
| 主要存储 | Dense chunked array | Indexed sparse records |

例如，一个 20,000 × 20,000 的捕获阵列，包含 30,000 个基因，如果直接转换成 uint16 的多通道稠密图像：

$$
20,000^2\times30,000\times2
=24\ \mathrm{TB}
$$

这也解释了为什么你最初提出的 on-disk protocol 仍然有必要。

我们可以借鉴 Odon 的渲染架构，但不能直接照搬它的表达数据存储方式。 稀疏表达索引仍然需要专门的 core engine 来处理。

### 7. 能否直接基于 Odon 进行二次开发？

既然 Odon 已经解决了这么多底层工程问题，我认为值得认真考虑一下：我们是否需要从零开始开发 GUI 和渲染器？

Odon 的 GitHub 仓库采用 GPL-3.0-only 许可证。

GitHub

如果直接 fork Odon，可能已经拥有相当一部分基础设施：

| Module | 可复用程度（初步评估） |
| --- | --- |
| Native GUI | 高 |
| OME-Zarr reader | 高 |
| Image tile cache | 高 |
| GPU image rendering | 高 |
| Polygon rendering | 高 |
| Project management | 中高 |
| Sparse gene indexing | 需要开发 |
| Native-resolution expression rendering | 需要扩展 |
| Cell segmentation algorithms | 需要开发或集成 |
| Cell boundary editing | 需要验证和扩展 |
| Transcript assignment | 需要开发 |
| Cell matrix reconstruction | 需要开发 |

不过，这里涉及一个需要提前决定的许可证问题。如果直接采用其代码并分发衍生软件，就需要遵守 GPL-3.0 的相关许可证义务。如果你希望自己的项目采用 MIT、BSD 或 Apache-2.0，则更适合借鉴设计思想而独立实现。

目前还没有完成逐模块的源码审查，因此表中的可复用程度只是初步判断，暂时不宜据此直接决定 fork 还是独立开发。

### 8. 我们的技术架构可以进一步明确

结合之前讨论的产品需求和 Odon 的工程设计，我认为可以形成一个比较清晰的候选架构。

借鉴 Odon

核心新开发

生物学工作流

这样划分的好处是，我们可以利用已有软件的工程经验，将主要开发精力放在真正与你的需求相关的两个部分：原始稀疏表达的实时探索，以及平台无关的细胞重建。

### 9. Odon 与 SpatialVista 的综合比较

| Feature | Odon | SpatialVista | 我们的设计目标 |
| --- | --- | --- | --- |
| Native Rust GUI | 是 | Web 技术路线 | 是 |
| 独立安装包 | 是 | 是 | 是 |
| 无需配置 Python | 是 | 桌面版是 | 是 |
| Out-of-core imaging | 是 | 未确认 | 是 |
| Out-of-core sparse expression | 未确认 | 公开 CLI 未实现 | 是 |
| 多图层图像合成 | 核心功能 | 非主要定位 | 是 |
| Bin1 expression | 非主要定位 | 未确认专项优化 | 核心功能 |
| Cell segmentation | 论文明确不提供 | 未确认 | 是 |
| Cell reconstruction | 非主要定位 | 非主要定位 | 是 |
| 3D atlas | 非主要定位 | 核心功能 | 暂不开发 |

### 10. 接下来值得研究什么？

经过这几轮软件调研，如果现在开始开发，我会将 Odon 作为最重要的 engineering reference，而不是 napari。

不同的软件可以为我们的项目提供不同方面的参考：

| 参考软件 | 值得深入研究的部分 |
| --- | --- |
| Odon | 轻量级 Native GUI、图像 I/O、GPU 渲染和安装包分发 |
| SpatialVista | 基因表达探索及科研软件的产品设计 |
| CartoScope | 高分辨率空间表达数据的索引方式 |
| Sopa | 统一细胞分割和表达归属流程 |
| QuPath | 交互式细胞边界编辑 |

我尤其建议下一步直接使用你手头的 BMK-S3000 或其他高分辨率空间转录组数据，构建一个小型 Rust 渲染原型。不需要完整的 GUI，也暂时不需要集成 Cellpose，只验证原始 spot 表达和 ssDNA 图层叠加，并测量三个关键指标：

- Gene switching latency
- Peak memory usage
- Rendering FPS

这样能够尽早验证核心架构是否成立，而不必先投入大量时间开发完整软件。

本次调查已经检查了正式论文、GitHub README、Cargo.toml 和 Releases，但尚未实际安装 Odon，也没有完成渲染器的逐行源码审查；官方文档站此次未能直接访问。因此，具体缓存策略、shader 实现及代码可复用性仍需进一步验证。

Odon 给我们提供了一个很有价值的工程先例：以 Rust 开发轻量级、独立、out-of-core 的空间组学桌面软件，是一条已经具有实际科研应用基础的技术路线。

但你的项目不应该只是一个 spatial transcriptomics version of Odon。你希望让实验学家跨越不同测序平台，直接探索原始表达、审查细胞分割、修改细胞边界并生成新的表达矩阵。

Odon 解决了其中相当重要的可视化基础设施问题，而你所关注的交互式细胞重建，仍然是一个值得独立开发的方向。

如果你愿意，我可以：

- 继续分析Odon的许可限制
- 探讨基于Odon扩展稀疏基因索引
- 规划整合细胞分割与编辑功能
