# iSOV 1.0 格式规范

iSOV（Integrative Spatial Omics Viewer）是一个标准 HDF5 文件，扩展名 `.isov`。
只使用 HDF5 自带的 shuffle + deflate 过滤器，h5py、R 的 rhdf5 等都能直接读取，不需要插件。

## 坐标

- **物理坐标**：微米，x 向右，y 向下。所有图层最终都落在这个坐标系。
- **格点坐标**：`(ix, iy)` 非负整数。`x_um = origin_x + ix * unit_um`，指格点的左上角。
- 规则阵列（Stereo-seq、Visium HD 等）的 `unit_um` 等于捕获点间距，坐标无损。
- 不规则捕获点和单分子坐标按一个远小于定位精度的 `unit_um`（默认 0.1 µm）量化。
- `spot_shape` 和 `spot_um` 保留观测单元的真实形状和大小。2 µm 方格里的 3 个 UMI 不会被当成 3 个精确定位的分子。

## 结构

```
/                      属性 format="iSOV", version="1.0", platform, sample,
                            unit_um, origin_um[2], width, height, tile_size,
                            spot_shape ("square" | "circle" | "point"), spot_um,
                            n_records, total_count,
                            pixel_transform[6]（可选）全分辨率图像像素到微米的默认变换
/genes
    id, name           字符串 [G]
    total              u64 [G]      该基因的 UMI 总数
    record_ptr         u64 [G+1]    该基因在 /records 中的区间
    block_ptr          u64 [G+1]    该基因在 /blocks 中的区间
/blocks                gene × tile 索引，每个非空组合一项
    tile               u32 [B]      tile 的 Morton 编码
    n                  u32 [B]      该块的记录数
/records               原始表达，唯一的权威数据
    pos                u16 或 u32 [N]   tile 内位置 = ly * tile_size + lx
    count              u8 [N]
/density               全部基因的 UMI 总和，金字塔
    属性 base_level, n_levels
    level_<k>          u32 [h, w]   每格覆盖 2^k × 2^k 个格点
/capture               可选，捕获点清单。只有平台给出清单时才有
    属性 n_in_tissue, n_outside_tissue, n_tissue_unknown
    tile               u32 [T]      含有捕获点的 tile 的 Morton 编码，升序
    n                  u32 [T]      该 tile 的捕获点数
    pos                u16 或 u32 [P]   tile 内位置，类型和含义与 /records/pos 相同
    state              u8 [P]       1 = 组织外，2 = 组织内，3 = 平台没有说明
/images/<name>         可选，任意多个
    属性 transform[6], window[2], width, height, n_levels
    level_<k>          u8 或 u16，[h, w] 或 [h, w, 3]，每层缩小一半
/segmentations/<name>  可选，任意多个，每种分割结果一组
    属性 n_cells, tile_um, max_radius_um, median_diameter_um,
         tile_origin_um[2]（可选）分割索引原点，缺省为 [0, 0]，单位为微米
         fov_local_ids（可选）存在时值为 1，编号采用 fov_cellID
         source（可选）导入时的文件名
    cell_id            字符串 [C]
    tile               u32 [C]      对 floor((center - tile_origin_um) / tile_um) 做 Morton 编码，升序
    vertex_ptr         u64 [C+1]
    vertices           f32 [V, 2]   微米坐标，首尾不重复
    center             f32 [C, 2]   可选，有 metadata 时一定有。细胞外接矩形的中心，微米
    metadata/<column>  可选，任意多个。每个细胞一个值，顺序与 cell_id 相同
        属性 kind ("continuous" | "category")
        value          f32 [C]      仅 continuous。NaN = 没有数据
        label          字符串 [K]   仅 category。各类的名称，K ≤ 256
        code           u16 [C]      仅 category。label 的下标，65535 = 没有数据
```

`transform = [a, b, c, d, e, f]` 把图像像素映射到微米：`x = a*px + b*py + c`，`y = d*px + e*py + f`。

## 排序规则

`/records` 依次按 **基因 → tile 的 Morton 编码 → tile 内位置** 排序。由此得到两个性质：

1. 一个基因是一段连续记录。
2. 一个基因在四叉树任意节点内的记录也是一段连续记录：层级 L 的节点 `(X, Y)` 对应 Morton 区间
   `[morton(X,Y) << 2L, (morton(X,Y)+1) << 2L)`，在该基因的 `/blocks/tile` 里二分两次即可定位。

所以缩小看全片、放大看单个细胞，走的是同一条读取路径。

## 记录可相加

同一基因、同一位置允许出现多条记录，真实计数是它们的和。`count` 因此固定为 uint8：
计数 300 存成 255 + 45。读取方必须求和，不能覆盖。

## 捕获点

`/records` 只有非零计数，所以一块空白有三种可能，单看表达分不出来：

| 情况 | 在文件里 |
| --- | --- |
| 有捕获点，但没有测到这个基因 | `/capture` 里有这个位置，`/records` 里没有 |
| 没有捕获点 | `/capture` 里没有这个位置 |
| 有捕获点，但在组织之外 | `/capture` 里 `state = 1` |

`/capture` 按 **tile 的 Morton 编码 → tile 内位置** 排序，每个位置只出现一次。
第 i 个 tile 的捕获点是 `pos` 和 `state` 中从 `sum(n[:i])` 开始的 `n[i]` 项。
格点 `(ix, iy)` 是捕获点的左上角，中心在 `origin + (ix + 0.5, iy + 0.5) * unit_um`，大小和形状由 `spot_um`、`spot_shape` 给出。

没有 `/capture` 组表示平台没有给出捕获点清单，此时**无法判断**空白的原因，读取方不能当成“没有捕获点”。
各平台的情况：

| 平台 | `/capture` | 来源 |
| --- | --- | --- |
| Visium HD | 有，区分组织内外 | `tissue_positions.parquet` 的全部方格和 `in_tissue` 列 |
| 矩阵 + 坐标（百创 S3000 等） | 有 | `barcodes` 里列出且在坐标表中有位置的捕获点。六列的 Visium 布局带组织内外，其余记为 3 |
| Stereo-seq（GEM、GEF） | 没有 | 文件只有非零记录，没有 DNB 清单和组织范围 |
| 转录本坐标（Xenium 等） | 没有 | 单分子成像没有捕获点 |
| CosMx 细胞矩阵（`cosmx-cells`） | 没有 | 按视野与细胞编号匹配全局中心，记录的是该中心的靶标汇总计数。没有逐分子坐标，`cell_ID=0` 的计数不写入 |

## 逐分子检查

`/transcripts` 是可选的附加索引，启用 `--transcript-metadata` 才会写入。每行一个分子，使用与表达相同的过滤条件
（存在 QV 时保留 QV ≥ 20 或 QV 缺失的行）。保留同一坐标上的多个分子。表达汇总仍以 `/records` 为准，两者不能相加。
旧读者可以忽略整个组。此索引按空间读取局部视野，与按基因读取的表达索引相互独立。

Atera v6（`platform="atera"`）只保留 `gene_category.is_gene` 为真且 QV ≥ 20 的行。
原包未提供转录本编号，`transcript_id` 采用 `grid_x,grid_y/row`，行号从零开始、在过滤前确定，仅适用于同一份原始数据。
两个 uint32 细胞编号按高位在前合成十进制字符串，双 `4294967295` 记为 `UNASSIGNED`。
核轮廓编号在细胞编号后附加斜杠和核多边形原始行号，以区分同一细胞的多个核。轮廓和分子的坐标为全局微米。

| 数据集 | 内容 |
| --- | --- |
| `tile` | 升序 u32 Morton 编码，使用表达层的原点、格点和 tile 大小 |
| `ptr`、`byte_ptr` | u64，均从零开始，比 tile 多一项，分别指向分子行和文本字节 |
| `gene` | u32，指向 `/genes` 的零起始行号 |
| `x_um`、`y_um` | f64，量化前的绝对微米坐标 |
| `columns` | 定长 UTF-8 字符串数组。首列为 `transcript_id` 或 `molecule_id`，两者都没有时为 `source_row`，代表过滤前从 1 开始的数据行号 |
| `text` | u8，行优先的 UTF-8 字段，每个字段以一个零字节结尾，包括空值。各 tile 内保持源行顺序 |

额外字段包括 `cell_id`、`overlaps_nucleus`、`qv`、`z_location`、`nucleus_distance` 和以 `assignment_`、`meta_` 开头的列。
后两种前缀可以重复用于不同方法或标签，列名不区分大小写。Z 和距离字段采用原表单位，当前视图投影到 XY。
只有 QV 按连续色阶显示，核重叠按二值显示，其他单列使用可重复的分类色，精确值以悬停信息为准。
`cell_id` 和 `assignment_*` 支持两列对比，空值为缺失，`UNASSIGNED` 为明确未分配。不会从多边形推断分子归属。
跨表合并时应使用同一样本中唯一且稳定的分子编号，不能只用格点坐标或行序。

```python
import h5py

with h5py.File("review.isov", "r") as f:
    t = f["transcripts"]
    names = t["columns"].asstr()[:]
    i = 0  # 第一个有分子的 tile
    a, b = map(int, t["ptr"][i:i+2])
    start, end = map(int, t["byte_ptr"][i:i+2])
    fields = t["text"][start:end].tobytes().decode("utf8").split("\0")[:-1]
    assert len(fields) == (b - a) * len(names)
    print(t["x_um"][a], t["y_um"][a], dict(zip(names, fields[:len(names)])))
```

## 多套细胞边界

同一张切片可以有几套细胞边界，例如平台自带的、Cellpose 的和 StarDist 的。每套是 `/segmentations` 下的一组，
组名由用户起，通常是软件的名字，不能重复，也不能含有 `/`。读取方用组名让用户切换。

各套之间互相独立：细胞数、`cell_id` 和 metadata 各是各的，不同组里相同的 `cell_id` **不表示**同一个细胞。
它们共用同一个微米坐标系，所以同一位置可以直接换着看。

轮廓中心有负坐标时，写入方会把该轴的索引原点移到最小中心所在的 tile。
读取方用 `tile_origin_um + [tx, ty] * tile_um` 计算第 0 层 tile 的左上角。
顶点和中心仍是绝对微米坐标。旧文件没有 `tile_origin_um` 时按零原点读取。

MERFISH 的每个 `ZIndex` 单独保存为一组，例如 `Cells Z3`。一个细胞的多个外环各占一行，
共享同一 `cell_id` 和 metadata。此时 `n_cells` 是轮廓行数，按编号去重才是该层的细胞数。
表达数据只保存 XY 投影。

颜色、透明度、画轮廓还是填充属于显示方式，不写进文件。

## 细胞 metadata

metadata 属于某一个细胞边界图层，因为不同的分割得到的是不同的细胞。列名里的 `/` 写成 `_`。

- **连续数值**：总 UMI、基因数、线粒体比例等。
- **分类**：细胞类型、聚类、样本等。数值形式的编号（如 `0`、`1`、`10`）按数值大小排序，其余按文字排序。

整数既可能是聚类编号也可能是计数。导入时，取值不超过 50 种且平均每种至少出现 4 次的整数列存成分类，
其余存成连续数值；`kind` 只是默认的看法，读取方可以让用户换一种。

同一个 `cell_id` 可以对应几块轮廓（例如 mask 里断开的部分），每一块都有相同的值。

## 保存的视野

界面的“保存视野…”写出一份 JSON，记下看的是哪个文件、哪个位置、显示了什么。它不是 `.isov` 文件的一部分，数据文件不会被修改。
`isov-viewer VIEW.json` 重新打开，`isov render --view VIEW.json -o NAME.png` 画成图。脚本也可以自己写，只有 `isov_view` 和 `file` 必填：

```json
{
  "isov_view": 1,
  "file": "s.isov",
  "center_um": [5200, 3100],
  "size_um": 80,
  "genes": [
    { "name": "T cell", "genes": ["CD3D", "CD3E", "TRAC"], "color": "#F472B6" },
    { "genes": ["EPCAM"] }
  ],
  "color_by": { "column": "cell_type", "hidden": ["Fibroblast"] }
}
```

| 字段 | 含义 | 默认 |
| --- | --- | --- |
| `isov_view` | 视野格式的版本，现在是 1 | |
| `file` | 数据文件。相对路径从 JSON 所在目录算起；找不到时，再找 JSON 旁边的同名文件 | |
| `center_um`、`size_um` | 视野中心和高度，微米 | `[0, 0]`、100 |
| `width_um` | 宽度，只在出图时用；界面的宽度由窗口决定 | 等于高度 |
| `rotate_degrees` | 顺时针转过的角度 | 0 |
| `genes` | 每一项是一个颜色：`genes`，以及可选的 `name`（标记组）、`color`、`visible` | 无 |
| `dot_size` | 表达点的放大倍数 | 1 |
| `image`、`cells` | 染色图和细胞边界的图层名，`null` 是不显示 | 第一个图层 |
| `image_opacity`、`image_gain` | 染色图的不透明度和亮度 | 0.8、1 |
| `density` | 是否显示全部基因的总表达 | 没有染色图时显示 |
| `overlay` | 叠加的第二套轮廓 | 无 |
| `cells_colors` | 边界图层名 → 颜色代码 | 自动 |
| `contour`、`contour_opacity` | 是否画轮廓，不透明度 | 是、0.85 |
| `mask`、`mask_opacity` | 是否填充，不透明度（metadata 着色共用） | 否、0.5 |
| `color_by` | `column`，以及可选的 `visible`、`hidden`（隐藏的分类）、`kind`（`category` 或 `continuous`，换一种看法） | 无 |
| `transcript_color`、`compare_assignment`、`shared_cell_ids` | [逐分子检查](#逐分子检查)的着色列、对比列、两列编号是否相通 | 无 |

不认识的字段会报错，不会悄悄忽略。0.2.0 保存的视野没有 `isov_view`，仍然可以打开，但里面本来就没有记录颜色和标记组名称。

## 用 Python 读取一个基因

```python
import h5py, numpy as np

def morton_decode(c):
    def squash(v):
        v = v & 0x55555555
        v = (v | v >> 1) & 0x33333333
        v = (v | v >> 2) & 0x0F0F0F0F
        v = (v | v >> 4) & 0x00FF00FF
        return (v | v >> 8) & 0x0000FFFF
    return squash(c), squash(c >> 1)

with h5py.File("sample.isov") as f:
    T = int(f.attrs["tile_size"])
    g = list(f["genes/name"].asstr()[:]).index("CD3D")
    r0, r1 = f["genes/record_ptr"][g:g+2]
    b0, b1 = f["genes/block_ptr"][g:g+2]
    tx, ty = morton_decode(np.repeat(f["blocks/tile"][b0:b1], f["blocks/n"][b0:b1]))
    pos = f["records/pos"][r0:r1].astype("u4")
    x, y, umi = tx * T + pos % T, ty * T + pos // T, f["records/count"][r0:r1]
```

## 用 Python 读取捕获点

```python
with h5py.File("sample.isov") as f:
    if "capture" in f:  # 没有这个组时，空白的原因未知
        T, unit, origin, c = int(f.attrs["tile_size"]), f.attrs["unit_um"], f.attrs["origin_um"], f["capture"]
        tx, ty = morton_decode(np.repeat(c["tile"][:], c["n"][:]))
        pos = c["pos"][:].astype("u4")
        x_um = (tx * T + pos % T + 0.5) * unit + origin[0]  # 捕获点中心
        y_um = (ty * T + pos // T + 0.5) * unit + origin[1]
        in_tissue = c["state"][:] == 2
```

## 用 Python 读取细胞边界

```python
with h5py.File("sample.isov") as f:
    for name, s in f["segmentations"].items() if "segmentations" in f else []:
        ids, ptr, v = s["cell_id"].asstr()[:], s["vertex_ptr"][:], s["vertices"][:]
        outlines = [v[a:b] for a, b in zip(ptr, ptr[1:])]  # 与 ids 一一对应，微米
        print(name, s.attrs.get("source"), len(ids))
```

## 用 Python 读取细胞 metadata

```python
with h5py.File("sample.isov") as f:
    s = f["segmentations/mask"]
    obs = {"cell_id": s["cell_id"].asstr()[:]}
    for name, c in s["metadata"].items() if "metadata" in s else []:
        if c.attrs["kind"] == "continuous":
            obs[name] = c["value"][:]
        else:
            label = np.append(c["label"].asstr()[:].astype(object), None)
            obs[name] = label[np.minimum(c["code"][:], len(label) - 1)]
```
