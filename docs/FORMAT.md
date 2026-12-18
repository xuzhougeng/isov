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
/images/<name>         可选，任意多个
    属性 transform[6], window[2], width, height, n_levels
    level_<k>          u8 或 u16，[h, w] 或 [h, w, 3]，每层缩小一半
/segmentations/<name>  可选，任意多个
    属性 n_cells, tile_um, max_radius_um, median_diameter_um
    cell_id            字符串 [C]
    tile               u32 [C]      细胞中心所在 tile 的 Morton 编码，升序
    vertex_ptr         u64 [C+1]
    vertices           f32 [V, 2]   微米坐标，首尾不重复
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
