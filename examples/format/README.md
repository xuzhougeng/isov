# 标准样例 / Reference files

给开发 `.isov` 读写程序的人测试用。由 [`tests/interop/conformance.py`](../../tests/interop/conformance.py) 只按[格式规范](../../docs/FORMAT.md)、用 h5py 写出，不经过 iSOV 自己的代码。数据是编造的。

For testing programs that read or write `.isov` files. Written with h5py from the [format specification](../../docs/index.html#format) alone, without any iSOV code. The data are made up.

| | |
|---|---|
| `minimal.isov` | 只含必需的部分 / required parts only |
| `full.isov` | 含全部可选部分 / every optional part |

读取程序应当得到这些结果（格点坐标，UMI，其中的外显子 UMI）。A reader should find these counts (grid position, UMIs, UMIs in exons):

| 基因 / gene | ix | iy | UMI | exon | 说明 / note |
|---|---:|---:|---:|---:|---|
| CD3D | 3 | 5 | 3 | 2 | 2 + 1，两条记录 / two records |
| CD3D | 70 | 5 | 1 | 0 | |
| CD3D | 149 | 99 | 300 | 280 | 255 + 45，两条记录 / two records |
| EPCAM | 63 | 63 | 9 | 0 | |
| EPCAM | 10 | 70 | 4 | 4 | |
| EMPTY | | | 0 | 0 | 没有记录的基因 / a gene without records |

微米坐标是 `origin_um + (ix + 0.5, iy + 0.5) * unit_um`，即 `(10, 0) + … * 2`。Micrometers are `origin_um + (ix + 0.5, iy + 0.5) * unit_um`.

```bash
isov validate examples/format/full.isov
```
