---
updated: "2026-12-30"
aliases: ["高通量矩阵存储架构：MTX/HDF5/AnnData、Zarr 与 Parquet/DuckDB"]
---

# 表达矩阵怎样存，读一行和读一列有什么不同？

> 在一张“细胞为行、基因为列”的矩阵里，查某个细胞表达了什么，要读一行。想看某个基因在哪些细胞里出现，要读一列。两次查询面对同一批数，速度却可能相差很大，原因藏在数据的存储顺序里。

如果多数位置都是零，可以只存有值的位置及其数值。先认清行和列各是谁，再决定按行还是按列压缩。不同文件里的行列方向可能相反。

相关阅读　[单细胞质控、降维与聚类](../../04-转录组与多组学定量/03-单细胞转录组质控降维与聚类边界.md) · [空间蛋白成像、质谱成像与切片整合](../../10-空间组学与单细胞多模态整合/06-空间蛋白组代谢组质谱成像与多模态临床转化闭环.md)

## 一、从文本矩阵到压缩稀疏格式：`COO / CSR / CSC` 决定读写性能百倍落差

假设表达矩阵有 100,000 个细胞、20,000 个基因，共 $2\times10^9$ 个位置。先忽略对象本身的开销，以十进制的 GB、MB 计。

- **稠密存储。** 每个位置都存一个 `float64`，需要 16 GB。改用 `float32`，则是 8 GB。
- **稀疏存储。** 若只有 5% 的位置非零，需要记录 $10^8$ 个值。每个值用 4 字节，索引用 4 字节，共约 800 MB，另加行或列指针。

同为 32 位浮点数时，两种存法的数据量相差约 10 倍。若拿 16 GB 和 800 MB 比，约 20 倍的差距还包括精度变化。节省多少空间会随非零比例和索引类型改变。

下面比较按行与按列压缩对读取的影响（图 00-sparse-1）。[SciPy 稀疏矩阵文档](https://docs.scipy.org/doc/scipy/reference/sparse.html)还列出了其他表示方法。

![稀疏矩阵 CSR 与 CSC 切片不对称性及 HDF5/Zarr 分块对齐机制](../assets/00-sparse-matrix-csr-csc-and-chunking.svg)

| 稀疏格式 | 核心内部数组 | 取单个细胞全部基因（行切片） | 取单个基因跨全部细胞（列切片） | 典型原生归属 |
|---|---|---|---|---|
| **COO**（Triplet） | `(row, col, data)` 三元组 | 需全表扫描 $O(\text{nnz})$ | 需全表扫描 $O(\text{nnz})$ | 10x `.mtx` 原始导出格式（仅适合传输构建，切勿直接切片计算） |
| **CSR**（行压缩） | 按行紧凑连续拼接 `indices` + 行起止 `indptr` | **$O(\text{nnz}_{\text{row}})$** 极快连续切片 | **$O(\text{nnz})$** 灾难级扫描全部行！ | `AnnData` 默认矩阵排布（细胞为行 $\times$ 基因） |
| **CSC**（列压缩） | 按列紧凑连续拼接 `indices` + 列起止 `indptr` | **$O(\text{nnz})$** 跨列跳扫慢 | **$O(\text{nnz}_{\text{col}})$** 极快连续切片 | R `Seurat / dgCMatrix` 默认排布（基因为行 $\times$ 细胞为列，取单基因极快） |

> [!WARNING]
> **跨生态陷阱**：当你在 Python `AnnData`（细胞为行、基因为列，且存成 CSR）里频繁按**单个基因**画 UMAP 特征图，或反复执行按基因循环标准化时，每次读取都会跨越全部 10 万行提取零散元素！若主力任务是跨百万细胞高并发查单个基因或做基因维建模，应预转 **`tocsc()`** 或在后端采用均衡二维分块存储。

---

## 二、`HDF5 (.h5ad)` vs `Zarr (OME-NGFF)` 与分块（Chunk）对齐陷阱

磁盘上的二进制容器 `HDF5` 与云原生并行格式 `Zarr` 都依靠**分块压缩（Chunking）**读取局部子矩阵，而不必一次加载全库。但错误的分块形状会制造隐蔽的“I/O 放大灾变”：

1. **极端长条分块 `(1, 20000)` 的 I/O 毁灭效应**：
   若建库时把分块设成“每块 = `1` 颗细胞 $\times 20{,}000$ 基因”（共 `100,000` 个小块），当你只想读取 **`1` 个基因**在全部 `100,000` 颗细胞里的表达量时，硬盘或对象存储被迫**把 `100,000` 个分块全部解压读一遍**——为了取 `1` 列（0.005% 的数据），生生读完 **100% 磁盘总流量**！
2. **推荐均衡二维分块策略**：
   在既可能按细胞切、也可能按基因切的 `Zarr / HDF5` 稠密或分块层中，优先设置方正均衡二维块（例如 **`(1024, 1024)`** 或 **`(2048, 2048)`**），将任一维度的最坏读取放大率控制在同一数量级；同时避免过碎小块（<100 KB）压垮网络对象存储与 Lustre 元数据服务器。
3. **`HDF5` 多进程锁与 `anndata` 字符串编码兼容性**：
   * `HDF5` 原生不支持多进程并发写入同一文件（易损坏 `H5F` 文件头），分布式大规模写入应选用每块对应独立文件对象的 **`Zarr`**（如空间 `SpatialData Zarr` 与 `tiledb`）；
   * 读取跨年度构建的老版 `.h5ad` 时谨防 `anndata` 版本差异引起的 `categorical / byte-string` 解码错误与 `raw` 层结构偏移，建议在流水线内显式锁死 `anndata` / `h5py` 主版本并保存转换校验摘要。

---

## 三、千万行表型、注释与统计表选型：`Parquet + DuckDB / Polars`

面对 GWAS 全基因组关联汇总结果（1,000 万行 SNP）、多中心单细胞临床元数据或全队列质控表时，**立刻淘汰 `.csv` 与 `pandas.read_csv()`**，拥抱现代列式架构（Columnar Storage）：

| 操作场景 | 传统行式文本（`CSV / gzip`） | 列式二进制架构（`Parquet + DuckDB / Polars`） |
|---|---|---|
| **仅读取 200 列中的 3 列**（如 `rsid, beta, pval`） | 必须从头到尾顺序扫描并解析整行 200 列 | **列投影下推（Projection Pushdown）**：仅跳过其余 197 列直接解码目标 3 列字节流 |
| **过滤 `pval < 5e-8` 或特定患者** | 先在内存中膨胀创建千万行全表，随后丢弃 99.9% | **谓词下推（Predicate Pushdown）**：利用页块 `min/max` 统计直接跳过整块无关磁盘页 |
| **类型与缺失值保真** | `Sample_ID "0012"` 或基因 `"MARCH1"` 易被误猜破坏 | 严格静态 `Schema`（`Utf8 / Int64 / Float64`）写入文件页脚，零丢失前导零 |

```python
import duckdb
import polars as pl

# 1. Polars 惰性扫描：仅读取 3 列并下推条件，几乎零内存瞬时过滤千万行 GWAS 汇总表
sig = (
    pl.scan_parquet("gwas_summary_10M.parquet")
    .filter((pl.col("p_value") < 5e-8) & (pl.col("maf") >= 0.01))
    .select(["snp_id", "chr", "pos", "beta", "p_value"])
    .collect()
)

# 2. DuckDB 直接在磁盘上跨表 SQL Join 百万单细胞注释与病人临床终点，不溢爆内存
res = duckdb.sql("""
    SELECT c.patient_id, c.cell_type, COUNT(*) AS n_cells, AVG(c.isg_score) AS mean_isg
    FROM 'cell_metadata.parquet' AS c
    JOIN 'patient_outcomes.parquet' AS p USING (patient_id)
    WHERE c.qc_pass = TRUE
    GROUP BY 1, 2
""").pl()
```

---

## 延伸阅读（公共基座关键词卡）

* [稀疏矩阵 CSR_CSC 切片与 HDF5 分块瓶颈](../../关键词库/生信工程与数据库/稀疏矩阵CSR_CSC切片与HDF5分块瓶颈.md)
* [列式存储 Parquet 与 DuckDB_Polars 零拷贝查询](../../关键词库/生信工程与数据库/列式存储Parquet与DuckDB_Polars零拷贝查询.md)
* 跨专题实战：[空间多模态架构 SpatialData Zarr 与患者级队列检验](../../关键词库/空间与多模态/空间多模态架构SpatialData_Zarr与患者级队列检验.md)
