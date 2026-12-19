# 高通量矩阵存储架构：`MTX/HDF5/AnnData`、`Zarr` 与 `Parquet/DuckDB`

> **本篇定位**：当单细胞、空间组学和队列基因型矩阵从几千行膨胀到百万细胞、上亿条位点时，纯文本 CSV/TSV 不仅磁盘膨胀数倍，读取时更会让全节点内存瞬间崩溃。本篇从物理存储布局剖析稀疏矩阵 **`CSR` vs `CSC`** 切片相差百倍速度的本质、**`HDF5 / Zarr` 二维分块（Chunking）错配陷阱**，以及千万行表型与变异表格下 **`Parquet + DuckDB/Polars`** 列式下推查询的最佳工程选型。
>
> **前置衔接**：单细胞对象构建参看[专题四第 03 篇](../../04-转录组与多组学定量/03-单细胞转录组质控降维与聚类边界.md)；多模态空间底座参看[专题十第 06 篇](../../10-空间组学与单细胞多模态整合/06-空间蛋白组代谢组质谱成像与多模态临床转化闭环.md)。

---

## 一、从文本矩阵到压缩稀疏格式：`COO / CSR / CSC` 决定读写性能百倍落差

考虑一张百万级缩放前的单细胞示例矩阵：**$100{,}000$ 颗细胞 × $20{,}000$ 个基因**（总元素数 **$2 \times 10^9$**）：
- **稠密矩阵（Dense `float64`）**：固定占用 $2 \times 10^9 \times 8\text{ bytes} = \mathbf{16\text{ GB}}$，哪怕 95% 的位置都是 `0`；
- **稀疏矩阵（`5%` 非零密度，共 $10^8$ 个非零值）**：若采用 `float32`（4 字节）保存数值与 `int32`（4 字节）保存索引，配合行/列指针，仅需约 **`800 MB`**——内存压缩 **20 倍**！

然而，不同的稀疏压缩方向在下游截取特征时具有截然对立的计算复杂度（图 00-sparse-1）：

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
