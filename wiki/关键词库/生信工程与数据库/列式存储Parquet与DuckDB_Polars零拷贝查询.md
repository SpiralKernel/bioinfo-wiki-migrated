---
title: "列式存储 Parquet 与 DuckDB / Polars 零拷贝查询"
aliases: ["Parquet", "DuckDB", "Polars", "Predicate Pushdown", "Projection Pushdown"]
topic: "生信工程与数据库"
updated: "2026-12-17"
---

# 列式存储 Parquet 与 DuckDB / Polars 零拷贝查询

## 一句话本质

千万行级 GWAS 汇总统计、单细胞细胞元数据与队列 QC 表格不应存为行式 `CSV`；列式二进制 `Parquet` 借助内置静态类型、**列投影下推**与**页统计谓词下推**，可让 `Polars / DuckDB` 在不加载全表内存的前提下秒级过滤并 Join。

## 核心机制与工程优势

1. **列投影下推（Projection Pushdown）**：同列值在磁盘上连续紧致编码；当 200 列表只查询 `["snp_id", "beta", "p_value"]` 这 3 列时，直接跳过其余 197 列字节流不解码，I/O 与内存直降数十倍。
2. **谓词下推（Predicate Pushdown）**：`Parquet` 行组页脚记录各列 `min / max` 极值，`filter(pl.col("p_value") < 5e-8)` 可在解压前整页跳过完全不满足条件的数据块。
3. **静态类型保真**：彻底杜绝 Excel/CSV 自动猜测类型导致的样本前缀零 `"0012"` 丢失或 `"MARCH1"` 日期篡改风险。

## 关联概念与延伸阅读

* [稀疏矩阵 CSR_CSC 切片与 HDF5 分块瓶颈](稀疏矩阵CSR_CSC切片与HDF5分块瓶颈.md)
* [样本表审计与 R/Python 差异陷阱](样本表审计与R_Python差异陷阱.md)
* 跨章延伸：[高通量矩阵存储架构：MTX/HDF5/AnnData、Zarr 与 Parquet/DuckDB](../../00-公共基座/格式与数据资源/大矩阵二进制存储与列式工程_HDF5_Zarr_Parquet.md)
