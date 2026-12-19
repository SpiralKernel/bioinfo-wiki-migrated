---
title: "稀疏矩阵 CSR / CSC 切片与 HDF5 分块瓶颈"
aliases: ["CSR", "CSC", "COO", "HDF5 Chunking", "AnnData", "dgCMatrix"]
topic: "生信工程与数据库"
updated: "2026-12-17"
---

# 稀疏矩阵 CSR / CSC 切片与 HDF5 分块瓶颈

## 一句话本质

在含 95% 零值的十万级细胞表达矩阵上，稀疏压缩把内存压降 20 倍（`16 GB → 800 MB`），但 `CSR`（行切片快、按列基因极其缓慢）与 `CSC`（按列基因快、按行细胞慢）具有百倍速度不对称，而错误设定的 `(1, 20000)` HDF5 分块会在读取单个基因时强迫解压整份磁盘文件。

## 关键架构选型对照

1. **压缩方向匹配日常存取方向**：
   * **`CSR`**（`AnnData` 默认）：细胞为行时提取单颗细胞全基因耗时 $O(\text{nnz}_{\text{row}})$，但在循环逐基因扫描（列访问）时沦为全矩阵遍历 $O(\text{nnz})$；高频特征提取或基因建模须预转 `.tocsc()`。
   * **`CSC`**（R `Seurat dgCMatrix` 默认）：基因为行、细胞为列时按单细胞取全谱快（实质仍是按 CSC 列取），互操作转换 `h5ad ↔ Seurat` 时极易触发行列转置性能陷阱。
2. **HDF5 vs Zarr 二维分块防放大**：避免沿单个坐标方向极端拉伸（如 `1×20000`），应选用均衡方块（如 `(1024, 1024)`）；需要多进程分布式并发写入同一矩阵底座时，使用无单文件写入锁碰撞的 **`Zarr`**（如 `SpatialData`）。

## 关联概念与延伸阅读

* [列式存储 Parquet 与 DuckDB_Polars 零拷贝查询](列式存储Parquet与DuckDB_Polars零拷贝查询.md)
* [空间多模态架构 SpatialData Zarr 与患者级队列检验](../空间与多模态/空间多模态架构SpatialData_Zarr与患者级队列检验.md)
* 跨章延伸：[高通量矩阵存储架构：MTX/HDF5/AnnData、Zarr 与 Parquet/DuckDB](../../00-公共基座/格式与数据资源/大矩阵二进制存储与列式工程_HDF5_Zarr_Parquet.md)
