---
title: "GPU 混合精度 BF16 显存与零拷贝喂数"
aliases: ["BF16", "CUDA OOM", "FlashAttention", "WebDataset", "GPU-Util"]
topic: "生信工程与数据库"
updated: "2026-12-19"
---

# `GPU` 混合精度 `BF16` 显存与零拷贝喂数

## 一句话本质

生物大模型全参训练静态状态约为纯推理显存的 **`8–9` 倍**（`BF16` 保留 `8` 位指数防 `FP16` 梯度下溢，激活爆炸需 `FlashAttention / LoRA` 抑制）；而监控显示 `GPU-Util` 锯齿状跌落几乎总是百万小文件随机读取把显卡饿死所致，须将输入并箱为 `WebDataset / Zarr / Parquet` 配本地 `$TMPDIR` 预加载。

## 关联概念与延伸阅读

* [生物机器学习防泄漏同源切分与染色体留出](生物机器学习防泄漏同源切分与染色体留出.md)
* [容器化Docker_Apptainer与HPC存储边界](容器化Docker_Apptainer与HPC存储边界.md)
* 正文详解：[GPU加速计算、深度学习数据管线与基准防泄漏](../../00-公共基座/生信计算与工程规范/GPU加速计算、深度学习数据管线与基准防泄漏.md)
