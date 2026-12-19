---
title: "生信代码 Git 边界与黄金集回归测试"
aliases: [".gitignore", "Git Boundary", "pytest", "Golden Fixture", "Regression Test"]
topic: "生信工程与数据库"
updated: "2026-12-17"
---

# 生信代码 Git 边界与黄金集回归测试

## 一句话本质

生信团队必须把 `Git` 严格限制于追踪纯文本分析代码、流程脚本、环境锁表与 KB 级微型测试固件，用 `.gitignore` 把 `.fastq.gz / .bam / .h5ad / work/` 彻底拒之门外；同时以 1 秒可跑完的合成黄金断言测试防范静默偏 1 bp 错或依赖升级行为漂移。

## 核心工程规则

1. **`Git` 代码 vs 数据的绝对防线**：
   * **可入库**：`.py / .R / .nf / Snakefile`、`environment.yml / renv.lock`、参数样表模板及 <1 MB 人工构造微型单元测试数据；
   * **严禁入库（写入 `.gitignore`）**：所有测序原始文件、比对二进制、中间件 `.sif` 镜像、`work/` 缓存以及含真实密钥 Token 的 `.env`。一旦提交数百 MB 二进制文件进入历史提交树，会永久拖垮协作者克隆仓库。
2. **用最小“黄金固件（Golden Fixtures）”抓住静默暗错**：
   * 针对坐标 `0-based ↔ 1-based` 转化、`CLR` 尺度不变性或基因 ID 去前导零校验编写独立 `pytest` / `testthat` 单元测试（耗时 `< 1 s`），大流程配合 `-profile test` 微型人工数据（数百条读段）端到端巡检。

## 关联概念与延伸阅读

* [Nextflow_DSL2 通道哈希缓存与 PublishDir](Nextflow_DSL2通道哈希缓存与PublishDir.md)
* [环境隔离与 Snakemake 断点续跑](环境隔离与Snakemake断点续跑.md)
* 跨章延伸：[生信代码工程化：Git 版本控制、Nextflow 与单元测试](../../00-公共基座/生信计算与工程规范/生信代码工程化Git版本控制、Nextflow与单元测试.md)
