---
title: "环境隔离与 Snakemake 断点续跑"
category: "生信工程与数据库"
aliases: ["Snakemake", "Conda", "renv", "set -euo pipefail", "DAG", "rerun-incomplete", "MRE"]
updated: "2026-12-16"
summary: "用 data_raw 只读隔离、按规则拆分 Conda/renv 锁环境，配合 Shell set -euo pipefail 与 Snakemake 逆向依赖图及 --rerun-incomplete 杜绝坏文件流入下游，在同版本确定性环境内实现可复现。"
---

# 环境隔离与 `Snakemake` 断点续跑

## 一句话定义

**可复现工程规范**通过“只读原始数据 + 按规则分仓隔离环境 + DAG 依赖与未完成标记清理”保证在同构锁定环境和确定性设置下重跑同一条生信流水线能得到一致可追责的结果，并能精确中断续跑。

## 四大工程护栏与故障排除核心

| 工程要素 | 核心操作或命令 | 解决的常见生产事故 |
|---|---|---|
| **Shell 严格安全头** | 脚本顶部 **`set -euo pipefail`**；删目录先用 `"${DIR:?}"` 判空 | 防止第一步报错后空文件悄悄流入下游、或未赋值变量展开删空系统目录 |
| **轻量独立锁环境** | `envs/qc.yaml` 与 `envs/align.yaml` 分别冻结确切版本号 | 彻底避免把所有生信软件塞入单一 Conda `base` 引发无限依赖冲突 |
| **DAG 反向拉取与断点续跑** | `rule all` 声明终产物；对 Snakemake 未完成标记加 **`--rerun-incomplete`** | 防止 OOM 强杀留下的几 KB 损坏产物骗过普通脚本；并搭配 `--sdm conda`（v8+）锁死环境 |
| **最小可复现报告（MRE）** | 汇总完整堆栈 + 命令/配置 + 环境版本 + 极小报错测试子集 + MD5 | 快速定位软件版本退化还是原始输入损坏 |

## 延伸阅读

* 标准项目树与完整 `Snakefile` 模板：[环境隔离与 Snakemake 可复现工作流](../../00-公共基座/生信计算与工程规范/环境隔离与Snakemake可复现工作流.md)
* 关联词条：[高通量比对与变异格式全景](../../00-公共基座/格式与数据资源/高通量比对与变异格式全景.md) · [FLAG 位运算与 CIGAR 和索引压缩](FLAG位运算与CIGAR和索引压缩.md)
