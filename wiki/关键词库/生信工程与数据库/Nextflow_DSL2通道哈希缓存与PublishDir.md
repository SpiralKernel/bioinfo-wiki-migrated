---
title: "Nextflow DSL2 通道哈希缓存与 PublishDir"
aliases: ["Nextflow", "DSL2", "-resume", "publishDir", "nf-core"]
topic: "生信工程与数据库"
updated: "2026-12-17"
---

# Nextflow DSL2 通道哈希缓存与 PublishDir

## 一句话本质

`Nextflow DSL2` 基于异步通道（`Channel`）驱动隔离进程（`Process`）执行，借助“输入+脚本+参数”SHA 哈希落户 `work/` 目录实现 `-resume` 秒级断点跳过；但默认 `publishDir` 采用软链接，一旦集群临时盘被清除，最终成果目录将整批变死链。

## 核心工程规则

1. **`-resume` 与 `work/` 哈希隔离**：每次调用独立沙盒目录运行，任何中间任务失败修复脚本或加大 `--mem` 重投加 `-resume` 即可精确跳过已完成上游节点，无需从头重算百例队列。
2. **`publishDir mode: 'copy'` 保护最终产物**：未显式配置 `mode` 时，输出文件夹里往往只有指向 `work/xx/...` 临时缓存区的软链接（`symlink`）；若事后清理 `work/` 省盘空间或遭超算定时扫盘清除，结果文件瞬间全数失效！交付物归档务必设为 **`publishDir ..., mode: 'copy'`**。
3. **临床可审计追踪**：常规挂接 `-with-report`、`-with-trace` 与 `-with-timeline`，自动产出逐样本精确 CPU/RSS 峰值消耗表以供复盘优化与论文方法材料留档。

## 关联概念与延伸阅读

* [SLURM 资源调度线程超订与 Exit137 排查](SLURM资源调度线程超订与Exit137排查.md)
* [生信代码 Git 边界与黄金集回归测试](生信代码Git边界与黄金集回归测试.md)
* [环境隔离与 Snakemake 断点续跑](环境隔离与Snakemake断点续跑.md)
* 跨章延伸：[生信代码工程化：Git 版本控制、Nextflow 与单元测试](../../00-公共基座/生信计算与工程规范/生信代码工程化Git版本控制、Nextflow与单元测试.md)
