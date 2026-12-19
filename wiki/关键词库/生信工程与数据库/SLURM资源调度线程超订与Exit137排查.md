---
title: "SLURM 资源调度线程超订与 Exit 137 排查"
aliases: ["SLURM", "--cpus-per-task", "--ntasks", "Exit 137", "OMP_NUM_THREADS", "sacct"]
topic: "生信工程与数据库"
updated: "2026-12-17"
---

# SLURM 资源调度线程超订与 Exit 137 排查

## 一句话本质

SLURM 作业最常见的算力崩盘源自错把多线程 `--cpus-per-task` (`-c`) 写成分布式 `--ntasks` (`-n`)、多进程嵌套未锁定 `OMP_NUM_THREADS=1` 引发乘法级线程超订抢核，以及忽略 `sacct` `MaxRSS` 实测导致进程触及内存上限被 `SIGKILL (Exit 137)` 强杀。

## 核心诊断速查

1. **`-c` vs `-n` 分清再提交**：共享内存单节点工具（`STAR / BWA / fastp`）只用 `--cpus-per-task=N`（`--ntasks=1`）；错写 `-n 16` 会导致 `srun` 重复启动 16 份同程序踩踏写烂同一文件。
2. **多进程乘法线程超订防线**：若 `16` 个子进程各开底层 OpenBLAS `16` 线程 $\implies 256$ 线程疯狂抢核，脚本头部必须写死 `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1`。
3. **`Exit 137` 与 `Exit 140` 诊病**：运行 `sacct -j <JOBID> --format=JobID,State,ExitCode,ReqMem,MaxRSS`。`137 = 128 + 9 (OOM SIGKILL)`，对照实测 `MaxRSS` 预留 `20%–30%` 缓冲重投；`140 / TIMEOUT` 则是墙钟超时，须适当放宽 `--time` 或按染色体拆批并发。

## 关联概念与延伸阅读

* [容器化 Docker_Apptainer 与 HPC 存储边界](容器化Docker_Apptainer与HPC存储边界.md)
* [Nextflow_DSL2 通道哈希缓存与 PublishDir](Nextflow_DSL2通道哈希缓存与PublishDir.md)
* 跨章延伸：[容器化 Docker/Apptainer 与 HPC 集群（SLURM/I/O/内存基准）工程](../../00-公共基座/生信计算与工程规范/容器化Apptainer_Docker与HPC调度SLURM工程.md)
