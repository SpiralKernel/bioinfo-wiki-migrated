---
title: "容器化 Docker / Apptainer 与 HPC 存储边界"
aliases: ["Apptainer", "Singularity", "Docker", "GLIBC", "--containall", "Lustre"]
topic: "生信工程与数据库"
updated: "2026-12-17"
---

# 容器化 Docker / Apptainer 与 HPC 存储边界

## 一句话本质

`Apptainer`（原 `Singularity`）以无守护进程普通用户身份运行只读 `.sif` 不可变镜像，绕过超算严禁 `Docker` root 守护进程的安全红线；但必须通过 `--containall` 隔离宿主机 `$HOME` 隐形配置，并将零碎临时 I/O 从共享存储隔离到节点本地盘。

## 集群实战规范

1. **为什么不用 Conda 一路到底**：`Conda` 共享宿主机系统 `GLIBC` 与内核库，跨老旧服务器迁移依然频繁发生 ABI 冲突；容器封装完整用户态依赖链才能实现跨平台逐比特可复现。
2. **Apptainer 防渗漏与防爆盘必加参数**：
   * `export APPTAINER_CACHEDIR=/scratch/$USER/.cache`：严禁让镜像拉取与解压临时文件撑爆配额极小的 `$HOME`；
   * `apptainer exec --containall --bind /scratch/proj:/data image.sif ...`：开启 **`--containall`** 截断自动挂载的 `~/.Rprofile` 或 `~/.local/lib/python`，避免宿主机脏包暗中劫持容器内依赖。
3. **Lustre/GPFS 小文件防瘫**：严禁把十万级碎片临时文件直接写入共享并行目录，须挂载至节点本地 NVMe 临时区 `$TMPDIR`。

## 关联概念与延伸阅读

* [SLURM 资源调度线程超订与 Exit137 排查](SLURM资源调度线程超订与Exit137排查.md)
* [环境隔离与 Snakemake 断点续跑](环境隔离与Snakemake断点续跑.md)
* 跨章延伸：[容器化 Docker/Apptainer 与 HPC 集群（SLURM/I/O/内存基准）工程](../../00-公共基座/生信计算与工程规范/容器化Apptainer_Docker与HPC调度SLURM工程.md)
