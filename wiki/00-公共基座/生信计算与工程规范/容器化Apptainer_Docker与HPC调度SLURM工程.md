---
updated: "2026-12-30"
aliases: ["容器化 Docker / Apptainer 与 HPC 集群（SLURM / I/O / 内存基准）工程"]
---

# 容器、共享存储与集群作业调度

> 一段脚本在笔记本上运行正常，搬到集群却被终止。安装的软件可能完全相同，作业能用的内存却有上限。容器负责携带软件环境，调度器负责分配资源。把这两层分开，读错误日志就容易得多。

先分清程序是在启动前找不到环境，还是运行中超过了资源限额。两种情况都可能没有结果文件，排查时需要的证据却不同。

相关阅读　[用 Snakemake 管理环境和任务依赖](环境隔离与Snakemake可复现工作流.md) · [用 Git、Nextflow 和小样例保留分析过程](生信代码工程化Git版本控制、Nextflow与单元测试.md)

## 一、为什么同一套软件在集群上会遇到不同的限制

Conda 主要管理包及其依赖。容器还能把用户空间里的运行库和文件系统一起封装，但仍然要依赖宿主机的内核、硬件和必要的驱动。移到新机器时，先区分软件环境、运行权限与调度配额这三个问题。

| 维度 | `Docker`（开发机 / 云虚拟机） | `Apptainer / Singularity`（超算 HPC 首选） |
|---|---|---|
| **运行方式** | 常规服务由守护进程管理，也有 [Rootless 模式](https://docs.docker.com/engine/security/rootless/)。能否使用取决于本机和集群策略 | [Apptainer](https://apptainer.org/docs/user/latest/security.html) 通常按调用用户的身份运行，适合共享集群。权限边界仍取决于安装方式和挂载配置 |
| **镜像文件形态** | 由分层文件系统层叠加存储于宿主机内部池 | 打包为**单一只读不可变镜像文件（`.sif`）**，可直接像普通数据文件一样用 `rsync` 分发或版本归档 |
| **常用核心坑点** | 容器退出后若未 `--volume` 挂载数据盘，容器内新建数据随退出销毁 | 默认把容器 `/` 设为**完全只读**；许多临时写入 `/tmp` 或库缓存的工具需要搭配 `--bind` 与 `--writable-tmpfs` |

```bash
# 1. 将 Docker Hub / Biocontainers 镜像无 root 转拉为便携单一 .sif（切忌放在容量极小的 $HOME！）
export APPTAINER_CACHEDIR=/scratch/$USER/.apptainer_cache
export APPTAINER_TMPDIR=/scratch/$USER/.apptainer_tmp
apptainer pull bcftools_1.20.sif docker://quay.io/biocontainers/bcftools:1.20--h8b25389_0

# 2. 在作业内安全挂载外部数据卷并执行（--containall 防宿主机 ~/.Renviron 或 PYTHONPATH 污染容器！）
apptainer exec --containall --bind /scratch/project_a:/data \
  bcftools_1.20.sif bcftools stats /data/cohort.vcf.gz > /scratch/project_a/qc.txt
```

> [!CAUTION]
> **永远警惕隐藏的环境渗漏**：如果不加 `--containall`（或 `--cleanenv`），`Apptainer` 会把宿主机的 `$HOME` 目录及里面的 `.Rprofile`、`~/.local/lib/python...` 偷偷自动挂载并注入容器，导致明明换了纯净容器却还在加载宿主机里那个崩溃的旧版 R 包！

---

## 二、SLURM 资源调度核心陷阱与退出码诊病

![SLURM 线程超订与内存退出码及 Apptainer 只读隔离架构](../assets/00-hpc-slurm-memory-io-and-containers.svg)

### 1. `--ntasks`（`-n`）vs `--cpus-per-task`（`-c`）致命混用与线程超订

* **`--cpus-per-task=8`（简称 `-c 8`）**：向单颗节点申请 `8` 个物理核给**同 `1` 个共享内存多线程程序**（如 `STAR --runThreadN 8`、`bwa mem -t 8`）；
* **`--ntasks=4`（简称 `-n 4`）**：专为 `MPI` 跨节点并行设计！如果没用 `mpirun` 却错把申请核数写成了 `-n 8` 并执行普通串行脚本，`SLURM` 单纯划出了 8 个槽位但你的脚本只跑了 `1` 个进程（白白空耗 7 核配额），或者配合 `srun` 时同时起 `8` 份一模一样的程序把同一输出文件踩烂！
* **线程乘法超订（Oversubscription）**：用多进程脚本（如 `--cpus-per-task=16` 下 Python `ProcessPool(workers=16)`）而未限制底层数值库线程环境变量时，每个 Python 进程调用 NumPy/OpenBLAS 又默认再拉起 `16` 个线程 $\implies \mathbf{16 \times 16 = 256}$ 个线程在 `16` 个核上疯狂争抢上下文切换，算力反降为串行水平的十分之一！
  ```bash
  # 在一切多进程生信脚本开头显式封死底层线性代数库自动多线程膨胀：
  export OMP_NUM_THREADS=1
  export OPENBLAS_NUM_THREADS=1
  export MKL_NUM_THREADS=1
  ```

### 2. SLURM 经典死亡退出码速查与实测配额校准

提交作业前务必用小型测试集实测峰值内存与磁盘吞吐，跑完立即用 `sacct` 核查真实消耗：

```bash
sacct -j <JOBID> --format=JobID,JobName,State,ExitCode,Elapsed,ReqMem,MaxRSS
```

| 异常状态 / 退出码 | 底层系统本质含义 | 实战排雷与调优动作 |
|---|---|---|
| **`OUT_OF_MEMORY` / Exit `137`** | `128 + 9 (SIGKILL)`：进程触及 SLURM cgroup 内存上限被内核强杀 | 绝不能盲目喊“程序有 Bug”；查 `MaxRSS` 对照 `ReqMem` 并预留 **20%–30% 安全余量**（例如人参考基因组 `STAR` 索引常驻约 `32 GB` $\implies$ 申请 `--mem=44G`） |
| **`TIMEOUT` / Exit `140`** | 超出 `--time` 墙钟上限被强行中断 | 严防因默认壁钟 1 小时导致比对跑至 95% 被砍；对长任务优先拆分按染色体并发并配置断点续跑 |
| **`BrokenPipe` / 静默死锁** | 下游异常断流或底层多进程共用只读缓存文件碰撞 | 将临时目录定向至每节点独立高速本地盘 `$TMPDIR` 并查首条上游 `stderr` 报错行 |

---

## 三、文件系统 I/O 与 Lustre / GPFS 元数据（Metadata）雪崩

共享集群中，`Lustre / GPFS` 并行存储极擅长顺序吞吐几个几十 GB 的大文件，但对**十万级零碎小文件（`stat / open / unlink` 元数据请求）极度脆弱**：
1. **禁区一：禁止在 `$HOME` 运行高 I/O 流水线、放 Conda/Apptainer 缓存或解压散落测序文件**（`$HOME` 通常只有几十 GB 且直接关系全组登录节点卡顿）；
2. **禁区二：千万级小文件散落加速灾难**：若某工具产生数十万中间小片段（如早期 `Picard / Salmon` 大量分散 temp、单细胞百万碎片或全库 `rm -rf work/`），务必指定高速节点本地 NVMe 临时盘 **`--tmp $TMPDIR`** 或专属高速 **`/scratch`** 工作区，结束时打包（`.tar.zst` / `.zarr` 合理 chunk）并清理无用碎片。

---

## 延伸阅读（公共基座关键词卡）

* [容器化 Docker_Apptainer 与 HPC 存储边界](../../关键词库/生信工程与数据库/容器化Docker_Apptainer与HPC存储边界.md)
* [SLURM 资源调度线程超订与 Exit137 排查](../../关键词库/生信工程与数据库/SLURM资源调度线程超订与Exit137排查.md)
* 前置回顾：[环境隔离与 Snakemake 可复现工作流](环境隔离与Snakemake可复现工作流.md)
