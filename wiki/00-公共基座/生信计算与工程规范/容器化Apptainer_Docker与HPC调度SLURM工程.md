# 容器化 `Docker / Apptainer` 与 HPC 集群（SLURM / I/O / 内存基准）工程

> **本篇定位**：分析流程在笔记本上跑得通，一搬上学校或医院超算（HPC）集群就报错：`Conda` 解析依赖卡死两小时、`Docker permission denied`、SLURM 刚跑五分钟被 `OUT_OF_MEMORY`（Exit Code **`137`**）强杀、或者上万个零碎临时文件把共享存储 Metadata 节点拖瘫。本篇系统建立跨机器环境一致性容器封装与 HPC 集群资源精细调度工程规范。
>
> **前置衔接**：本机多环境锁版见[环境隔离与 Snakemake 可复现工作流](环境隔离与Snakemake可复现工作流.md)；自动化编排与持续测试见[生信代码工程化：Git 版本控制、Nextflow 与单元测试](生信代码工程化Git版本控制、Nextflow与单元测试.md)。

---

## 一、`Docker` 与 `Apptainer / Singularity`：为何超算排斥 `Docker` 守护进程？

`Conda` 虽能隔离包版本，但底层仍共享宿主机的 Linux 内核 C 运行库（`GLIBC`）与系统路径，跨多年份旧系统或异构服务器迁移时经常触发动态库版本冲突；因此临床与大型队列生信正全面走向**容器化镜像（Containerization）**：

| 维度 | `Docker`（开发机 / 云虚拟机） | `Apptainer / Singularity`（超算 HPC 首选） |
|---|---|---|
| **权限安全模型** | 需要后台常驻 `root` 守护进程（Daemon），给普通用户开 Docker 等价于直接授予服务器整机 `root` 权限 | **无守护进程（Rootless）**：在集群内严格延续作业提交者本人的普通 UID/GID 权限运行，满足多租户隔离安全 |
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
