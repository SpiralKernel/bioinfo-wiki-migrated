# 生信代码工程化：`Git` 版本控制、`Nextflow DSL2` 与流水线回归测试

> **本篇定位**：写过一段时间的生信同学往往拥有这样的目录：`deg_v1.R`、`deg_v2_final.R`、`deg_final_REVIEW_FIXED2.R`，三个月后彻底分不清哪一版代码跑出了论文图 3B；而手搓 Shell 循环面对数百例队列常常在断网重启后重头苦算。本篇建立贯穿小型课题到临床级大队列的三大工程防线：**`Git` 代码-数据物理边界、`Nextflow DSL2` 通道缓存语义与黄金测试集回归验证**。
>
> **前置衔接**：`Snakemake` 规则与 `Conda/renv` 底座见[环境隔离与 Snakemake 可复现工作流](环境隔离与Snakemake可复现工作流.md)；容器部署与集群调度见[容器化 Apptainer_Docker 与 HPC 调度 SLURM 工程](容器化Apptainer_Docker与HPC调度SLURM工程.md)。

---

## 一、`Git` 工程边界：管代码与配置文件，严禁把测序大数据塞进仓库

`Git` 的核心定位是追踪**纯文本源码、流程配置、依赖清单与轻量测试固件**，一旦把几百 MB 的 `.fastq.gz / .bam / .h5ad` 提交进 `.git` 历史库，即使后续 `git rm` 也无法缩减仓库体积，导致所有协作者克隆卡死（图 00-git-1）：

![Git 代码边界、Nextflow work 目录哈希缓存与黄金测试闭环](../assets/00-git-nextflow-and-pipeline-testing.svg)

```gitignore
# 标准生信仓库 .gitignore 必备防爆规则
*.fastq.gz
*.fq.gz
*.bam
*.bai
*.cram
*.vcf.gz
*.tbi
*.h5ad
*.rds
*.sif
work/
.snakemake/
results/
.env
```

1. **必须纳入 `Git` 追踪的四类文件**：① 分析脚本（`.py / .R / .sh`）；② 工作流骨架（`main.nf`, `nextflow.config`, `Snakefile`）；③ 环境锁定表（`environment.yml`, `renv.lock`, `Dockerfile`）；④ 参数样本清单及几 KB 大小的合成测试固件（`tests/fixtures/`）。
2. **禁止硬编码绝对路径与私钥 Token**：杜绝在脚本里写死 `/home/zhangsan/my_secret_dir/ref.fa`；一律抽离为外部 `params.yaml / config.yaml` 与相对路径，数据库访问凭据放入不被 `Git` 追踪的 `.env` 或集群密钥系统。

---

## 二、`Nextflow DSL2` 核心数据流、`work/` 哈希断点与 `publishDir` 陷阱

在临床大规模多组学队列（如 `nf-core/rnaseq`, `nf-core/sarek`, `nf-core/fetchngs`）中，`Nextflow DSL2` 依托**进程（Process）隔离 + 异步通道（Channel）**调度成为行业主力，与基于输出文件通配推导的 `Snakemake` 形成互补：

| 维度 | `Snakemake`（文件倒推 DAG） | `Nextflow DSL2`（通道驱动数据流） |
|---|---|---|
| **核心调度驱动** | 由终点预期输出文件路径逆向匹配输入文件规则 | 上游 `Channel` 发射数据元组自动触发下游 `Process` 并发消费 |
| **断点续跑核心机制** | 检查输出文件时间戳是否新于输入与规则变更 | 为每次任务计算“输入文件哈希 + 脚本正文 + 参数”的 32 位哈希并存入 **`work/xx/yyyyyy/`**，命中即靠 **`-resume`** 瞬间跳过 |
| **临床审计强项** | 原生与 Python 生态及本地集群高度契合 | 原生无缝衔接 `Apptainer/Docker/SLURM/AWS/GCP` 并直接输出 `-with-report` 与 `-with-trace` 计费审计表 |

```groovy
// Nextflow DSL2 最小规范进程示例：显式区分容器镜像与 publishDir 复制模式！
process FASTP_QC {
    tag "$meta.id"
    container 'quay.io/biocontainers/fastp:0.23.4--hadf994f_3'
    publishDir "${params.outdir}/qc", mode: 'copy'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("*.clean.fastq.gz"), emit: clean_reads
    path "*.json",                             emit: json

    script:
    """
    fastp -i ${reads[0]} -I ${reads[1]} \
      -o ${meta.id}_1.clean.fastq.gz -O ${meta.id}_2.clean.fastq.gz \
      -j ${meta.id}.fastp.json --thread ${task.cpus}
    """
}
```

> [!CAUTION]
> **`publishDir` 默认 `symlink` 模式引发的“三个月后死链空目录”灾难**：
> `Nextflow` 默认（不写 `mode:` 时）在输出目录里只创建指向 **`work/ab/cdef...`** 的软链接（Symbolic Link）！许多用户跑完流程删掉庞大的 `work/` 文件夹释放空间——或者被超算 30 天临时区自动清理脚本扫掉——最终归档文件夹里的几百个 `BAM/VCF` 结果文件会在一夜之间全部变成无指向的红字死链！对任何最终长期保存的核心产物，务必显式设为 **`mode: 'copy'`**（或同挂载点硬链接后单独验证实体文件）。

---

## 三、生信代码的最小回归测试：用“黄金微型固件（Golden Fixtures）”防暗错

生信代码很少报语法红错，最致命的都是**静默逻辑错**：坐标悄悄差了 1 bp、正负链反向互补漏做、或者某次升级 `pandas / Seurat / Signac` 后默认归一化参数突变。甚至无须跑动整个 50 GB 真实样本，**`20` 行以内的 `pytest` / `testthat` 黄金断言**就能守住科学底线：

```python
# tests/test_coords_and_stats.py（使用 < 1 秒即可跑完的确定性算例守卫逻辑不变性）
import math

def bed0_to_gff1(start0: int, end0: int) -> tuple[int, int]:
    """将 0-based 半开 BED 区间 [start0, end0) 精准转换为 1-based 闭区间 [start1, end1]。"""
    assert end0 >= start0 >= 0
    if end0 == start0:
        raise ValueError("1-bp minimum closed representation differs from 0-bp insertion.")
    return start0 + 1, end0

def test_exact_coordinate_conversion():
    # 对应第 10 位点单碱基 SNV：0-based [9, 10) 必须精确映射为 1-based [10, 10]
    assert bed0_to_gff1(9, 10) == (10, 10)

def test_clr_scale_invariance():
    # 组成翻倍或 3 倍放缩时两菌对数比差 ln(B/A) 必须保持精确恒定 ln(2)
    a1, b1, c1 = 0.2, 0.4, 0.4
    a2, b2, c2 = 0.1, 0.2, 0.7
    ratio_diff_1 = math.log(b1) - math.log(a1)
    ratio_diff_2 = math.log(b2) - math.log(a2)
    assert math.isclose(ratio_diff_1, ratio_diff_2, rel_tol=1e-12)
```

> [!TIP]
> 在大流程里配合 `-profile test` 运行极小人工合成测序集（如 `nf-core` 标准 `tiny.fastq.gz` 只含数百条读段），每次修改配置或升级工具后花 30 秒验证管道端到端畅通及校验关键数字（如 `VCF` 已知阳性突变检出率、总读段守恒）不滑坡。

---

## 延伸阅读（公共基座关键词卡）

* [Nextflow_DSL2 通道哈希缓存与 PublishDir](../../关键词库/生信工程与数据库/Nextflow_DSL2通道哈希缓存与PublishDir.md)
* [生信代码 Git 边界与黄金集回归测试](../../关键词库/生信工程与数据库/生信代码Git边界与黄金集回归测试.md)
* 前置回顾：[环境隔离与 Snakemake 可复现工作流](环境隔离与Snakemake可复现工作流.md) ｜ [容器化 Apptainer_Docker 与 HPC 调度 SLURM 工程](容器化Apptainer_Docker与HPC调度SLURM工程.md)
