---
title: "环境隔离与 Snakemake 可复现工作流"
topic: "00-公共基座"
subtopic: "生信计算与工程规范"
depth: "工程架构、环境锁定与调度排错"
updated: "2026-12-16"
---

# 环境隔离与 `Snakemake` 可复现工作流

> **本篇定位**：写了一段只跑在“自己当下笔记本桌面”的 200 行零散 shell 脚本，过半年重跑结果变了、换集群报错缺包、第 47 个样本中途断电全得从第 1 个重跑——这是生物信息科研最浪费生命的内耗。本篇整理目录隔离、环境锁定（`Conda/renv/uv`）、安全集群批处理与 `Snakemake` 断点续跑规范。
> **读完你将能**：① 搭建“原始只读 data + 环境锁文件 + 规则化产物 + 日志”四分隔离的项目树；② 编写严防未定义变量吞目录的安全 Bash 头部与 `Slurm` 脚本；③ 理解 **`Snakemake` 逆向目标依赖（DAG）、通配符 `{sample}`、`temp()` 与 `--rerun-incomplete` 断点续跑**，并写出能让人秒复现的报错信息。

---

## 1. 标准项目树与三大不可逆破坏防线

```text
project_root/
├── config/          # samples.tsv, config.yaml（显式参数配置与参考路径，禁止脚本里硬编码）
├── data_raw/        # 原始 FASTQ/表型只读区（chmod a-w 防误删！仅放软链接或原始归档）
├── envs/            # 每个工具的独立环境 YAML / renv.lock / uv.lock（禁止全塞进 base）
├── workflow/        # Snakefile 及 rules/*.smk（版本受 Git 管理）
├── scripts/         # 独立 R/Python 分析与制图脚本
├── results/         # 交付层输出（按步骤分 qc/, align/, counts/, figures/）
└── logs/            # 每条作业/样本独立标准输出与错误日志（排错命根子）
```

> **Linux 与集群作业三条保命守则**：
> 1. **Shell 脚本首行必加 `set -euo pipefail`**（遇到任何一步返回非零退出码、未定义变量、管道中间段崩溃立刻停机报错！绝不允许第 1 步崩溃了空文件继续流入第 2 步造假输出！）；
> 2. **绝不写出不带检查的 `rm -rf $WORK_DIR/*`**：如果 `$WORK_DIR` 忘了赋值，展开就是 `rm -rf /*`！应始终写 `"${WORK_DIR:?}"` 强制非空校验，或者只在脚本内操作局部 `mktemp -d`；
> 3. **永远不要把所有生信软件装进同一个全局 Conda `base`**：Conda 依赖冲突一碰就炸。原则是**按步骤拆轻量专环境**（如 `envs/qc.yaml` 仅放 `fastp/fastqc`、`envs/quant.yaml` 放 `star/subread`），并在配置文件锁定精确版本号（`star=2.7.11b` 而非不写版本）。

---

## 2. `Snakemake` 有向无环图（DAG）思维与断点续跑机制

传统 Bash 脚本按“时间顺序从上往下”死板执行；而 **`Snakemake` 从终端想要的结果反向推导（Pull-based DAG）**（详参 [环境隔离与 Snakemake 断点续跑](../../关键词库/生信工程与数据库/环境隔离与Snakemake断点续跑.md)）：

```mermaid
flowchart LR
  ALL["rule all<br/>声明最终想拿到的所有目标文件"] -.反向索取.-> QC["rule multiqc<br/>仅汇总显式传入的质控文件"]
  IDX["rule bwa_index<br/>生成 .0123/.bwt.2bit.64 等索引"] --> AL["rule bwa_align<br/>产出 align/{sample}.bam"]
  QC --> FP["rule fastp_trim<br/>产出 trimmed/{sample}_R1.fq.gz + json"]
  QC --> FL["rule samtools_flagstat<br/>产出 align/{sample}.flagstat"]
  FP --> AL
  AL --> FL
```

* **通配符与单方向约定**：`rule all` 列出全部样本的目标路径，中间规则只管把 `{sample}` 输入变成 `{sample}` 输出。**切勿在输入和输出里写完全无法互相确定的孤立通配符**！
* **避免半截假完结文件陷阱**：如果作业跑到一半被集群超内存杀掉（OOM Kill），系统里可能留下一个只有 `12 KB` 却名字叫 `S01.bam` 的坏文件，普通脚本误以为已完成而跳过！`Snakemake` 仅对它追踪记录的半截未完成产物（`incomplete` marker）可通过 **`snakemake --rerun-incomplete`** 自动触发重跑（且强烈建议下游关键步骤加 `samtools quickcheck` 兜底！）。
* **环境锁定（`--sdm conda`）与 `--executor slurm` 解耦**：在项目根目录执行，在笔记本上用 `snakemake --cores 4 --sdm conda`（Snakemake 8+ 推荐，旧版 7 为 `--use-conda`）先带 `--dry-run -n` 看执行计划；上集群切至 `--executor slurm --jobs 50 --sdm conda`（需安装官方 `snakemake-executor-plugin-slurm`），分析规则代码一行不用改！

---

## 3. 实战模板：最小完整 `Snakefile` 与可复现排错清单

```python
# --- workflow/Snakefile 骨架（从项目根目录执行：snakemake -s workflow/Snakefile --cores 8 --sdm conda） ---
import pandas as pd

configfile: "config/config.yaml"
SAMPLES = pd.read_csv(config["samplesheet"], sep="\t", dtype=str)["sample_id"].str.strip().tolist()
REF = config["reference_fasta"]
BWA_IDX = [f"{REF}.{ext}" for ext in ("0123", "amb", "ann", "bwt.2bit.64", "pac")]

rule all:
    input:
        expand("results/align/{sample}.sorted.bam.bai", sample=SAMPLES),
        "results/qc/multiqc_report.html"

rule bwa_index:
    input: REF
    output: BWA_IDX
    log: "logs/bwa_index.log"
    conda: "../envs/align.yaml"
    shell: "bwa-mem2 index {input} > {log} 2>&1"

rule fastp_trim:
    input:
        r1 = "data_raw/{sample}_R1.fq.gz",
        r2 = "data_raw/{sample}_R2.fq.gz"
    output:
        r1 = temp("work/trimmed/{sample}_R1.fq.gz"),   # 中间大 FASTQ 标 temp()，下游完成后自动清理！
        r2 = temp("work/trimmed/{sample}_R2.fq.gz"),
        json = "results/qc/fastp/{sample}.fastp.json",
        html = "results/qc/fastp/{sample}.fastp.html"
    log: "logs/fastp/{sample}.log"
    conda: "../envs/qc.yaml"
    threads: 4
    shell:
        "fastp -w {threads} -i {input.r1} -I {input.r2} "
        "-o {output.r1} -O {output.r2} -j {output.json} -h {output.html} > {log} 2>&1"

rule bwa_align:
    input:
        r1 = rules.fastp_trim.output.r1,
        r2 = rules.fastp_trim.output.r2,
        ref = REF,
        idx = BWA_IDX
    output:
        temp("work/align/{sample}.sam")
    log: "logs/align/{sample}_mem.log"
    conda: "../envs/align.yaml"
    threads: 8
    shell:
        "bwa-mem2 mem -t {threads} {input.ref} {input.r1} {input.r2} > {output} 2> {log}"

rule sort_index_bam:
    input: rules.bwa_align.output
    output:
        bam = "results/align/{sample}.sorted.bam",
        bai = "results/align/{sample}.sorted.bam.bai",   # 若含 > 512 Mb 巨型染色体请改为 .csi 并加 -c！
        stat = "results/qc/flagstat/{sample}.flagstat.txt"
    log: "logs/align/{sample}_sort.log"
    conda: "../envs/align.yaml"
    threads: 4
    shell:
        "(samtools sort -@ {threads} -o {output.bam} {input} "
        "&& samtools index {output.bam} "
        "&& samtools flagstat {output.bam} > {output.stat}) 2> {log}"

rule multiqc:
    input:
        fastp = expand("results/qc/fastp/{sample}.fastp.json", sample=SAMPLES),
        stats = expand("results/qc/flagstat/{sample}.flagstat.txt", sample=SAMPLES)
    output: "results/qc/multiqc_report.html"
    log: "logs/multiqc.log"
    conda: "../envs/qc.yaml"
    shell: "multiqc -f -n multiqc_report.html -o results/qc {input:q} > {log} 2>&1"
```

> **最小可复现报错（MRE）自检五件套**：排查 Bug 或向他人求助时，只提供这五样即可秒定位——① 报错原版英文终端完整堆栈（含退出码）；② 精确命令行/代码与实际配置文件；③ 工具与环境版本导出（`conda list` / `sessionInfo()`）；④ 提取出仅含出错样本/前 1,000 行却能稳定重现报错的**最小测试子集**；⑤ 你对输入文件行数/MD5 的自检结果。

---

## 4. 配套关键词与延伸阅读

* **本篇关联词卡**：[环境隔离与 Snakemake 断点续跑](../../关键词库/生信工程与数据库/环境隔离与Snakemake断点续跑.md) · [样本表审计与 R/Python 差异陷阱](../../关键词库/生信工程与数据库/样本表审计与R_Python差异陷阱.md)
* **跨专题衔接**：[03. 从核酸样本到 FASTQ](../../01-测序技术与基因组变异/03-从核酸样本到FASTQ.md) · [高通量比对与变异格式全景](../格式与数据资源/高通量比对与变异格式全景.md)
* **权威规范**：[Snakemake Official Documentation](https://snakemake.readthedocs.io/) · [nf-core Reproducibility Guidelines](https://nf-co.re/docs/contributing/guidelines)
