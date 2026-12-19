---
title: "FLAG 位运算与 CIGAR 和索引压缩"
category: "生信工程与数据库"
aliases: ["SAM FLAG", "CIGAR", "soft clip", "hard clip", "bgzip", "tabix", "CSI", "BAI"]
updated: "2026-12-16"
summary: "拆解 SAM FLAG 二进制位开关（99/147/256/2048）与 CIGAR S/H 截切对 SEQ 长度及 POS 的影响；bgzip 块压缩是 tabix 建索引的前提，大于 512 Mb 染色体须用 .csi 替代 .bai。"
---

# `FLAG` 位运算与 `CIGAR` 和索引压缩

## 一句话定义

**`FLAG`** 是把 12 个比对状态压缩成一个十进制整数的二进制位掩码，**`CIGAR`** 描述读段在参考序列上每一小段的比对操作（匹配/插缺/截切），而 **`bgzip` + `.csi/.tbi/.bai`** 则是支撑 TB 级文件秒级区间随机读取的压缩索引基础设施。

## 核心位标志与截切操作速查

| 指标 / 操作 | 关键数值与语义 | 实操最常踩的坑 |
|---|---|---|
| **常见主配对 `FLAG`** | **`99`** (`1+2+32+64`, 正向 R1) 与 **`147`** (`1+2+16+128`, 反向 R2) | `samtools view -F 2308`（排除未比对 `4` + 次级 `256` + 补充 `2048`）才是不重复主比对 |
| **截切 `S` vs `H`** | **`S`（软截切）** 在 `SEQ` 中**保留**碱基；**`H`（硬截切）** 从 `SEQ` 中**删去**碱基 | 第 4 列 `POS` 从参考**贴合起点**算起（不含左侧 `S`）；含 `H` 时 `length(SEQ)` 小于原读段真实全长 |
| **`bgzip` vs `gzip`** | `gzip` 为单流整文件压缩；**`bgzip`** 为定长独立块压缩（BGZF） | **普通 `gzip` 压完的 `.vcf.gz/.bed.gz` 直接喂给 `tabix` 必然报错** |
| **`.bai` vs `.csi`** | 传统 `.bai`/`.tbi` 区间分箱上限约 **512 Mb** | 麦类/两栖类/巨型基因组染色体超 512 Mb 时建 `.bai` 崩溃，须切 **`samtools index -c` / `bcftools index`（`.csi`）** |

## 高频误区与坑点

1. **把 CIGAR 里的 `M` 当作“100% 碱基匹配”**：传统 `M` 只表示“参考与读段各消耗对应长度”（alignment match），内部既含匹配也含 SNP 错配；精确区分错配需 `=/X` 或查看 `NM/MD` 标签。
2. **存了 `CRAM` 却清理掉了对应的参考基因组缓存**：`CRAM` 是基于参考差量的压缩格式，没有 MD5 精确匹配的原 FASTA 将无法解码恢复碱基序列（若需向 CRAM 内嵌入参考，编码时须显式加 `--output-fmt-option embed_ref=1`）。

## 延伸阅读

* 容器谱系与比对核查流水线：[高通量比对与变异格式全景](../../00-公共基座/格式与数据资源/高通量比对与变异格式全景.md)
* 关联词条：[SAM 与 BAM 及 CRAM](../变异与比对/SAM与BAM及CRAM.md) · [FASTA 与 FASTQ](../格式与质控/FASTA与FASTQ.md)
