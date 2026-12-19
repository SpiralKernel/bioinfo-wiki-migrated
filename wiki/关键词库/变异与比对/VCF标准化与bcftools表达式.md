---
title: "VCF 标准化与 bcftools 表达式"
category: "变异与比对"
aliases: ["VCF", "bcftools norm", "bcftools filter", "Left-alignment", "基因型掩蔽", "+fill-tags"]
updated: "2026-12-04"
summary: "标准化通过左对齐与最简化统一重复区 Indel 坐标；bcftools 过滤须分清 FMT 与 INFO 层级，且 &（同一样本）与 &&（跨样本）逻辑截然不同。"
---

# VCF 标准化与 bcftools 表达式

## 一句话定义

**VCF 标准化（Normalization）**指在给定参考基因组下，对变异执行**左对齐（left-alignment）**与**最简化（parsimony）**以消除重复区的多坐标等价表示；在后续用 **`bcftools`** 过滤与基因型掩蔽时，必须严格区分“位点层操作”与“样本细胞格操作”，以及 `&`（同一样本同时满足）与 `&&`（允许不同样本各自凑齐条件）的逻辑边界。

## 高频命令与功能分工

| 操作目标 | 核心命令模板 | 关键注意点 |
|---|---|---|
| **校验 REF + 左对齐 + 拆多等位** | `bcftools norm -f ref.fa -c e -m -any -Ou in.vcf.gz \| bcftools sort -Oz -o norm.vcf.gz` | `-c e` 遇 REF 不匹配即停止；左对齐可能改 `POS`，事后务必重排建索引 |
| **样本层基因型掩蔽为 `./.`** | `bcftools filter -S . -e 'FMT/DP<8 \| FMT/GQ<20' -Ou in.vcf.gz \| bcftools +fill-tags -- -t AC,AN,AF` | 只将不达标样本设 `./.` 而保留整行；**掩蔽后必须重算 `AC/AN/AF`** |
| **按 `FILTER` 筛选通过位点** | `bcftools view -f PASS in.vcf.gz` | `FILTER=.` 表示未评估，**不等于 `PASS`** |

## 高频误区与坑点

1. **混用 `&` 与 `&&` 导致错放行大量不达标位点**：在 `FMT/DP>=8 && FMT/GQ>=20` 中，若样本 A 深度 3/质量 50、样本 B 深度 30/质量 8，A 凑齐了 `GQ`、B 凑齐了 `DP`，整行就会被错误放行！要求“至少有一只样本同时满足两条件”必须写单个 **`&`**（`FMT/DP>=8 & FMT/GQ>=20`）。
2. **拆多等位（`-m -any`）后仍用第 3 列 `ID` 当唯一键**：一条多等位记录拆成两行后共享原 `ID`；跨文件合并与去重须使用 `(组装版本, CHROM, POS, REF, ALT)` 五元组。
3. **随便运行 `-a`（原子化）拆散密码子 MNV**：将 `AC → GT` 拆成两条未定相 SNV 会导致下游注释错判蛋白氨基酸后果。
4. **把队列中掩蔽产生的 `./.` 强行填充成 `0/0`**：缺失表达“测量信息不足”，填成参考基因型会人为压低等位基因频率。

## 延伸阅读

* 标准化实例与 `bcftools` 实测反例：[07. 变异后处理、基准评估与功能注释实战 · 第 1、2 节](../../01-测序技术与基因组变异/07-变异后处理基准评估与功能注释.md)
* 关联词条：[SNV 与 Indel 与 MNV](SNV与Indel与MNV.md) · [GVCF 与联合分型](GVCF与联合分型.md)
