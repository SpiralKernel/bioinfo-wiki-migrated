---
title: "11. 生物基础模型与 Transformer 应用 · 专题导航"
topic: "11-生物基础模型与Transformer应用"
updated: "2026-12-21"
---

# 专题十一：生物基础模型与 Transformer 应用

本专题沿着“**生物序列 Attention 与分词工程（`1-mer / 6-mer / BPE` + `RoPE / Hyena / LoRA`）→ DNA 基因组调控大模型（`Enformer / Borzoi / Nucleotide Transformer / Evo 2` 与个体 eQTL 符号失效真相）→ RNA 语言模型与剪接预测（`SpliceAI / Pangolin / RiNALMo`）→ 单细胞基础模型实证基准（`Geneformer / scGPT` vs 线性基线）→ 跨模态对齐（`ESM3 / ChemBERTa-SELFIES / UNI-CONCH-BLEEP`）→ 防泄漏切分、可解释性边界与主动学习闭环 → `LoRA / QLoRA` 参数高效微调实战**”的严格科学路线，共分为 **7 篇核心长文**，配套 18 张关键词卡片与 18 张出版级 SVG 配图。

> **与全库其他专题的衔接边界**：本专题聚焦于 **Transformer 架构在跨模态生命数据中的表征学习、缩放规律、零样本真实上限与工程防泄漏评测**。蛋白结构折叠物理度量及分子动力学实操详见 [专题八 · 蛋白质结构预测与功能设计](../08-蛋白质结构预测与功能设计/README.md)；顺式调控湿实验足迹与剪接定量实测详见 [专题七 · 转录调控网络剪接与因果推断](../07-转录调控网络剪接与因果推断/README.md)；空间组学物理分辨率与队列统计护栏详见 [专题十 · 空间组学与单细胞多模态整合](../10-空间组学与单细胞多模态整合/README.md)。

---

## 长文阅读主线（7 篇）

| 序号 | 篇目 | 核心解决的问题 | 状态 |
|---:|---|---|---|
| 01 | [生物序列 Transformer 核心机理、Tokenizer 与长上下文](01-生物序列Transformer核心机理Tokenizer与长上下文.md) | `O(L²)` 内存瓶颈（`1,024→16,384` `256×` 膨胀）与 `FlashAttention / Hyena`；`1-mer / 6-mer / BPE` 遇 1 bp indel/SNP 移码破坏；`RoPE` 外推与 `LoRA`（`16.78M→65.5K` `256×` 降参） | **已完成（3 张配图）** |
| 02 | [DNA 基因组语言模型与顺式调控预测：`Enformer / Borzoi` 与 `Evo`](02-DNA基因组语言模型与顺式调控预测Enformer与Evo.md) | `Enformer`（`196,608 bp → 128 bp bin, 5,313 轨道`）vs `Borzoi`（`524,288 bp → 32 bp bin`）vs `Evo 2 / AlphaGenome`（`1 Mb` 单碱基）；**个体 eQTL 预测符号反转（Sasse / Huang 2023）陷阱** | **已完成（3 张配图）** |
| 03 | [RNA 语言模型、剪接调控与结构预测：`SpliceAI` 与 `RiNALMo`](03-RNA语言模型剪接调控与结构预测SpliceAI与RiNALMo.md) | `SpliceAI`（`±5,000 nt` 共 `10,000 nt` 窗）与 `Pangolin` 四组织；4 字母低信息熵（`2 bits` vs `4.32 bits`）引起的 RNA 共变困境；`RNA-FM / RiNALMo` 与 `rMATS` 边界 | **已完成（3 张配图）** |
| 04 | [单细胞基础模型（scFM）解剖与现实基准：`Geneformer` 与 `scGPT`](04-单细胞基础模型scGPT与Geneformer零样本基准真相.md) | `Geneformer` 秩排序编码（`2,048 / 4,096`, `Genecorpus-30M`）vs `scGPT`（`51` 分箱）；**Kedzierska 2025 与 Ahlmann-Eltze 2025 实证基准：零样本与扰动预测常逊于 `scVI` 与简单线性基线** | **已完成（3 张配图）** |
| 05 | [跨模态生物大模型：分子图–蛋白交互、病理图像与 `ESM3`](05-跨模态生物大模型分子图病理图像与ESM3对齐.md) | `ESM3` 序列/结构/功能统一 Token；分子 `SMILES` 语法脆弱性 vs `SELFIES` 恒有效生成（`ChemBERTa / MolFormer`）；计算病理 `UNI / CONCH` 与 H&E 映射 `BLEEP / HisToGene` 极限 | **已完成（3 张配图）** |
| 06 | [生物大模型防泄漏评测、可解释性陷阱与主动学习闭环](06-生物大模型防泄漏评测可解释性陷阱与湿实验闭环.md) | `MMseqs2 ≤30%` 蛋白聚簇、染色体 `Chr` 留出与患者级隔离；**`Attention ≠ Explanation`（Jain & Wallace 2019）梯度与反事实扰动正交校准**；主动学习接轨湿实验闭环 | **已完成（3 张配图）** |
| 07 | [生物大模型微调：`LoRA`、`QLoRA` 与参数高效迁移实战](07-生物大模型微调LoRA_QLoRA与参数高效迁移实战.md) | `Linear Probe / Adapter / LoRA (ΔW=BA)` 与 `QLoRA (NF4)` 在 `ESM-2 / Nucleotide Transformer` 的显存与过拟合权衡；`<500` 样本冻结 vs `query/value` 注入；`MMseqs2 30%` 防泄漏与 `peft` 实战 | **已完成** |

---

## 本专题配套关键词库（18 张词卡）

* **架构机理与分词（第 01 篇）**：[Transformer 自注意力与 FlashAttention 亚二次复杂度](../关键词库/生物大模型/Transformer自注意力与FlashAttention亚二次复杂度.md) ｜ [生物序列分词 1-mer_k-mer 与 BPE 移码突变敏感性](../关键词库/生物大模型/生物序列分词1mer_kmer与BPE移码突变敏感性.md) ｜ [位置编码 RoPE 外推与低秩微调 LoRA 原理](../关键词库/生物大模型/位置编码RoPE外推与低秩微调LoRA原理.md)
* **DNA 基础大模型（第 02 篇）**：[基因组调控模型 Enformer 与 Borzoi 长窗预测](../关键词库/生物大模型/基因组调控模型Enformer与Borzoi长窗预测.md) ｜ [个人基因组 eQTL 符号反转与跨基因评估陷阱](../关键词库/生物大模型/个人基因组eQTL符号反转与跨基因评估陷阱.md) ｜ [DNA 长程大模型 Nucleotide Transformer 与 Evo 2 架构](../关键词库/生物大模型/DNA长程大模型NucleotideTransformer与Evo2架构.md)
* **RNA 与剪接预测（第 03 篇）**：[剪接预测网络 SpliceAI 万碱基窗与 Pangolin 组织特异](../关键词库/生物大模型/剪接预测网络SpliceAI万碱基窗与Pangolin组织特异.md) ｜ [RNA 语言模型 RiNALMo 与低字母熵共变瓶颈](../关键词库/生物大模型/RNA语言模型RiNALMo与低字母熵共变瓶颈.md) ｜ [RNA 结构调控预测与湿实验 rMATS 边界对比](../关键词库/生物大模型/RNA结构调控预测与湿实验rMATS边界对比.md)
* **单细胞基础模型（第 04 篇）**：[单细胞编码 Geneformer 秩排序与 scGPT 表达分箱](../关键词库/生物大模型/单细胞编码Geneformer秩排序与scGPT表达分箱.md) ｜ [单细胞大模型零样本局限与 scVI 轻基线对比](../关键词库/生物大模型/单细胞大模型零样本局限与scVI轻基线对比.md) ｜ [单细胞扰动预测线性基线优势与分布外泛化](../关键词库/生物大模型/单细胞扰动预测线性基线优势与分布外泛化.md)
* **跨模态生物对齐（第 05 篇）**：[多模态蛋白生成模型 ESM3 序列结构功能对齐](../关键词库/生物大模型/多模态蛋白生成模型ESM3序列结构功能对齐.md) ｜ [化学语言模型 ChemBERTa 与 SMILES_SELFIES 表征](../关键词库/生物大模型/化学语言模型ChemBERTa与SMILES_SELFIES表征.md) ｜ [计算病理基础模型 UNI_CONCH 与 BLEEP 空间基因推断](../关键词库/生物大模型/计算病理基础模型UNI_CONCH与BLEEP空间基因推断.md)
* **评测防漏与实验闭环（第 06 篇）**：[生物大模型防泄漏切分 MMseqs30 与染色体留出](../关键词库/生物大模型/生物大模型防泄漏切分MMseqs30与染色体留出.md) ｜ [注意力权重非解释性与梯度归因校准边界](../关键词库/生物大模型/注意力权重非解释性与梯度归因校准边界.md) ｜ [微调不确定性校准与生物主动学习实验闭环](../关键词库/生物大模型/微调不确定性校准与生物主动学习实验闭环.md)

---

返回[知识库总览](../README.md) ｜ 返回[专题十导航](../10-空间组学与单细胞多模态整合/README.md) ｜ 进入[关键词库总目录](../关键词库/README.md)
