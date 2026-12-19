---
title: "剪接定量工具 rMATS 与 MAJIQ 及 DEXSeq"
category: "调控与因果"
aliases: ["rMATS", "MAJIQ", "LSV", "LeafCutter", "DEXSeq", "SUPPA2", "IsoformSwitchAnalyzeR"]
updated: "2026-12-17"
summary: "rMATS-turbo 以二元经典事件为单位建模重复间 logit-normal 变异；MAJIQ (LSV) 可基于注释扩展捕捉隐匿多路分叉剪接，LeafCutter 专注于内含子切除聚类；DEXSeq 检测外显子计数箱相对基因体的交互用量变化。"
---

# 剪接定量工具 `rMATS` 与 `MAJIQ` 及 `DEXSeq`

## 一句话定义

剪接分析按定量粒度分为**二元事件模型（`rMATS`）**、**无参考局部剪接图（`MAJIQ` / `LeafCutter`）**与**外显子计数箱/亚型比例模型（`DEXSeq` / `SUPPA2`）**，各自擅长发现不同结构的转录后改写。

## 主流框架边界与避坑

| 工具代表 | 基本定量单位 | 独到优势 | **常见局限或误区** |
|---|---|---|---|
| **`rMATS-turbo`** | 5 类经典二选一事件 (`JC` / `JCEC`) | 有效长度 $\Psi$ 清晰、可解释性强（`-t paired` 指双端，配对设计用 `--paired-stats`） | 难处理同一供体分出 3+ 路复杂交叉剪接，依赖 GTF 注释模板（除非开 `--novelSS`） |
| **`MAJIQ` / `LeafCutter`** | `LSV` 分叉图 / 内含子剪切簇 | **`MAJIQ` 基于 GFF3 注释扩展未注释隐匿接点**；`LeafCutter` 不依赖完整转录本 | `LeafCutter` 只关注已切出内含子接点，对纯内含子滞留 `RI` 不敏感 |
| **`DEXSeq` / `SUPPA2`** | 外显子 Bin 负二项交互 / 转录本 TPM | `DEXSeq` 稳健抗基因总表达变动；`SUPPA2` 极快 | `SUPPA2` 严格依赖高质量参考转录组，在未充分注释物种易错配亚型 |

## 延伸阅读

* `rMATS` 完整命令行模板：[02. 可变剪接定量 rMATS 与等位特异表达 ASE · 第 2、4 节](../../07-转录调控网络剪接与因果推断/02-可变剪接定量rMATS与等位特异表达ASE.md)
* 关联词条：[可变剪接 PSI 计算与有效长度归一化](可变剪接PSI计算与有效长度归一化.md) · [计数丰度、TPM 与 CPM 区分](../转录组与多组学/计数丰度TPM与CPM区分.md)
