---
title: "SCENIC 调控子 Regulon 与 AUCell 活性"
category: "调控与因果"
aliases: ["SCENIC", "pySCENIC", "Regulon", "AUCell", "cisTarget", "RSS"]
updated: "2026-12-17"
summary: "SCENIC 通过 cisTarget 富集（NES > 3.0）与前沿提取将 GRNBoost2 输出剪枝为候选 Regulon；离散 AUCell 恢复曲线在教学含端点求和（11/15=0.7333）、pySCENIC 0.12（8/15=0.5333）与 R AUCell（8/9=0.8889）间有别。"
---

# `SCENIC` 调控子 `Regulon` 与 `AUCell` 活性

## 一句话定义

**`Regulon`（调控子）**是经过顺式模体验证剔除间接关联后的“核心 TF + 直属靶基因团”，而 **`AUCell`** 则通过在每个单细胞内部对全部基因按表达量排序、计算 Regulon 在顶部排名中的曲线下面积来鲁棒定量调控子活性。

## `AUCell` 算例与使用红线

* **离散恢复曲线口径对照**（`10` 基因、`auc_threshold=0.50`、靶基因 `{1,2,4}`）：
  * **教学含端点求和**（前 5 名 `[1,2,2,3,3]`）：面积 **`11`**，除以 $5\times 3=15$ 得 **`0.7333`**（比理论可达 `12` 得 `0.9167`）；
  * **实际源码口径**：`pySCENIC 0.12.1 + ctxcore 0.2.0` 在零基截点 4 得积分 `8` $\implies$ **`8/15 = 0.5333`**；R `AUCell` 同积分除以可达面积 `9` 得 **`8/9 = 0.8889`**（不同软件绝对值不可直接混比；真实深度变化会改写零值并列打散，故只缓解而非绝对免疫深度差异！）。
* **三大实操防错**：
  1. **非模式生物严禁套用现成人/鼠 Feather 库**：须用 `create_cisTarget_databases` 为目标物种匹配构建 Feather v2 排名库；
  2. **稀疏 `GRN` 评测必报全集指标**：全集背景下合并报告 **`AUPRC`、`Precision@k` 与 `Early Precision Ratio (EPR)`**，勿仅凭 `AUROC` 下结论；
  3. **排序推断不等于物理结合或因果证明**：核心 TF 仍需配合 `Perturb-seq / CRISPRi` 与 `ChIP-seq / CUT&Tag` 验证。

## 延伸阅读

* `pySCENIC` 三步命令行模板与 `AUCell` 推导：[05. 基因调控网络推断 GRN 与单细胞 SCENIC 闭环 · 第 1、2、4 节](../../07-转录调控网络剪接与因果推断/05-基因调控网络推断GRN与单细胞SCENIC闭环.md)
* 关联词条：[基因调控网络 GRNBoost2 与 GENIE3](基因调控网络GRNBoost2与GENIE3.md) · [单细胞多组学 SCENIC+ 与 enhancer 调控](单细胞多组学SCENIC+与enhancer调控.md)
