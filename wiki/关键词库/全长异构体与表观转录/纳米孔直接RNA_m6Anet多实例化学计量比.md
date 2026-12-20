---
title: "纳米孔直接 RNA m6Anet 多实例化学计量比"
aliases: ["m6Anet", "Hendra 2022", "MIL", "Multiple Instance Learning", "Stoichiometry"]
topic: "全长异构体与表观转录"
updated: "2026-12-19"
---

# 纳米孔直接 RNA `m6Anet` 多实例化学计量比

## 一句话本质

`m6Anet`（Hendra & Göke, *Nat Methods* 2022）用 **多实例学习（`MIL`）** 破解 `ONT DRS` 只有位点标签、缺失单读段真值的痛点：以基因组 `DRACH` 位点作包（Bag）、穿透单分子读段作实例（Instance），仅靠位点真值训练即可反推出单读段修饰概率并输出无抗体偏倚的绝对修饰百分比 **`Stoichiometry`**。

## 关联概念与延伸阅读

* [表观转录组MeRIPseq抗体富集与输入偏倚](表观转录组MeRIPseq抗体富集与输入偏倚.md)
* [Dorado原生RNA修饰基序DRACH与假尿嘧啶](Dorado原生RNA修饰基序DRACH与假尿嘧啶.md)
* 正文详解：[表观转录组：`MeRIP-seq` 偏倚与 `Nanopore m6Anet` 单分子](../../17-全长异构体与表观转录组/05-表观转录组MeRIPseq峰调用与Nanopore直接RNA_m6A单分子.md)