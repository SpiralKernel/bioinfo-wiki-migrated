---
title: "复合体界面评估 ipTM 与构象异质性"
category: "结构与设计"
aliases: ["ipTM", "pTM", "ranking score", "AlphaFold-Multimer", "AF-Cluster", "MSA subsampling"]
updated: "2026-12-17"
summary: "AF2-Multimer 排序分按 0.8*ipTM + 0.2*pTM 加权（AF3 另加 +0.5*fraction_disordered - 100*has_clash）：即便单体 pTM=0.85，低界面 ipTM=0.25 仍仅得 0.370；低 MSA 子采样可产生备择构象假设。"
---

# 复合体界面评估 `ipTM` 与构象异质性

## 一句话定义

**`ipTM`（interface predicted TM-score）** 专精评估蛋白复合物**不同链之间结合界面的相对排布准确度**；而 **构象异质性采样（如 `MSA Subsampling` / `AF-Cluster`）** 则用于克服 `AlphaFold` 在全量深度比对下被锁死在单一晶体态的静态偏差。

## `ipTM` 算例陷阱与双构象唤醒

* **经典低界面置信陷阱**（**`AF2-Multimer` 公式**：$0.8 \times \mathrm{ipTM} + 0.2 \times \mathrm{pTM}$；注意 **`AF3` 另含 `+ 0.5×fraction_disordered − 100×has_clash`**）：
  * **低界面置信 A**：`pTM = 0.85`, `ipTM = 0.25` $\implies$ `AF2-Multimer` 综合仅 **`0.370`**（单体再漂亮也绝不代表界面结合可靠！）；
  * **高界面置信 B**：`pTM = 0.82`, `ipTM = 0.85` $\implies$ `AF2-Multimer` **`0.844`**（`ipTM > 0.8` 属高预测置信，`< 0.6` 界定为低置信；短肽可兼查跨链接触 `PAE` 与 `ipSAE`，而**是否真正物理结合始终需要独立湿实验证据！**）。
* **多构象假设探索**：对激酶等用 `ColabFold --max-msa 16:32`（`max-seq:max-extra-seq`）`--use-dropout` 或 `AF-Cluster` 仅能诱导模型生成多种备择构象假设，**无法确定真实构象热力学占据比例或自由能！**

## 延伸阅读

* `ColabFold` 子采样脚本与分数提取：[02. AlphaFold 原理与置信度 pLDDT 和 PAE 解构 · 第 3、4 节](../../08-蛋白质结构预测与功能设计/02-AlphaFold原理与置信度pLDDT和PAE解构.md)
* 关联词条：[AlphaFold2 演化矩阵 Evoformer 与 AF3 扩散](AlphaFold2演化矩阵Evoformer与AF3扩散.md) · [置信度 pLDDT 区间与 PAE 相对误差矩阵](置信度pLDDT区间与PAE相对误差矩阵.md) · [逆向折叠 ProteinMPNN 与 RFdiffusion 从头设计](逆向折叠ProteinMPNN与RFdiffusion从头设计.md) · [自洽筛选 scRMSD 与 DMS 高通量实验验证](自洽筛选scRMSD与DMS高通量实验验证.md)
