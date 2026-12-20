---
title: "临床功能证据：ACMG PS3 / BS3 与 OddsPath 贝叶斯校准"
tags: [ACMG, PS3, BS3, OddsPath, ClinGen]
topic: "20-CRISPR功能筛选与PerturbSeq"
updated: "2026-12-20"
---

# 临床功能证据：`ACMG PS3 / BS3` 与 `OddsPath` 贝叶斯校准

> **核心定位**：实验室测出的变异“失活分值”绝不能随口当作医学诊断结论；**ClinGen SVI 工作组（Brnich et al., 2019）** 制定了用确认已知致病与良性金标准对照换算 **`OddsPath`** 来量化校准 `ACMG PS3 / BS3` 临床证据强度的唯一通行标准。

## `OddsPath` 转换表与合规阈值

| 实测基准表现换算 **`OddsPath`** | 可赋予的 `ACMG/AMP` 临床功能准则强度 | 临床意义与适用要求 |
|---|---|---|
| **`OddsPath > 18.7`**（`PS3`） / `< 0.053`（`BS3`） | **`PS3_Strong` / `BS3_Strong`** | 极严验证高置信（需含足够正负对照且基本零跨界误判） |
| **`4.3 < OddsPath ≤ 18.7`** / `0.053 ≤ ~ < 0.23` | **`PS3_Moderate` / `BS3_Moderate`** | 存在少量灰区或对照数目有限，仅可按中等权重计分 |
| **`2.1 < OddsPath ≤ 4.3`** / `0.23 ≤ ~ < 0.48` | **`PS3_Supporting` / `BS3_Supporting`** | 仅支持弱辅助推论 |

## 实操避坑准则

* **验证集合独立充足性**：计算 `OddsPath` 的验证集绝对不能由筛选图谱自己划分界线后反手自证；应引入来自 `ClinVar`（无冲突断言 ≥2 星）及人群高频率独立良性参照（通常每侧建议 **至少 `≥ 11–12` 个**）。
* **灰区（Indeterminate）必须留白**：不要硬把全部连续得分为两半一刀切；处于同义正常线与无义致病线重叠中间的变异，临床判读必标为 `Indeterminate`，绝不赋予 `PS3` 或 `BS3`！

## 关联条目

* **主讲长文**：[05｜深层突变扫描：DMS / MAVE、Enrich2 与 ACMG 临床校准](../../20-CRISPR功能筛选与PerturbSeq/05-深层突变扫描DMS_MAVE_Enrich2与ACMG临床校准.md)
* **对称词卡**：[深层突变扫描DMS与MAVE变异效应图谱设计](深层突变扫描DMS与MAVE变异效应图谱设计.md) ｜ [多时间点随机效应回归Enrich2功能得分统计](多时间点随机效应回归Enrich2功能得分统计.md)
