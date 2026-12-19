---
title: "SuSiE 模型与 LD 匹配诊断"
category: "GWAS与Post-GWAS"
aliases: ["SuSiE", "SuSiE-RSS", "kriging_rss", "estimate_s_rss", "purity", "LD mismatch"]
updated: "2026-12-14"
summary: "SuSiE 将效应分解为 L 个单效应分量之和并分别为各信号构建高纯度可信集合；用汇总统计量跑 SuSiE-RSS 时必须用 kriging_rss 排查参考 LD 失配与符号翻转。"
---

# `SuSiE` 模型与 LD 匹配诊断

## 一句话定义

**`SuSiE`（Sum of Single Effects）**将关联区的多位点联合效应向量分解为至多 $L$ 个“每次只选 1 个位点承载效应”的稀疏单效应分量之和 $\boldsymbol{b} = \sum_{\ell=1}^L \boldsymbol{b}^{(\ell)}$，变量综合后验概率满足 $\mathrm{PIP}_j = 1 - \prod_{\ell=1}^L (1 - \alpha_{\ell j})$，并为每支可辨识的独立信号给出带有最小相关质检（**`Purity`**）的 95% 可信集合。

## `SuSiE-RSS` 运行前必须核查的三大质量门控

| 检查项 | 工具指标 / 公式 | 正常标准与危险阈值 | 失败后果 |
|---|---|---|---|
| **参考 LD 与 Z 一致性** | `estimate_s_rss(z, R, n)` | 接近 `0` 更佳，**无通用安全线（$s \approx 0.005$ 仍可出假 CS）** | 优化器把 LD 矛盾捏造成多枚反向虚假信号 |
| **个别位点方向/符号异常** | `kriging_rss(z, R, n)` | 观测 $Z$ 贴合条件预测对角线 | 符号反相或 Meta $N_j$ 异常的 SNP 爆出伪高 `PIP` |
| **可信集合信号纯度** | `CS Purity`（集合内成对 $|r|_{\min}$） | 默认 **`Purity >= 0.5`**（仅检 LD 紧密度，不检显著性） | 过滤没有足够紧密度支撑的弥散垃圾分量 |

## 高频误区与坑点

1. **以为参数 `L = 10` 就等于“找到了 10 个因果信号”**：`L` 只是设定的最大单效应容量上限，通常设为 `10` 足够；最后只有同时满足高纯度与明显非零后验方差的少数几个可信集合才是有效信号。
2. **拿不同祖源的外部面板跑 `susie_rss` 或忽视 Meta 样本量波动与收敛检查**：样本数较大或 Meta 混合队列（各 SNP $N_j$ 不均）若缺失精确同源 LD，应先跑 `kriging_rss` 排查离群或等位反向位点并检查 `fit$converged`；导出有符号 $r$ 时使用 PLINK 2 `--r-unphased square ref-based` 并按 `.unphased.vcor1.vars` 严格对齐顺序与等位方向，**精细定位严禁输入无符号 $r^2$！**

## 延伸阅读

* 完整代数推导与含诊断流程 R 代码模板：[04. 条件独立分解与贝叶斯精细定位（COJO 与 SuSiE） · 第 3、4 节](../../03-GWAS与Post-GWAS/04-条件独立分解与贝叶斯精细定位SuSiE.md)
* 关联词条：[精细定位 PIP 与可信集合 CS](精细定位PIP与可信集合CS.md) · [GWAS 结果 Harmonization 与 Meta 分析](GWAS结果Harmonization与Meta分析.md)
