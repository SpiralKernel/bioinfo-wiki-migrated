---
title: "共表达网络 WGCNA 与软阈值无尺度"
category: "调控与因果"
aliases: ["WGCNA", "soft threshold", "scale-free topology", "signed network", "unsigned network", "pickSoftThreshold"]
updated: "2026-12-17"
summary: "WGCNA 须以 VST/rlog 变换且 N >= 15–20 的全基因组高变矩阵构建；signed 网络在 β=6 下将 r=-0.9 压至 1.56e-8 避免正负拮抗混为一团，切勿拿预筛 DEG 子集或裸 TPM 构网。"
---

# 共表达网络 `WGCNA` 与软阈值无尺度

## 一句话定义

**`WGCNA`（加权基因共表达网络分析）**用幂次软阈值 $\beta$ 替代生硬相关截断，使基因连通度分布逼近少数枢纽主导的无尺度幂律，进而识别与临床表型高度协同的表达模块。

## `signed` vs `unsigned` 对比与预处理规范

* **$\beta = 6$ 核心区别**：对强负相关 $r = -0.9$，`unsigned`（$|r|^\beta = 0.5314$）仍连出半强边把拮抗基因混进一团；**`signed`**（$((1+r)/2)^\beta = \mathbf{1.56 \times 10^{-8}}$）将其近乎切断，保障同模块生物语义纯洁。
* **选幂原则**：`pickSoftThreshold` 应设 `corFnc = WGCNA::bicor` 与构网统一口径，在满足拟合度 $R^2 \ge 0.80\text{–}0.85$ 且平均连接度 $\langle k \rangle$ 合理的条件下**人工选最小 $\beta$**（注意软件 `powerEstimate` 仅判断 $R^2 > \text{cut}$ 而不代审连接度；小样本可参考官方 FAQ 建议 $\beta$）。

| 常见违规操作 | 为何严重失效 | 严谨工程规范 |
|---|---|---|
| **直接输原始 `TPM` / `Counts`** | 高表达或低方差异方差剧烈扭曲相关系数 | 使用 `DESeq2::vst()` / `rlog()` 稳定方差 |
| **仅取 `DESeq2` 差异基因（DEGs）构网** | 人为破坏全转录组相关性谱并导致循环选择 | 保留全基因组 top `5,000–15,000` 高变 MAD 基因 |
| **样本数仅 `n = 6–8` 硬画模块** | 小样本随机噪声大量制造虚假 $\lvert r \rvert > 0.85$ 连边 | 总样本数推荐 **`N >= 15–20`** 且先清离群样本 |

## 延伸阅读

* 软阈值手算与 `DESeq2 + WGCNA` 代码：[01. 共表达网络 WGCNA 与模块性状关联 · 第 1、4 节](../../07-转录调控网络剪接与因果推断/01-共表达网络WGCNA与模块性状关联.md)
* 关联词条：[拓扑重叠矩阵 TOM 与模块特征基因 ME](拓扑重叠矩阵TOM与模块特征基因ME.md) · [负二项离散度与 VST 变换](../转录组与多组学/负二项离散度与VST变换.md)
