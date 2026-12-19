---
title: "Tajima's D 与位点频率谱 SFS"
category: "群体遗传与选择"
aliases: ["Tajima D", "SFS", "Site Frequency Spectrum", "Fay and Wu H", "balancing selection"]
updated: "2026-12-14"
summary: "Tajima's D 比较 π（偏重中频）与 θW（对每个多态位点等权）的标准化差值；正值指示中频过剩，负值指示稀有单例过剩，但极易与种群扩张或瓶颈混杂。"
---

# `Tajima's D` 与位点频率谱 SFS

## 一句话定义

**位点频率谱（SFS）**统计样本中出现次数为 $1, 2, \dots, n-1$ 的多态位点分布；**`Tajima's D`** 则将同一区间算出的核苷酸多样性 $\pi$ 与 Watterson 估计量 $\hat{\theta}_W$ 之差按零模型方差标准化：$D = (\pi - \hat{\theta}_W) / \mathrm{SD}$。

## 符号含义、手算直觉与历史混杂表

* **$n=8, S=5$ 极简对比**（基于区间差异总数口径，恒定 $\hat{\theta}_W = 1.9284, \mathrm{SD} = 0.4252$）：
  * 5 个全为单例（`k=1`）$\implies \pi = 1.2500 \implies \mathbf{D = -1.595}$；
  * 3 个 `k=3` + 2 个 `k=4` $\implies \pi = 2.7500 \implies \mathbf{D = +1.932}$。

| `Tajima's D` 方向 | 直接频谱特征 | 自然选择可能解释 | **不能忽视的群体历史替代解释** |
|---|---|---|---|
| **明显负值（$D \ll 0$）** | 稀有单例（低频端）过剩 | 硬扫荡刚清零后新攒稀有突变；强净化选择 | **近期群体快速扩张**（全基因组整体左移！） |
| **明显正值（$D \gg 0$）** | 中频等位基因相对过剩 | **平衡选择**（杂合优势 / 负频率依赖） | **群体瓶颈收缩** 或 **不同亚群未拆分混合（Wahlund）** |

## 高频误区与坑点

1. **做过 `MAF >= 0.05` 或 `LD 剪枝` 后再去算 `Tajima's D`**：人为删光稀有单例会暴跌 $\theta_W$，生生把负 $D$ 区间伪造成假正值（看似平衡选择或瓶颈）。
2. **拿机械的 `|D| > 2` 当作硬显著门槛**：只要整个群体经历过强扩张或强瓶颈，全基因组经验均值本身就已离开 `0`，须同时区分**经验分位排序**与**中性历史模拟零分布（如 `msprime`）下的统计显著性**，高阶极化需求可结合 **`Fay and Wu's H`**。
3. **拿含大量缺失基因型的 VCF 硬跑 `vcftools --TajimaD`**：`vcftools` 在方差常数按总个体数计却在成对差异用非缺失拷贝数，存在大量掩蔽缺失时推荐改用 **`pixy --stats tajima_d`**，或低深度直接用 `ANGSD -doSaf` + `realSFS saf2theta` + `thetaStat`（注意 `thetaStat` 输出窗口总和，须除以 `nSites`）。

## 延伸阅读

* 完整手算、SFS 机制图与 `ANGSD thetaStat` 命令：[05. 自然选择信号扫描（上）：频谱检验与群体分化类方法 · 第 2、5 节](../../02-群体遗传与选择信号/05-自然选择信号扫描-频谱与分化篇.md)
* 关联词条：[核苷酸多样性 $\pi$ 与 Watterson $\theta_W$](核苷酸多样性pi与Watterson_theta.md) · [CLR 与 XP-CLR 扫荡检测](CLR与XP-CLR扫荡检测.md)
