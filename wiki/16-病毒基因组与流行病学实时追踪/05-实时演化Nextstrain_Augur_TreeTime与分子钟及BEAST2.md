---
title: "实时演化追踪：Nextstrain / TreeTime 与 BEAST 2 动力学"
topic: "16-病毒基因组与流行病学实时追踪"
updated: "2026-12-19"
---

# `05｜实时演化追踪`：`Nextstrain / TreeTime` 与 `BEAST 2` 动力学

> **本篇定位**：光把一批病毒分类贴上“属于某某谱系”还远不够回答公共卫生最迫切的三个问题：“这场疫情究竟几号悄悄传入本地的？”、“病毒是一次引入多点扩散还是反复境外多次输入？”、“封控或疫苗是否真的压垮了它的有效传播再生数 $R_e$？”。本篇打通 **实时开源追踪标准 `Nextstrain (Augur + TreeTime)`** 与 **贝叶斯系统动力学引擎 `BEAST 2`** 的核心数理引擎与“分子钟陷阱”。

---

## 一、`Nextstrain` 开源生态：`Augur`、`TreeTime` 与 `Auspice` 实时协同

2018 年起由 Trevor Bedford 与 Richard Neher 团队在 *Bioinformatics* 正式推出的 **`Nextstrain`**（Hadfield 等 2018），彻底定义了现代病原体基因组实时监视系统的工程标准（图 16-05-1）：

![Nextstrain实时演化引擎架构：Augur筛选对齐构树加上TreeTime分子钟再到Auspice交互地图](assets/16-05-nextstrain-augur-treetime-clock.svg)

1. **`Augur` 后端分析工具集（模块化 Snakemake 流）**：
   * `augur filter` 按采样时间/地理权重亚采样去偏（防止某一测序强国百万条冗余重复株彻底淹没全球视图） $\to$ `augur align` $\to$ `augur tree` 调用 `IQ-TREE / FastTree` 算出初始最大似然替换速率进化树（以“每碱基替代数 `subs/site`”为枝长尺度）。
2. **`TreeTime`（Sagulenko 等, *Virus Evolution* 2018）注入“真实日历时间轴”**：
   * 替换率进化树只能告诉你“谁突变更多”，而 **`TreeTime`** 读取每一条采样毒株自带的精准 **采样日期标签（Collection Date）**，通过极大似然分子钟回归把冰冷的突变数换算成直观的 **真实日历时间进化树（Time-calibrated Tree / Timetree）**，同步推断每一个内部祖先节点的产生年月（`tMRCA`）、祖先氨基酸替变以及跨大洲/跨城市传播迁移轨迹（Ancestral Trait / Mugration Model）。
3. **`Auspice` 交互式前后端看板**：将带有时空、突变热图和地理传播飞线的 `.json` 渲染成全网可交互探索的实时流行仪表盘。

---

## 二、先做 **Root-to-Tip 回归**！别对“毫无时间信号”的乱数据硬跑分子钟！

拿到十条间隔不到一周采样的病毒或者一堆采样日期写错年份的混乱序列，就直接丢给时间树/分子钟软件是初学者最高发的硬伤——哪怕输入全是随机时间标签，贝叶斯或极大似然程序也总能强行硬吐出一颗“看似貌似挺好看”的时间树！必须先过 **Root-to-Tip 回归时间信号体检（`TempEst` / `TreeTime clock`）**（图 16-05-2）：

![分子钟时间信号验证：Root-to-Tip线性回归斜率r方与异常日期钟差离群点踢除](assets/16-05-root-to-tip-temporal-signal.svg)

1. **核心数学直觉**：
   * 把未加任何时间约束的常规最大似然（`ML`）树选出合理外群或最小残差置根后，测量树根到达每一个叶节点毒株的累计遗传距离 $d_i$（纵轴 Root-to-tip Divergence），对应该样本的真实采样时间 $t_i$（横轴 Sampling Date）做简单一元线性散点回归！
2. **三大诊断读数防坑法**：
   * **斜率 $k$**：直接对应估算的 **平均分子进化速率（`Substitution Rate`, 单位通常为 `substitutions/site/year`——如 SARS-CoV-2 经典约为 `~0.8×10^-3 ~ 1.1×10^-3`, 约每两周多出 1 个突变）**；若回归斜率是负数或几乎贴地平躺（$R^2 \approx 0$），说明采样时间跨度太短、累积突变太少（信息不足 `Insufficient Temporal Signal`），强行估算任何 `tMRCA` 起源日期皆毫无统计意义！
   * **离群噪点抓错（Clock Outliers）**：某些样本如果远远飞高落在回归拟合直线上方几倍标准差外（`Residual > 3–4 IQR`），常见仅有两种解释：① 数据库把“发病/采样日期”错录成晚了一两年的“论文录入或再测日期”；② 该患者体内发生了高度异常的超速演化（慢性感染加速或重组）或含大段未剪干净的测序错乱碱基！**`TreeTime` 与 `BEAST` 运行前务必剔除错录时钟离群样本！**

---

## 三、`BEAST 2`（Bouckaert 等 2014）贝叶斯系统动力学：从进化树反演 $N_e(t)$ 与 $R_e(t)$

虽然 `TreeTime` 快到几分钟搞定十万条树，但当论文需要严密给出含 **95% 最高后验密度置信区间（`95% HPD`）** 的流行动力学参数推断、整合严格 vs 宽松对数正态分子钟（Relaxed Molecular Clock）与精确疫病参数变化时，全球金标准仍是 **`BEAST 2`**（Bouckaert 等, *PLoS Computational Biology* 2014）（图 16-05-3）：

![BEAST 2贝叶斯动力学模型对比：溯祖天际线反推Ne(t)与出生死亡模型推断有效再生数Re(t)](assets/16-05-beast2-skyline-ne-and-re.svg)

| 核心动力学模型族 | 底层统计学原理与输出核心物理量 | 常见误用盲区与采样偏倚警戒 |
|---|---|---|
| **1. 溯祖非参数天际线模型<br>（`Bayesian Skyline / Skygrid`）** | 假定群体只是庞大感染池里的一小撮随机微弱采样，通过树内分支合并聚集的快慢反推 **有效种群规模随时间轨迹 $N_e(t)$**（在传染病里大致正比于流行期活跃感染总人数规模变化趋势） | **`N_e(t)` 绝不是简单直接等于真实流行病学“每日确诊病例绝对人数”！** 它同时受到世代间隔与传播异质性（超级传播者导致方差加大进而压低表面 `N_e`）复合缩放 |
| **2. 生死天际线模型<br>（`Birth-Death Skyline, BDSKY`）** | 显式参数化每一个被感染病人“传染出下一个病人（Birth $\lambda$）”、“康复/死亡退出传播链（Death $\delta$）”以及**“患者被抽中测序入库比例（Sampling Proportion $\psi$）”**，直接输出公共卫生最直观的关键指标——**分段有效再生数 $R_e(t)$**（>$1$ 爆发扩张；<$1$ 衰减受控） | **极其敏感于采样率突然大变！** 假如某周政府突然狂加免费测序使得入库量暴涨十倍，如果不把该时段采样比例参数 `Sampling Proportion` 设置为随时间分档变动，模型会误把“测得更多”假算成 **$R_e$ 虚假陡升！** |

---

## 关联关键词卡

* [实时演化Nextstrain_Augur与TreeTime时间树](../关键词库/病毒基因组与流行病/实时演化Nextstrain_Augur与TreeTime时间树.md)
* [分子钟时间信号RootToTip线性回归检验](../关键词库/病毒基因组与流行病/分子钟时间信号RootToTip线性回归检验.md)
* [BEAST2贝叶斯天际线有效种群Ne与再生数Re](../关键词库/病毒基因组与流行病/BEAST2贝叶斯天际线有效种群Ne与再生数Re.md)