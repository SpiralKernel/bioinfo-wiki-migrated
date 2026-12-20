---
title: "TAD边界绝缘分数染色质环Loop与增强子ABC模型"
topic: "14-表观基因组与三维染色质架构"
updated: "2026-12-19"
---

# `05｜TAD` 边界绝缘、染色质环 `Loop` 与增强子 `ABC` 模型

> **本篇定位**：如果说 `A/B` 区室划分出细胞核里的“活性富人区 vs 静默郊区”，那么把目光聚焦到 `5 kb – 50 kb` 高分辨率后，真正的精准基因调控是在一个个 **`100 kb – 2 Mb` 的拓扑关联域（`TAD`）** 以及由 **`CTCF / Cohesin` 挤出锚定的染色质环（`Loop`）** 内完成的。本篇打通从 **`Insulation Score` 寻找 `TAD` 边界**、**`HiCCUPS / Mustache` 调用染色质环**到利用 **`ABC` 模型（Activity-by-Contact）** 彻底破解非编码 GWAS SNP 究竟调控哪个远端基因的终极方案。

---

## 一、`TAD` 拓扑关联域与 `Insulation Score` 边界定量

在 `Hi-C` 沿主对角线（`10–50 kb` bin 分辨率）上，可以肉眼看到一连串紧实高互作的“三角形亮块”——同一三角形内部任意两段序列高频互动，但跨过两个相邻三角形的接缝线则接触频次悬崖跌落。这一个个相对独立的调控单元称为 **拓扑关联域（`TAD`, Topologically Associating Domain，尺度多在 `100 kb – 2 Mb`）**（图 14-05-1）：

![TAD三角形自互作热图及滑窗Insulation Score局部极小值确定绝缘边界](assets/14-05-tad-insulation-score.svg)

1. **客观划界利器：`Insulation Score`（绝缘分数）**：
   * 在矩阵对角线正上方紧贴滑动一个边长为 $W$（如 `100–500 kb`）的小正方形（Diamond window），统计正方形内跨过中心坐标点左右两侧的全部交互接触总和，取 $\log_2(\text{该点跨界总接触} / \text{全染色体均值})$ 即得当前坐标点的 **绝缘分数 `Insulation Score`**。
   * **数学意义**：在 **TAD 内部**，左右两半互动极为频繁，菱形框内总和极高；**恰好滑到两个相邻 TAD 的交界隔离墙时**，左 TAD 几乎不跟右 TAD 说话，菱形框内瞬间跌空——因此 **`Insulation Score` 曲线的深谷局部极小值（Local Minima / 高 boundary strength）精准标定了 `TAD` 绝缘边界**！
2. **生物工程警示**：相比早期仅靠 `Directionality Index` 易受参数牵制，用多窗口尺度同时检查绝缘谷峰（如 `cooltools insulation`）并用边界强度过滤掉高稀疏噪音假谷，能稳健捕获跨发育阶段或分化中的真实 TAD 边界消融（TAD boundary disruption，常引发严重发育畸形或癌基因激活 *enhancer hijacking*）。

---

## 二、环挤出原理：反向收敛 `CTCF` 基序与染色质环 `Loop` 调用

驱动 `TAD` 和尖端强热点点对点相互作用（**染色质环 `Chromatin Loop`，尺度多在 `10–300 kb`**）的物理发动机被称为 **环挤出模型（Loop Extrusion）**（图 14-05-2）：

![Cohesin环挤出碰到反向收敛CTCF基序停驻成环及HiCCUPS对比Mustache算法](assets/14-05-ctcf-convergent-loop-mustache.svg)

1. **收敛对称规则（Convergent Motif Rule：`>--> ...... <--<`）**：
   * 环状复合体 **黏连蛋白（`Cohesin`）** 像滑轮一样不断把染色质纤维往两侧双向挤出形成环圈，直到两端各自撞上结合在 DNA 上的 **`CTCF`** 蛋白路障才刹停固定！
   * 只有当左侧 `CTCF` 基序朝右（正向 `+`）、右侧 `CTCF` 基序朝左（反向 `-`）构成 **头对头“反向收敛（Convergent）”** 构象时，才能高效卡住 `Cohesin` 在热图三角形顶点拉出亮眼的圆斑 `Loop`（俗称 **Corner Peak**）；同向或背向 `CTCF` 形成环的概率低几个数量级！（这是检验你调用出的染色质环是否生物真实的最硬核生信金验指标！）
2. **两大主流 Loop 召唤器：`HiCCUPS` vs `Mustache`**：
   * **`HiCCUPS`**（内嵌于 `Juicer` 套件）：拿每个像素点同时跟周边 4 个局部环圈背景模型（Donut/Horizontal/Vertical/Lower-left）作局部富集比较，精准但依赖高深度及特定 GPU 支持。
   * **`Mustache`**（Roayaei Ardakany 等, *Genome Biol*, `2020`）：借用计算机视觉里的 **多尺度空间斑点检测（Scale-space blob detection）** 在纯 CPU 上即能极速横向横扫 `.cool / .hic` 跨越多个分辨率精准抓取多尺寸模糊焦点环，在精细 `Micro-C` 数据表现极其出众！

---

## 三、把非编码变异锚定到靶基因：**`ABC` 模型（Activity-by-Contact）**

既然已知 `90%` 以上复杂疾病和农艺性状 `GWAS` 位点都落在非编码增强子上，而且增强子经常跳过最近的“隔壁邻居基因”去遥远地激活几十甚至几百 kb 外的真靶标——**`ABC` 模型（Fulco 等, *Nat Genet*, `2019`）** 将一维表观活性与三维空间接触融为统一打分框架（图 14-05-3）：

![ABC增强子靶基因预测模型活性A×三维接触C归一化精准对接非编码GWAS](assets/14-05-abc-enhancer-target-model.svg)

对于基因 $G$ 方圆 `5 Mb` 内的候选增强子元件 $E$，其调控贡献得分 **$\text{ABC}_{E,G}$** 定义为：

$$\text{ABC}_{E,G} = \frac{A_E \times C_{E,G}}{\sum_{e \in 5\text{ Mb}} A_e \times C_{e,G}}$$

* **$A_E$（增强子自身活性 Activity）**：取该增强子区经深度归一化后的 `ATAC-seq / DNase` 开放信号与 `H3K27ac ChIP/CUT&Tag` 活性的几何平均数 $\sqrt{\text{ATAC}_E \times \text{H3K27ac}_E}$；
* **$C_{E,G}$（三维接触频次 Contact）**：该增强子与目标启动子 $G$ 在高分辨率 `Hi-C` 中经 `KR/ICE` 平衡后的三维空间接触频率（若该细胞类型实测 Hi-C 深度不足，官方也证实可用跨多组织的均值 `Hi-C` 或基于距离的幂律期待曲线作为近似基底）；
* **核心直觉**：由于分母对周边 `5 Mb` 内所有竞争候选元件求和归一化，$\text{ABC}_{E,G}$ 直接表示某增强子解释了目标基因启动子“总外部顺式输入”的多大份额（通常以 `ABC ≥ 0.02` 为高置信功能增强子–基因连线，精度远超机械匹配物理最近基因！）。

---

## 关联关键词卡

* [TAD拓扑域与绝缘分数InsulationScore边界](../关键词库/表观与三维染色质/TAD拓扑域与绝缘分数InsulationScore边界.md)
* [染色质环Loop与收敛CTCF环挤出及Mustache](../关键词库/表观与三维染色质/染色质环Loop与收敛CTCF环挤出及Mustache.md)
* [增强子靶基因ABC模型活性与接触乘积](../关键词库/表观与三维染色质/增强子靶基因ABC模型活性与接触乘积.md)
