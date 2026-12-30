---
title: "染色质结构域、环与候选靶基因"
topic: "14-表观基因组与三维染色质架构"
updated: "2026-12-30"
aliases: ["TAD边界绝缘分数染色质环Loop与增强子ABC模型"]
---

# 染色质结构域、环与候选靶基因

> 一个非编码变异离甲基因最近，三维接触图上却常和乙基因的启动子相遇。该先关注谁？沿序列的距离、空间接触和调控作用是三种不同的证据。

读图先找成片的[结构域](../关键词库/表观与三维染色质/TAD拓扑域与绝缘分数InsulationScore边界.md)，再找局部突出的[接触点](../关键词库/表观与三维染色质/染色质环Loop与收敛CTCF环挤出及Mustache.md)。最后看[ABC 评分](../关键词库/表观与三维染色质/增强子靶基因ABC模型活性与接触乘积.md)怎样把活性与接触信息合并成候选关系。

## 一、`TAD` 拓扑关联域与 `Insulation Score` 边界定量

在 `Hi-C` 沿主对角线（`10–50 kb` bin 分辨率）上，可以肉眼看到一连串紧实高互作的“三角形亮块”——同一三角形内部任意两段序列高频互动，但跨过两个相邻三角形的接缝线则接触频次悬崖跌落。这一个个相对独立的调控单元称为 **拓扑关联域（`TAD`, Topologically Associating Domain，尺度多在 `100 kb – 2 Mb`）**（图 14-05-1）：

![TAD三角形自互作热图及滑窗Insulation Score局部极小值确定绝缘边界](assets/14-05-tad-insulation-score.svg)

1. **客观划界利器：`Insulation Score`（绝缘分数）**：
   * 在矩阵对角线正上方紧贴滑动一个边长为 $W$（如 `100–500 kb`）的小正方形（Diamond window），用以衡量跨过中心坐标点左右两侧的交互通量。经典定义（Crane 等, 2015）统计窗口内跨界交互总和并对全染色体均值取 $\log_2$；而现代主流实现 **`cooltools insulation`** 实际上先计算菱形窗口内**有效平衡（`ICE-balanced`）像素的平均交互强度**，再除以**所在染色体（或局部区域）的中位数**标准化后取 $\log_2$，从而避免缺失像素与极端交互热点扭曲均值，得到稳健的 **绝缘分数 `Insulation Score`**。
   * **数学意义**：在 **TAD 内部**，左右两半互动极为频繁，菱形框内有效平均交互强度极高；**恰好滑到两个相邻 TAD 的交界隔离墙时**，左 TAD 几乎不跟右 TAD 说话，菱形框内瞬间跌空——因此 **`Insulation Score` 曲线的深谷局部极小值（Local Minima / 高 boundary strength）精准标定了 `TAD` 绝缘边界**！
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

一个非编码变异附近可能有多个基因。离它最近的启动子不一定是受到影响的那一个。ABC（Activity by Contact）把一段区域的活性证据和它与某个启动子的接触证据放在一起，比较这个基因周围的候选元件。

![ABC增强子靶基因预测模型活性A×三维接触C归一化精准对接非编码GWAS](assets/14-05-abc-enhancer-target-model.svg)

对于基因 $G$ 方圆 `5 Mb` 内的候选增强子元件 $E$，其调控贡献得分 **$\text{ABC}_{E,G}$** 定义为：

$$\text{ABC}_{E,G} = \frac{A_E \times C_{E,G}}{\sum_{e \in 5\text{ Mb}} A_e \times C_{e,G}}$$

* **$A_E$（增强子自身活性 Activity）**：取该增强子区经深度归一化后的 `ATAC-seq / DNase` 开放信号与 `H3K27ac ChIP/CUT&Tag` 活性的几何平均数 $\sqrt{\text{ATAC}_E \times \text{H3K27ac}_E}$；
* **$C_{E,G}$（三维接触频次 Contact）**：该增强子与目标启动子 $G$ 在高分辨率 `Hi-C` 中经 `KR/ICE` 平衡后的三维空间接触频率（若该细胞类型实测 Hi-C 深度不足，官方也证实可用跨多组织的均值 `Hi-C` 或基于距离的幂律期待曲线作为近似基底）；
* **如何读分母。** 假设某个基因只有三处候选元件，活性与接触的乘积为 6、3 和 1。第一处的评分是 $6/(6+3+1)=0.6$。如果候选集合再加入一处乘积为 10 的元件，原来那一处的分数就降到 0.3，即使它本身的证据没有改变。这个分数表示模型中相对的份额，不能读成“解释了 60% 的表达量”或“有 60% 的概率是因果元件”。

---

## 四、`TAD` 绝缘边界、染色质环调用与增强子 `ABC` 打分实战工作流模板

```bash
# 1. cooltools insulation：多尺度菱形窗口（100 / 200 / 500 kb）计算基于区域中位数归一化的绝缘分数与边界强度
cooltools insulation -p 16 \
  -o sample.insulation.10kb.tsv \
  sample.mcool::resolutions/10000 \
  100000 200000 500000
# 下游按 boundary_strength_200000 >= 0.2（或结合 Li/Otsu 阈值 is_boundary_* == True）筛高置信 TAD 边界

# 2. cooltools dots（HiCCUPS 式 4 局部核背景模型召唤染色质环）：先算顺式距离期望 P(s)，再调用圆斑环
cooltools expected-cis -p 16 \
  -o sample.expected.10kb.tsv \
  sample.mcool::resolutions/10000

cooltools dots -p 16 \
  -o sample.dots.10kb.tsv \
  sample.mcool::resolutions/10000 \
  sample.expected.10kb.tsv

# 3. 纯 CPU 多尺度斑点检测备选：Mustache（对 Micro-C 及多尺寸模糊环灵敏度极佳）
mustache -f sample.mcool -r 10kb -p 16 -o sample.mustache.10kb.tsv
```

```python
import numpy as np
import pandas as pd

# 4. 简明增强子 ABC 模型算例：针对目标基因启动子 G（5 Mb 窗口内候选增强子）计算 Activity × Contact 归一化得分
candidates = pd.DataFrame({
    "enhancer": ["E1_proximal", "E2_distal_strong", "E3_inactive", "E4_far_weak"],
    "dist_bp":  [15_000,        180_000,            40_000,        6_200_000],  # 距基因 G TSS 距离
    "atac":     [8.0,           42.0,               1.2,           30.0],       # 归一化 ATAC 开放信号
    "h3k27ac":  [6.0,           55.0,               0.5,           25.0],       # 归一化 H3K27ac 活性信号
    "contact":  [0.120,         0.045,              0.095,         0.002],      # ICE/KR 平衡后的 Hi-C 接触频率
})

# 仅保留基因 TSS 方圆 5 Mb（5,000,000 bp）内的候选顺式元件
in_window = candidates[candidates["dist_bp"] <= 5_000_000].copy()
in_window["activity"] = np.sqrt(in_window["atac"] * in_window["h3k27ac"])
in_window["axc"] = in_window["activity"] * in_window["contact"]
in_window["abc_score"] = in_window["axc"] / in_window["axc"].sum()
in_window["high_conf"] = in_window["abc_score"] >= 0.02

print(in_window[["enhancer", "dist_bp", "activity", "contact", "abc_score", "high_conf"]].to_string(index=False))
# 结果可见：180 kb 远的 E2_distal_strong 凭借强活性×高接触以最高 ABC 胜出，精准越过近邻弱元件！
```

---

## 五、`TAD` 边界、染色质环与 `ABC` 模型常见排障自查表

| 异常表现 | 底层原因剖析 | 排查与纠正举措 |
|---|---|---|
| **`cooltools insulation` 切出成千上万个碎片化伪 `TAD` 边界** | 未按 `boundary_strength` 过滤微弱噪音谷值，或菱形窗口 $W$ 过小（例如 `10 kb` 矩阵配 `30 kb` 窗口） | 遵循窗口 $W \approx 10\text{–}20\times$ 分辨率（如 `10 kb` 配 `100–200 kb` 窗口），并保留 `is_boundary == True` 强边界 |
| **调用出的染色质环锚点中，反向收敛 `CTCF`（`>--> ... <--<`）占比极低** | 矩阵测序有效顺式对数严重不足（`< 300M–500M` 却硬跑 `5 kb`），或阈值过宽混入大量对角线假热点 | 先用 `CTCF` ChIP-seq + 基序方向作生物学金检；深度不足时退回 `10–25 kb` 分辨率或使用 `Mustache` 多尺度稳健检出 |
| **`cooltools dots` 漏检明显肉眼可见的环或报错缺失期望列** | 忘记先运行 `cooltools expected-cis` 生成距离衰减期望表，或矩阵未经 `cooler balance` 均衡 | 严格按 `cooler balance` $\to$ `expected-cis` $\to$ `dots` 顺序执行，确认两端矩阵分辨率与染色体视图一致 |
| **`ABC` 模型把极近端非活性区误判为强靶向增强子，或总分偏高** | 分母遗漏了 5 Mb 窗口内其他竞争增强子（仅挑少数候选计算），或仅用 `ATAC` 单信号代替 $\sqrt{\text{ATAC}\times\text{H3K27ac}}$ | 分母必须囊括目标启动子 `5 Mb` 内全部开放候选元件，并以 `ATAC` 与 `H3K27ac` 几何均值表征真实增强子活性 |

---

## 关联关键词卡

* [TAD拓扑域与绝缘分数InsulationScore边界](../关键词库/表观与三维染色质/TAD拓扑域与绝缘分数InsulationScore边界.md)
* [染色质环Loop与收敛CTCF环挤出及Mustache](../关键词库/表观与三维染色质/染色质环Loop与收敛CTCF环挤出及Mustache.md)
* [增强子靶基因ABC模型活性与接触乘积](../关键词库/表观与三维染色质/增强子靶基因ABC模型活性与接触乘积.md)
