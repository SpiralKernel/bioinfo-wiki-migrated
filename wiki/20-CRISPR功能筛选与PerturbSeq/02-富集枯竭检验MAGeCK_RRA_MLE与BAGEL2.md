---
title: "怎样区分筛选结果中的效应、排名和显著性？"
aliases: ["富集枯竭检验：MAGeCK RRA / MLE 与 BAGEL2"]
topic: "20-CRISPR功能筛选与PerturbSeq"
updated: "2027-01-01"
---

# 怎样区分筛选结果中的效应、排名和显著性？

> 结果表里，一行的变化幅度最大，另一行的统计证据却更强。前者说差了多少，后者还涉及估计的不确定性。排名则取决于作者选择按哪一列排序。

---

## 一、`MAGeCK` 计数校正、负二项均值–方差估计与 `RRA` 聚合（图 20-02-1）

![MAGeCK算法核拆解：中位数比例归一、负二项平滑均值方差模型、以及α-RRA截断一致性排序聚合防御单条离群sgRNA污染](assets/20-02-mageck-rra-negative-binomial-dispersion.svg)

1. **文库标准化陷阱：为什么正向耐药筛选时绝不能只做单纯 `Total-sum RPM`？**
   * 如果做的是阳性富集（如加靶向药杀死 99% 野生细胞），存活池里排在前几名的仅 3 条耐药 `sgRNA` 可能大幅上升独占了总读段的 `70%`；若直接按总和除法归一（`Total-count RPM`），所有没变化的普通中性基因都会被整体往下压低超过 3 倍，假装全部被“显著枯竭”了。
   * **`MAGeCK`（Li et al., *Genome Biology* 2014）** 沿用与 `DESeq2` 同脉相承的 **中位数比例法（Median Normalization）** 计算样本缩放因子（或仅针对阴性 `NTC` 对照子集校准），对极端少数的富集/枯竭巨峰完全免疫。
2. **负二项分布均值–方差平滑与 $\alpha$-`RRA` 基因投票**
   * 由于单条 `sgRNA` 独立实验重复常仅 `2–3` 次，直接估计的方差噪声很大；`MAGeCK` 对全部 `sgRNA` 的 $\log(\text{variance})$ 与 $\log(\text{mean})$ 拟合平滑负二项线性关系来稳健估出单条 `sgRNA` 的离散度 $k$ 并求取双向 $p$ 值。
   * 随后，在 **$\alpha$-`RRA`（Modified Robust Rank Aggregation）** 中：把全库 `sgRNA` 按枯竭（或富集）$p$ 值从最显著排序，仅截取前 $\alpha$ 分位（默认 `sgRNA p ≤ 0.25`）以内的新增投票计入排序位置偏移评分（$\rho$），并经随机置换生成基因水平 $p$ 值与 **`FDR`**。
   * **防伪核心机制**：即使一条失效文库里某个基因只有 **1 条脱靶孤儿 `sgRNA`** 飙出 $10^{-10}$ 极高倍数，其余 3 条文丝不动，它无法单独过审进入高优前列，大幅守住了科研可复现性。

---

## 二、`MAGeCK MLE` 多时间点与交互设计矩阵 vs `BAGEL2` 贝叶斯因子（图 20-02-2）

![复杂设计矩阵对比：MAGeCK MLE通过GLM估算各条件Beta分数解析基因×药物交互；BAGEL2凭CEG2与NEG1标准集算出Bayes Factor](assets/20-02-mageck-mle-vs-bagel2-bayes-factor.svg)

| 对比维度 | `MAGeCK RRA` | `MAGeCK MLE` (Li et al., 2015) | `BAGEL2` (Kim & Hart, *Genome Med* 2021) |
|---|---|---|---|
| **核心输出度量** | 双侧独立排序分、$\log_2\text{FC}$、基因 `FDR` | 每个条件下每基因独立效应 **`Beta (β)` 分数**（正值=富集，负值=枯竭） | 对数似然比 **`Bayes Factor (BF)`**（`BF > 5–10` 为高置信必备） |
| **适用实验架构** | 最经典的“单一处理 vs 对照”两组直面比拼（Two-condition） | **`T0 / T1 / T2` 纵向多时间点 + 双药/多细胞系交互项（Design Matrix）** | **专门针对适应度/致死型枯竭筛选（Drop-out Fitness Screens）** |
| **计算底层原理** | 非参数截断排序聚集（RRA）+ 置换检验 | 负二项广义线性模型配 `EM` 算法同时估计各 `sgRNA` 切割效度参数 $p_i$ | 有监督先验分类：学习已知核心必备集 **`CEG2`** vs 非必备集 **`NEG1`** 的 fold-change 核密度分布并引入交叉验证多条线降噪与脱靶惩罚 |

* **为什么多细胞系对比/耐药增敏必须用 `MAGeCK MLE` 而不是连跑三次 `RRA`？**
  * 若你要找“只在我方敲除肿瘤 `Cell_Mut` 导致对药物敏感、在正常对照 `Cell_WT` 却毫不损伤”的 **合成致死/增敏因子**，`MLE` 的设计矩阵可以直接把基线生长差异、多时间点衰减率以及处理交互效应写入单一模型分离出纯 `Drug-specific Beta` 分数。

---

## 三、金标准质量标尺：核心必备集 vs 非必备集与 `PR-AUC` 评估（图 20-02-3）

![筛选质控黄金ROC与PR-AUC标尺：利用Hart CEG2与NEG1计算Exact PR-AUC或Cohen d校验筛选成败](assets/20-02-core-vs-nonessential-pr-auc-qc.svg)

* **不能等搜不出候选才疑心湿实验失败。第一时间跑 `CEG2 vs NEG1` 分离度核查**
  * 在几乎所有哺乳动物人类细胞生长繁殖实验中，由 Hart 团队汇总确立的 **`684` 个核心必备基因（Core Essential Genes, `CEG2`：如核糖体、剪接体、蛋白酶体亚基）** 必定发生剧烈枯竭下降，而约 `927` 个非必备组织基因（`NEG1`）的 `log2FC` 必须紧聚在 `0` 值线附近。
  * **合格门槛定量红线**：利用 `BAGEL2` 或自定义脚本把 `CEG2` 作正类、`NEG1` 作负类绘制精准率–召回率曲线并测 **`PR-AUC / ROC-AUC`** 或效应量（`SSMD / Glass's Δ`）：合格的致死全基因组筛选通常需达到 **`ROC-AUC ≥ 0.90`（优秀 `≥ 0.95`）**；若 `ROC-AUC < 0.75`，直接宣布 Cas9 切割效率大幅降低、选代时间过短或覆盖崩失，**绝对禁止拿这份名单去发论文或做后续验证**。

---

## 四、数学推导：为什么阳性药筛用 `Total RPM` 归一化会制造假性“全体枯竭”？

设 `80,000` 条 `sgRNA` 的对照池与实验池均维持绝对总数 100 万条中性背景拷贝（每条普通中性基因均稳保持 `12.5` 条 reads），唯独第 `1–3` 号耐药向导在药物选择后快速扩增 `500×` 并一口吞噬了整个测序盘面 **`70%` 的读段槽位**：
* **采用 `Total-count RPM` 均分归一化**：虽然野生未变基因的物理细胞比例相对其他中性对照丝毫未变，但由于分母被耐药巨峰强撑大 $1 / (1 - 0.70) \approx 3.33$ 倍，所有普通基因归一化后的相对表达量均被瞬间压缩至原先的 $30\%$（$\log_2\text{FC} \approx \mathbf{-1.74}$），导致差异模型误判“成千上万只中性基因被药显著杀伤枯竭”。
* **采用 `MAGeCK` 中位数比例法 / `--norm-method control`**：只取全部基因读数比的中位数或专为中性 `NTC` 集估算缩放系数 $s_j = \text{median}_{i \in \text{NTC}}\left(\frac{c_{ij}}{(\prod_{k=1}^m c_{ik})^{1/m}}\right)$。极少数处于分布极右端 `> 99%` 分位的巨峰完全撼动不了中位数基准，彻底锁定真实中性零线。

---

## 五、`MAGeCK RRA / MLE` 与 `BAGEL2` 质量评估指令

```bash
# 1. MAGeCK RRA（经典两组对决：阳性药筛务必加 --norm-method control 使用 NTC 基准）
mageck test \
  -k screen_qc.count.txt \
  -t Day14_Drug_Rep1,Day14_Drug_Rep2 \
  -c Day14_DMSO_Rep1,Day14_DMSO_Rep2 \
  --control-sgrna non_targeting_controls.txt \
  --norm-method control \
  -n drug_vs_dmso_rra

# 2. MAGeCK MLE（多条件/多时间点设计矩阵：同时建模基线、背景突变与加药交互效应）
# design_matrix.txt 列包含：Samples | baseline | KRAS_Mut | Drug | KRAS_Drug_Interaction
mageck mle \
  -k screen_qc.count.txt \
  -d design_matrix.txt \
  --norm-method median --threads 8 \
  -n kras_synthetic_lethal_mle

# 3. BAGEL2 必备基因打分与 CEG2 vs NEG1 黄金质控曲线检验
BAGEL.py fc  -i screen_qc.count.txt -o sample.foldchange -c Plasmid_T0
BAGEL.py bf  -i sample.foldchange -o sample.bf -e CEGv2.txt -n NEGv1.txt -c Day14_DMSO_Rep1,Day14_DMSO_Rep2 -N 10
BAGEL.py pr  -i sample.bf -o sample.pr_auc -e CEGv2.txt -n NEGv1.txt
```

---

## 六、筛选统计模型异常与结果诊治表

| 异常现象 | 底层原因剖析 | 排查与修补策略 |
|---|---|---|
| **必备集 `CEG2 vs NEG1` `ROC-AUC < 0.75`** | 细胞系 `Cas9` 活性低、传代时间太短（`< 7–10` 倍增周期）或 `gDNA` 污染 | 先做单基因 `GFP/CD47` 切割效率流式校验；延长收获时间至 `≥ 14` 天后重新建库 |
| **`RRA` 榜单前十里冒出极多只有 `1` 条极高倍数但 `p` 靠前的小基因** | 文库存在早期低基线读数噪声，加上未筛滤 `T0 < 30` 极端波动向导 | 跑检验前剔除 `Plasmid_T0 < 30 reads` 向导，并审查 `goodsgrna >= 3` 一致投票数目 |
| **`MAGeCK MLE` 迭代不收敛或出现极端 `Beta = ±20` 飞点** | `--design-matrix` 矩阵列共线性或第一列遗忘全 `1` 截距参考基线 | 检查设计矩阵是否满秩，确保基线列全为 `1` 且对照组为全 `0` 参照系 |

---

> [!question]- 排第一的条目一定比排第二的变化大很多吗？
> 名次只保留先后。两项可能只差一点，也可能相差很远。

相关基础　[怎样选择检验，为什么要校正多个 P 值？](../00-公共基座/实验设计与统计基础/假设检验与多重比较及重采样.md)

## 关联关键词卡

* [筛选统计检验MAGeCK负二项方差与RRA排序聚合](../关键词库/CRISPR功能筛选与扰动/筛选统计检验MAGeCK负二项方差与RRA排序聚合.md)
* [多条件建模MAGeCK_MLE广义线性与Beta分数](../关键词库/CRISPR功能筛选与扰动/多条件建模MAGeCK_MLE广义线性与Beta分数.md)
* [必备基因分类BAGEL2贝叶斯因子与正负对照QC](../关键词库/CRISPR功能筛选与扰动/必备基因分类BAGEL2贝叶斯因子与正负对照QC.md)
