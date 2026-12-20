---
title: "单细胞扰动：Perturb-seq、CROP-seq 与 Mixscape / SCEPTRE"
topic: "20-CRISPR功能筛选与PerturbSeq"
updated: "2026-12-20"
---

# `04｜单细胞扰动`：`Perturb-seq`、`CROP-seq` 与 `Mixscape / SCEPTRE`

> **本篇定位**：传统的细胞生长生死筛选只能给你一个冷冰冰的一维计数（活/死、快/慢），对细胞分化跑偏了哪一条路线、免疫逃逸开启了哪一套转录调控网络完全是个黑箱。**`Perturb-seq` / `CROP-seq`** 把数千个 `CRISPR` 扰动与高通量 `scRNA-seq` 装进同一个液滴里。然而单细胞微扰分析最容易被两个魔鬼毁掉：**没有被成功编辑的“逃逸细胞（Escapers）”** 稀释信号，以及 **忽略单细胞测序深度差异引发的假阳性爆发**。

---

## 一、`Perturb-seq` 读段捕获方案比较：`Direct Capture` vs `CROP-seq`（图 20-04-1）

![单细胞扰动双读段捕获机制对比：CROP-seq将Pol III表达框嵌回3-prime LTR顺带转录入Pol II polyA尾 vs Feature Barcoding直抓CS1序列](assets/20-04-perturbseq-feature-barcoding-vs-cropseq.svg)

| 对比核心 | 常规 `Pol III U6` `sgRNA` 困境 | **`CROP-seq` (Datlinger et al., *Nat Methods* 2017)** | `10x Feature Barcoding` (Direct Capture) |
|---|---|---|---|
| **核心瓶颈** | `U6` 启动子驱使生成的 `sgRNA` 末端缺少 `Poly(A)` 尾巴，常规 Oligo(dT) 单细胞磁珠抓不住它！ | 把整个 `U6-sgRNA` 表达框巧妙藏进慢病毒 **3′ `LTR`** 区；整合后复制到 5′ 端，同时伴生一条由 **`Pol II`** 从筛选抗性基因转录出去带 `Poly(A)` 尾巴的“携带同源序列长尾巴副本”！ | 直接在成熟 `sgRNA` 发卡骨架末端或环区嵌接一段通用 **`Capture Sequence (CS1/CS2)`**，供液滴磁珠探针原地同步抓取 `U6` 原生小片段 |
| **工程优势** | 需靠早期额外繁琐的细胞索引反推 | 完全兼容原生最廉价标准的 3′ 单细胞 `poly(A)` 建库且无远端模板交换失配 | **极大幅度降本提检出率**：免除载体间重组模板切换（Lentiviral Template Switching）高达 `10%–50%` 的错配灾难！ |

* **警惕慢病毒共包装模板切换（Lentiviral Template Switching）**：当使用早期的长距离条形码反推方案（Distal Barcoded Vectors）联合共包装大池质粒制毒时，反转录酶容易在两份病毒 RNA 之间跳链，让细胞收到的 `sgRNA` 与读出来的长条形码完全对不上号；直接用 `Direct Capture`（如 `CS1` 位于紧邻间隔区 `Protospacer` 下游 `~20 bp`）是目前单细胞扰动避开失配金标！

---

## 二、`Mixscape` 混合高斯剔除“逃逸细胞”（Escapers）大幅拉回检验效力（图 20-04-2）

![Mixscape混合高斯拆解逃逸细胞：相同sgRNA细胞群内混入约30-70%框内突或未切割的Non-perturbed逃逸细胞，用GMM洗净提取真实Perturbed表型](assets/20-04-mixscape-escaper-gmm-classification.svg)

1. **为什么单细胞拿到 `sgRNA A` 绝不代表该细胞就被成功敲除了基因 `A`？**
   * 在真实的 `CRISPR-KO` 单细胞池里，常常有高达 **`30%–70%`** 明确测出了目标 `sgRNA` 的细胞依然活蹦乱跳毫无表型——可能刚好发生保留 `3 bp` 倍数的框内突变（In-frame mutation），或者该蛋白半衰期太长还没降到底，甚至压根碰上了活性偏低的位点。这些毫无异常表现却打着敲除标签混在里头的 **逃逸细胞（Escapers / Non-perturbed）**，严重拉稀并淹没下游真阳性基因差异检验！
2. **`Mixscape`（Papalexi et al., *Nat Genetics* 2021）精准提纯逻辑**
   * 针对每一细胞计算其表达特征与最近 `K=20` 颗同质隐含阴性对照（`NT` Non-targeting 细胞）之间的 **微扰特征向量（Perturbation Signature）**（剔除测序深度与细胞周期自身干扰）；
   * 在一维后验判定投影轴上使用 **双成分高斯混合模型（`GMM`）**：一个成分锁定紧密叠加在 `NT` 背景分布中心的高概率 **未扰动/逃逸组 (`NP`)**，另一成分锁住发生显著转录位移的 **真扰动组 (`KO`)**；剔除掉这些“挂羊头卖狗肉”的逃逸组后再测效应，检出真目标调控基因灵敏度常暴增数倍！

---

## 三、低 `MOI` 单细胞零校准统计框架：`SCEPTRE` 条件重抽样（图 20-04-3）

![SCEPTRE条件重抽样零假设检验对比传统伪阳溃败：测序深度的混杂关联令Wilcoxon与Seurat NB在阴性对照乱爆假阳，SCEPTRE完全贴合对角线](assets/20-04-sceptre-conditional-glm-calibration.svg)

* **传统单细胞检验的致命塌房（Barry et al., *Genome Biology* 2021）**
  * 若简单直接套用常规 `Wilcoxon` 检验或者粗略参数负二项回归把“拿到增强子靶点 `sgRNA` 的细胞 vs 其他细胞”做全基因组对比，拿 **`Non-targeting` 阴性对照去跑一轮 QQ Plot（分位数–分位数图）**，你会惊恐地发现连完全空放的阴性对照竟然都批发出几百上千个 `p < 10⁻⁴` 的“超级显著调控靶点”！
  * **数学元凶**：单个细胞内能抓到某条 `sgRNA` 的检出概率，本身就强烈耦合该液滴的 **总捕获 `UMI` 数、线粒体比例以及反应微环境扩增批次**；一旦参数表达式设错（或细胞极其稀疏零膨胀），技术混淆会伪造出惊人的假阳微弱相关。
* **`SCEPTRE` 破局双擎**：
  1. 先拟合一个只描述“哪些混杂协变量决定了细胞检出某 `sgRNA`”的条件逻辑回归倾向模型；
  2. 在保证每颗细胞协变量与真实检出概率严格一致的前提下，**条件重抽样置换（Conditional Resampling Permutation）**成千上万份虚拟分配标，实打实画出经过混杂洗净校准的无偏置换零分布！其阴性对照 `QQ Plot` 完美贴着 `y = x` 对角线，兼具极高统计功效与极低假阳性。

---

## 四、数学对比：为什么低 `MOI` 下的 `SCEPTRE` 条件重抽样零假设绝对贴合对角线？

设第 $i$ 个单细胞液滴观察到的混杂技术协变量向量为 $Z_i = (\log \text{UMI}_i, \text{mito\%}_i, \text{batch}_i)$，目标基因表达计数为 $Y_i$，是否检出某 `sgRNA`（或阴性对照 `NTC`）指示变量为 $X_i \in \{0, 1\}$。
* **传统边际打乱或简单 `Wilcoxon`**：假定所有细胞抽中该向导概率完全相等 $\Pr(X_i=1) \equiv p$，直接抹杀了高测序总深液滴更易抓到 `sgRNA` 的事实（即 $X_i$ 与 $Z_i$ 强烈正相关且 $Y_i$ 也依赖总深度 $Z_i$），从而由两条依赖通道造出虚假后门相关：$X_i \leftarrow Z_i \to Y_i$！
* **`SCEPTRE` 条件逻辑倾向模型 + 置换**：首先拟合 $\pi_i = \Pr(X_i = 1 \mid Z_i) = \text{logit}^{-1}(\alpha^\top Z_i)$。保持原始基因表达值 $Y$ 与协变量 $Z$ 原封不动，依照每颗液滴各自异质的倾向概率 $\pi_i$ 抽样生成大量条件合成分配向量 $\tilde{X}^{(b)} \sim \text{Bernoulli}(\pi_i)$ 并计算负二项得分统计量。如此一来完全斩断技术深度伪关联，又不依赖基因计数的严格分布假设。

---

## 五、实战代码流程：`Seurat Mixscape` 清洗逃逸细胞与 `R sceptre` 零校准检验

```r
# 1. R Seurat Mixscape：算局部微扰签名并用 GMM 剔除未产生实际效应的逃逸细胞 (NP)
library(Seurat)

# 假设 eccite 为已完成 RNA 归一与 gRNA 分配（含 "NT" 非靶向阴性组）的 Seurat 对象
eccite <- CalcPerturbSig(
  object = eccite, assay = "RNA", slot = "data",
  gd.class = "gene", nt.cell.class = "NT",
  reduction = "pca", ndims = 40, num.neighbors = 20,
  new.assay.name = "PRTB"
)
eccite <- RunMixscape(
  object = eccite, assay = "PRTB", slot = "scale.data",
  labels = "gene", nt.class.name = "NT",
  min.de.genes = 5, iter.num = 10, prtb.type = "KO"
)
# 仅保留真实发生扰动 ("KO") 与 "NT" 阴性对照组做高纯差异调控推断！
table(eccite$mixscape_class.global)
```

```r
# 2. R SCEPTRE：单细胞 CRISPR 关联校验及必看的 NTC 阴性对照 QQ-Plot 校准
library(sceptre)

sceptre_obj <- import_data_from_seurat(seurat_object = eccite, assay = "RNA", gRNA_assay = "gRNA", moi = "low")
sceptre_obj <- set_analysis_parameters(
  sceptre_object = sceptre_obj,
  discovery_pairs = construct_trans_pairs(sceptre_obj),
  positive_control_pairs = construct_positive_controls(sceptre_obj),
  side = "both"
)
sceptre_obj <- run_calibration_check(sceptre_obj) # 自动输出所有 NTC 对照对角线校验报告
plot_run_calibration_check(sceptre_obj)
sceptre_obj <- run_discovery_analysis(sceptre_obj)
```

---

## 六、单细胞微扰工程异常诊断对照表

| 异常现象与图形预警 | 根因排查 | 对策与纠正方案 |
|---|---|---|
| **`NTC` 阴性对照的 `QQ Plot` 显著向左上角大幅偏离对角线** | 未把总捕获基因数、`UMI` 深度、线粒体比例及建库通道作为条件混淆协变量纳入 | 立刻舍弃 `Wilcoxon` 检验，改用 `sceptre` 检查混杂因素模型并核查协变量完整性 |
| **某条高名气 `sgRNA` 细胞数很多，但 `Mixscape` 全判成未扰动 `NP`** | 可能确实是框内突变率极高导致整群敲除失败，也可能是该靶基因在该细胞本身根本不引发全局转录变化 | 首先校验该基因在 `NT` 对照里的基线表达是否极低 (`TPM≈0`) 或查看靶基因外显子实测编辑切割效率（而非假定全部生效） |
| **一个液滴内检出两条不相干高 UMI `sgRNA` 比例异常超过 `25%–30%`** | 慢病毒包装滴度实际 `MOI` 过高，或载体共包装导致严重模板交换错配 | 严格在生物信息侧踢除多重 `Multi-gRNA` 液滴（如低 `MOI` 筛查中设 `Direct Capture CS1` 仅保留独一高 `UMI` 主峰） |

---

## 关联关键词卡

* [单细胞扰动读取CROPseq与Feature_Barcoding双机制](../关键词库/CRISPR功能筛选与扰动/单细胞扰动读取CROPseq与Feature_Barcoding双机制.md)
* [单细胞逃逸剔除Mixscape混合高斯未扰动识别](../关键词库/CRISPR功能筛选与扰动/单细胞逃逸剔除Mixscape混合高斯未扰动识别.md)
* [低MOI单细胞检验SCEPTRE条件置换与零校准](../关键词库/CRISPR功能筛选与扰动/低MOI单细胞检验SCEPTRE条件置换与零校准.md)
