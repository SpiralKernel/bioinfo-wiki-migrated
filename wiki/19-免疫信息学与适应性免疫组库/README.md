---
title: "19. 免疫信息学与适应性免疫组库 · 专题导航"
topic: "19-免疫信息学与适应性免疫组库"
updated: "2026-12-21"
---

# 专题十九：免疫信息学、HLA 分型、V(D)J 组库与新抗原预测

本专题聚焦 **高多态性免疫基因组、适应性免疫识别与肿瘤免疫微环境生态（`HLA + TCR / BCR + Neoantigen + TME Deconvolution & Spatial Ecology`）** 的独特生信壁垒——解释为什么标准人类参考基因组比对会在 `MHC` 区域彻底失明、如何从普通转录组及单细胞测序重构超高度体细胞重排的 `CDR3` 克隆型、癌症精准新抗原疫苗排序中的假阳性深坑，以及 Bulk 解卷积与空间免疫浸润定量，共 **7 篇核心长文**、**18 张对称关键词卡片**与 **18 张出版级 SVG 配图**。

> **跨专题衔接**：单细胞多模态整合与抗体衍生标签（`ADT / WNN`）见[专题十第 04 篇](../10-空间组学与单细胞多模态整合/04-单细胞多组学联合表征WNN与RNA_ATAC模态桥接.md)；蛋白质结构预测（`AlphaFold3 / ESM`）在抗体–抗原复合物中的应用见[专题八第 02 篇](../08-蛋白质结构预测与功能设计/02-AlphaFold原理与置信度pLDDT和PAE解构.md)。

---

## 长文阅读主线（7 篇）

| 序号 | 篇目 | 核心解决的问题 | 状态 |
|---:|---|---|---|
| 01 | [`HLA` 高多态分型：`OptiType / arcasHLA` 与等位缺失 `LOHHLA`](01-HLA高多态分型OptiType_arcasHLA与LOHHLA缺失.md) | 为什么标准参考 `GRCh38` 会把高度多态 `HLA` 读段错扔成 `Unmapped`；**`OptiType`（Szolek 2014）** ILP 求解 `4-digit` 精度；`arcasHLA / HLA-HD`；**`LOHHLA`（McGranahan, *Cell* 2017）** 捕获约 `40%` 肺腺癌经 `HLA` 杂合缺失免疫逃逸 | **已完成（3 张配图）** |
| 02 | [`TCR/BCR V(D)J` 重构：`MiXCR`、`TRUST4` 与 `AIRR` 克隆规范](02-TCR_BCR重排MiXCR与TRUST4重构及AIRR规范.md) | **`MiXCR`（Bolotin 2015）** 种系比对与 `UMI` 纠错组装 `CDR3`；**`TRUST4`（Song 2021）** 从普通肿微 `Bulk RNA-seq` 无富集从头抢回 `TCR/BCR`；**`AIRR` 社区** `rearrangement.tsv` 标准及过滤非生产性移码与 `Gini / Shannon` 克隆扩增指数 | **已完成（3 张配图）** |
| 03 | [`B` 细胞体细胞超突变 `SHM`：`Immcantation / Change-O` 与 `Dandelion`](03-B细胞超突变SHM_Immcantation_ChangeO与单细胞Dandelion.md) | **`Change-O`（Gupta 2015）/ `Immcantation`** 克隆家系聚类、种系等位推断（`TIgGER`）与 `SHM` 亲和成熟选择压力；单细胞 **`scRepertoire` vs `Dandelion`（Suo 2024）** 过滤双链畸形与构建 `V(D)J` 发育特征空间 | **已完成（3 张配图）** |
| 04 | [`pMHC` 递呈预测：`NetMHCpan-4.1` `EL %Rank` 与新抗原排序](04-pMHC递呈NetMHCpan41_EL百分位秩与新抗原排序.md) | 淘汰仅看生化 `IC50` 亲和力（`BA`）；**`NetMHCpan-4.1`（Reynisson 2020）** 联合质谱天然洗脱配体（`EL`）与 `NNAlign_MA`；利用 **`EL %Rank ≤ 0.5% / ≤ 2.0%`** 消除等位基因打分偏斜及结合 `DAI` 差亲和排序 | **已完成（3 张配图）** |
| 05 | [`TCR` 特异性聚类与泛化：`GLIPH2`、`TCRdist` 与未见表位墙](05-TCR特异性聚类GLIPH2与TCRdist及未见表位墙.md) | **`GLIPH2`（Huang 2020）** 靠 `3–4 aa` 局部模体与整体相似在百万级 `TCRβ` 里聚拢同抗原集群；**`TCRdist3`** 跨越 `CDR1/2/3` 计算元克隆距离；深度学习 `TCR-pMHC` 模型面临的“未见新表位外推崩盘（Unseen Epitope Leak）”警告 | **已完成（3 张配图）** |
| 06 | [肿瘤新抗原疫苗筛选全流程与“未表达突变”假阳性排雷](06-肿瘤新抗原疫苗筛选全流程与未表达突变假阳性.md) | 把生信预测真正落地到个性化 `mRNA` 新抗原疫苗：**DNA 突变 + `RNA-seq` 证实基因确有表达且突变链真实转录** + `HLA` 分型叠加 `LOHHLA` 确认未丢失呈递位点 + 主克隆 `CCF` 优先级与自体免疫相似性过滤 | **已完成（3 张配图）** |
| 07 | [肿瘤免疫微环境解卷积与空间免疫生态分析](07-肿瘤免疫微环境解卷积与空间免疫生态分析.md) | `CIBERSORTx` 相对比例 vs `EPIC / quanTIseq` 绝对分数 vs `BayesPrism` 联合去卷积；`ssGSEA / MCP-counter` 跨细胞对比红线；`Tpex / Ttex` 耗竭与冷/热/排斥表型；`TLS`、浸润距离与邻域共定位 | **已完成** |

---

## 本专题配套关键词库（18 张词卡）

* **HLA 基因组与逃逸（第 01 篇）**：[HLA高多态与OptiType四位点ILP分型](../关键词库/免疫信息学与免疫组库/HLA高多态与OptiType四位点ILP分型.md) ｜ [RNAseq_HLA分型arcasHLA与HLA_HD](../关键词库/免疫信息学与免疫组库/RNAseq_HLA分型arcasHLA与HLA_HD.md) ｜ [肿瘤免疫逃逸LOHHLA等位拷贝缺失](../关键词库/免疫信息学与免疫组库/肿瘤免疫逃逸LOHHLA等位拷贝缺失.md)
* **VDJ 重构与 AIRR 标准（第 02 篇）**：[免疫组库MiXCR_UMI纠错与CDR3组装](../关键词库/免疫信息学与免疫组库/免疫组库MiXCR_UMI纠错与CDR3组装.md) ｜ [肿瘤微环境RNAseq反推TRUST4重构](../关键词库/免疫信息学与免疫组库/肿瘤微环境RNAseq反推TRUST4重构.md) ｜ [AIRR标准规范与克隆扩增Gini_Shannon指标](../关键词库/免疫信息学与免疫组库/AIRR标准规范与克隆扩增Gini_Shannon指标.md)
* **超突变与单细胞 VDJ（第 03 篇）**：[B细胞SHM体细胞超突变与ChangeO克隆树](../关键词库/免疫信息学与免疫组库/B细胞SHM体细胞超突变与ChangeO克隆树.md) ｜ [单细胞VDJ整合Dandelion特征空间与双链去噪](../关键词库/免疫信息学与免疫组库/单细胞VDJ整合Dandelion特征空间与双链去噪.md) ｜ [单细胞组库可视化scRepertoire克隆追踪](../关键词库/免疫信息学与免疫组库/单细胞组库可视化scRepertoire克隆追踪.md)
* **pMHC 递呈与打分（第 04 篇）**：[抗原递呈NetMHCpan洗脱配体EL与亲和力BA](../关键词库/免疫信息学与免疫组库/抗原递呈NetMHCpan洗脱配体EL与亲和力BA.md) ｜ [MHC结合百分位秩PercentileRank强弱阈值](../关键词库/免疫信息学与免疫组库/MHC结合百分位秩PercentileRank强弱阈值.md) ｜ [新抗原差亲和指数DAI与MHC蛋白酶体加工](../关键词库/免疫信息学与免疫组库/新抗原差亲和指数DAI与MHC蛋白酶体加工.md)
* **TCR 聚簇与特异性边界（第 05 篇）**：[TCR特异性聚簇GLIPH2局部模体与百万级扩展](../关键词库/免疫信息学与免疫组库/TCR特异性聚簇GLIPH2局部模体与百万级扩展.md) ｜ [TCR结构距离TCRdist与CDR123元克隆型](../关键词库/免疫信息学与免疫组库/TCR结构距离TCRdist与CDR123元克隆型.md) ｜ [TCR_pMHC深度学习未见新表位泛化陷阱](../关键词库/免疫信息学与免疫组库/TCR_pMHC深度学习未见新表位泛化陷阱.md)
* **新抗原临床筛选闭环（第 06 篇）**：[新抗原RNAseq突变链确认与未表达假阳排除](../关键词库/免疫信息学与免疫组库/新抗原RNAseq突变链确认与未表达假阳排除.md) ｜ [新抗原主克隆CCF与HLA缺失双重锚定](../关键词库/免疫信息学与免疫组库/新抗原主克隆CCF与HLA缺失双重锚定.md) ｜ [新抗原自体交叉耐受过滤与个性化疫苗设计](../关键词库/免疫信息学与免疫组库/新抗原自体交叉耐受过滤与个性化疫苗设计.md)

---

返回[知识库总览](../README.md) ｜ 返回[专题十八导航](../18-系统生物学与代谢通量建模/README.md) ｜ 进入[关键词库总目录](../关键词库/README.md)
