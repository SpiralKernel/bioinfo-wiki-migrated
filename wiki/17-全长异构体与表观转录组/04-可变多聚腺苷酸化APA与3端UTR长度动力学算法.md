---
title: "可变多聚腺苷酸化（APA）与 3' UTR 长度动力学"
topic: "17-全长异构体与表观转录组"
updated: "2026-12-19"
---

# `04｜可变多聚腺苷酸化（APA）`与 `3' UTR` 长度动力学

> **本篇定位**：超过 `70%` 的人类与哺乳动物编码基因携带至少两个以上的 `poly(A)` 切割加尾位点（`PAS`）。肿瘤细胞与快速增殖胚胎干细胞极其擅长玩弄一招“弃尾断臂求生”——改用**近端 `poly(A)` 位点**把自己的 `3' UTR` 大刀砍短，直接把藏在远端长尾巴上的 `microRNA` 抑制位点和降解调控蛋白（`RBP`）结合区统统扔掉，从而蛋白翻译狂飙！本篇拆穿短读长推算 `APA` 与长读长直测精确 `PAS` 定标的本质分野。

---

## 一、近端 vs 远端 `poly(A)` 位点开关：`3' UTR` 缩短为何让蛋白产量翻倍？

1. **核心分子决定序列（`PAS`, Polyadenylation Signal）与切割复合体**：
   * 绝大多数真核 mRNA 在最终切割加尾点（`Cleavage Site, CS`）上游精确 **`10–30 nt`** 处含有高度保守的典型六联体 **`AAUAAA`**（或其常见变体 **`AUUAAA`**, 两者合计占人类功能性 `PAS` 的 **`~70%–80%`**），同时常在切割点下游附带 `U/GU-rich` 元件供 `CPSF` 与 `CstF` 复合体精准下刀并由 `PAP` 合成 `poly(A)` 尾（图 17-04-1）。
2. **`3' UTR` 变短如何逃逸抑制（肿瘤经典机制）？**
   * 正常分化静息组织往往偏爱使用更远的 **远端位点（`Distal PAS`）**——生成长 `3' UTR`，表面密集布满抑癌 `miRNA`（如 `let-7`）靶点与 destabilizing `AU-rich` 降解元件（`ARE`），把原癌基因蛋白严密按住；
   * 一旦细胞癌变或 T 细胞受抗原剧烈激活进入快速分裂，核心切割因子全局上调或特定元件失衡促使机制切向 **近端位点（`Proximal PAS`）**：同一基因生成的编码区（`CDS`）序列虽分毫不差，**却彻底甩掉了所有上游抑制陷阱而大幅提升稳定性与蛋白翻译输出**（又称 **串联 `3' UTR APA`**, 另有发生于上游内含子的 **内含子 `APA, IPA`** 直接切出截短不同蛋白末端）。

![可变多聚腺苷酸化APA机制：近端PAS产生短3端UTR甩脱miRNA和RBP抑制使蛋白暴涨](assets/17-04-apa-proximal-distal-mirna-escape.svg)

---

## 二、只有普通短读长 `RNA-seq` 时怎么推算 `APA`？`DaPars`、`QAPA` 与 `APAlyzer` 对比

手上只有成百上千套现成 `TCGA / GEO` 标准 `Illumina RNA-seq` 怎么办？生信科学家开发了三类截然不同路径的短读 `APA` 推算算法，各自带着显著边界（图 17-04-2）：

![短读长推算APA工具流对标：DaPars覆盖台阶无库发现 vs QAPA基于PolyASite伪比对 vs APAlyzer区段比率](assets/17-04-dapars-vs-qapa-apalyzer-short-read.svg)

| 短读长 `APA` 推算算法 | 数学核心思路与特征 | 核心指标输出与使用陷阱预警 |
|---|---|---|
| **`DaPars / DaPars2`（Xia 等, *Nat Commun* 2014）** | **`de novo` 覆盖阶梯两段线性回归**：无需事先依赖已知 `PAS` 注释表，在参考注释末外显子内直接搜索“组间 RNA-seq 覆盖深度突然明显下掉一大截（从高平台跌到低平台）的最佳拟合拐点”，从而推算隐蔽近端位点比例 **`PDUI`**（Distal 使用指数） | 能抢先抓到数据库未标出的潜在近端转折！**陷阱**：极其脆弱于末端短基因外显子低覆盖噪声、3' 扩增测序建库衰减斜面，**容易把普通测序 3' 下降斜坡误判成伪 APA**！ |
| **`QAPA`（Ha 等, *Genome Biology* 2018）** | **知识库驱动 + 极速伪比对定量**：直接把权威高精度实验 `3'-end` 测序图谱库（如 `PolyASite / GENCODE`）的各个近端与远端 `3' UTR` 末端裁剪做成独立特征索引，交给 **`Salmon`** 极速执行 EM 算法拆算每个位点相对使用占比 **`PAU`**（Poly(A) Usage） | **抗测序噪音性能极优、速度飞快！** 且明确屏蔽了单一固定远端不代表完整真值的误差；缺陷是仅局限于库内已收录位点，且若邻近区两个 `PAS` 距离太近（`< 100–200 bp`）短读很难区分归属 |
| **`APAlyzer`（Wang & Tian, *Bioinformatics* 2020）** | `R/Bioconductor` 整合 `PolyA_DB` 精准库：分别划分近端公共核心区（`cUTR`）与延伸专属远端区（`aUTR`），联合统计 `3' UTR APA` 与 **内含子 `IPA`** 相对表达比（`RE`, Relative Expression）对比 | 原生兼顾极易被 `DaPars` 和 `QAPA` 忽略的 **内含子截断型 `IPA`（会产生截短蛋白变体）**；同样需防范总基因极低读段时的方差失真 |

---

## 三、长读长与直接 `3'-end` 测序（`PAS-seq / QuantSeq REV`）的绝对降维打击

与短读全靠“猜哪一段覆盖忽然掉台阶”截然不同，现代长读长 **`PacBio Iso-Seq` / `ONT Direct RNA`** 连同专门富集末端的 `QuantSeq 3' mRNA-seq / PAS-seq` 从分子物理末端自带真 **`poly(A)` 尾起点**直接读出来（`LAPA`、`TAPAS`）（图 17-04-3）：

![长读长与3端测序直接锁定单碱基polyA切割位点并扫描AAUAAA六聚体排雷Intrapriming](assets/17-04-longread-direct-pas-hexamer.svg)

1. **单核苷酸级高精度聚类（`Peak Clustering`）**：由于细胞内同一基因的 `CPSF` 切刀在物理位置上常允许轻微抖动 **`±10–20 nt`**（微型异质性 Microheterogeneity），生信流在去除 `Intrapriming` 假位点后，常规在 **`20–30 nt`** 窗口内聚合并算出所有真实端点的众数（Mode）作为一个规范 `PAS Cluster`，不仅精度达到单碱基，还能顺手直接测量同一分子跨整段 `CDS` 的剪接链是只配给了近端尾还是远端尾（揭示 **剪接–加尾协同偶联 Splicing-APA Coupling**）！
2. **双保险真 `PAS` 审计金标**：所有长读长声明的新发现 `APA` 簇，必须在切割上游 `-10` 到 `-30 nt` 区域检验是否富集出现 **`AAUAAA / AUUAAA` 经典六聚体基序**，且下游 `20 nt` 不存在 `≥ 60% A` 假引发片段，方可在投稿表格中大笔直书确认新 `PAS`！

---

## 关联关键词卡

* [可变多聚腺苷酸化APA近端短UTR逃逸机制](../关键词库/全长异构体与表观转录/可变多聚腺苷酸化APA近端短UTR逃逸机制.md)
* [短读长APA推算DaPars_QAPA与APAlyzer比较](../关键词库/全长异构体与表观转录/短读长APA推算DaPars_QAPA与APAlyzer比较.md)
* [长读长直测PolyA加尾信号AAUAAA精准定标](../关键词库/全长异构体与表观转录/长读长直测PolyA加尾信号AAUAAA精准定标.md)