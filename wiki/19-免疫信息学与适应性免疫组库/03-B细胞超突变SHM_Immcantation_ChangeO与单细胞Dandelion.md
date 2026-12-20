---
title: "B 细胞超突变 SHM：Immcantation / Change-O 与单细胞 Dandelion"
topic: "19-免疫信息学与适应性免疫组库"
updated: "2026-12-20"
---

# `03｜B 细胞超突变 SHM`：`Immcantation / Change-O` 与单细胞 `Dandelion`

> **本篇定位**：`TCR` 在离开胸腺后基因序列一生一成不变；而 `B` 细胞在生发中心一旦受抗原刺激激活，即开动激活诱导胞苷脱氨酶（`AID`）在抗体可变区疯狂引入高密度点突变——**体细胞超突变（`SHM`, Somatic Hypermutation）**，伴随达尔文式的抗体亲和力成熟（Affinity Maturation）与类别转换（`IgM → IgG/IgA`）！如何把相互差几个点突变的同一个始祖 `B` 细胞后代正确聚进一个谱系家族树，并在单细胞维度防止 `2α + 1β` 双重表达畸形链污染？

---

## 一、`Immcantation / Change-O`（Gupta 等 2015）：把超突变后代归回同一个祖宗树

正因为发生 `SHM` 的抗体后代碱基不再 100% 完全相同，如果死板按“100% 一模一样的 `CDR3` 字符串分组”，同一位母亲克隆演化出来的亲和力成熟子代会被人为炸碎成几百个孤立克隆！（图 19-03-1）：

![Immcantation / Change-O（Gupta 2015）流程：按相同V/J与等长junction局部极小值动态距离阈值聚出B细胞SHM演化系谱](assets/19-03-changeo-immcantation-shm-lineage.svg)

1. **`TIgGER` 个人化种系等位校准（防止把个人固有 SNP 误认成超突变！）**：
   * 在估算每个碱基上积累了多少 `SHM` 突变前，如果个体天生携带一个参考库未收录的新种系 `IGHV` 多态等位，软件会把整条基因天然存在的那 3 处多态全算成“高频体细胞突变”！**`TIgGER`** 首先从全组多克隆共有模式中逆向重构出受试者自己专属的真实种系 `IGHV` 基因型字典。
2. **`Change-O`（Gupta 等, *Bioinformatics* 2015）克隆聚类双峰谷底阈值法**：
   * 第一层精确锁定：**共享相同 `V` 基因、相同 `J` 基因，且拥有一模一样 `CDR3 / Junction` 碱基长度**；
   * 第二层动态距离切分（`SHazaM::distToNearest`）：计算每一条重链与其最近邻序列的归一化 **汉明距离（Hamming Distance）** —— 真实人体样本的最近邻距离直方图常呈标志性的 **“双峰分布（Bimodal）”**：左侧小山峰（距离 `< 0.1–0.2`）为同一家系经过 `SHM` 分化的同源子代，右侧高山峰为完全无关不同祖宗克隆；自动卡在 **两峰正中间最低谷点（Valley Threshold）** 即高纯切出所有真正演化相关家族成员 (`Clonal Lineage`)！
3. **重现生发中心达尔文选择压力（`Dowser / Alakazam / BASELINe`）**：
   * 建出同家族系统发育树（`IgPhyML`）后，对照抗原结合表面区域 **`CDR`** 与支撑骨架区 **`FWR`** 的非同义/同义替换过剩率（$\Sigma$ 统计量）：若 `CDR` 呈现强烈正向加速选择而 `FWR` 保持严密负选择结构守恒，即直锤证明发生了真实的抗原驱动亲和力成熟演化！

---

## 二、单细胞 `scVDJ-seq`：`scRepertoire` vs `Dandelion`（Suo 等, *Nat Biotechnol* 2024）

单细胞 **`10x Chromium 5' V(D)J + GEX`** 彻底打通了基因表达（细胞处于幼稚、记忆、衰竭还是浆细胞态）与配对完整受体序列（同时锁死一条细胞里的 **重链 + 轻链** 或 **`TCR α + β`**）（图 19-03-2）：

![单细胞scVDJ配对规则：排除多条重链/双联双胞畸形并对比Dandelion构建VDJ特征空间连接淋巴细胞发育](assets/19-03-dandelion-scvdj-doublet-filter.svg)

1. **核心排雷——多链/双胞异构体过滤（Multi-chain / Orphan Cleaning）**：
   * 常规 `Cell Ranger VDJ` 原表里经常藏着同一细胞 Barcode 同时标有 **`2` 条 `IGH` 重链 + `2` 条 `IGK` 轻链**（八成是液滴包进了 2 颗不同 B 细胞的 **Doublet**！），或者在 T 细胞出现一条 `TRA` 仅配两条 `TRB`（正常生理可允许约 10%–30% 双 `TRA` 等位不完全排除，但 **出现双重 `IGH` 或 `> 1` 完整重配双倍体组合几乎必为双胞或污染！**）。
2. **`scRepertoire`（Borcherding 等）vs `Dandelion`（Suo 等, *Nat Biotechnol* 2024）**：
   * **`scRepertoire` (`R/Seurat` 生态骨干)**：极其顺滑对接 `Seurat / SingleCellExperiment` 元数据，几行实现条形、饼图与 **克隆群重叠度（`Morisita / Jaccard`）、`STARTRAC` 迁移/扩增系数** 与高可信克隆投影 `UMAP` 叠加。
   * **`Dandelion`（Suo 等, *Nature Biotechnology* 2024）**：专为 `Scanpy / scverse` 与深度 `AIRR` 打造——不仅联合 **`Change-O` / `IgBLAST`** 严厉重注释原始组装并严卡重轻链/双胞规则，更独创将整个 `V(D)J` 序列特征编码成连续邻近图空间 **`V(D)J Feature Space`**（与转录组降维协同构筑平滑轨迹，清晰追踪胸腺 `DN → DP → SP` 发育与跨器官谱系发育路线）！（图 19-03-3）。

![单细胞多模态免疫整合：将TCR/BCR克隆扩增、类别转换IgG与转录组细胞衰竭态Exhaustion联合投影](assets/19-03-screpertoire-clonal-trajectory.svg)

---

## 四、数学直观：为什么 `CDR1/2 FWR` vs `CDR3` 的选择压力比 $\Sigma$ 能判定“真实抗原驱动”？

在 B 细胞生发中心亲和力成熟演化谱系树上，`BASELINe` 将观测到的非同义突变率（Replacement, $R$）与期望随机背景相比对，区分两大物理区域：
* **互补决定抗原接触面（`CDR1 + CDR2`）**：一旦随机点突变正好提高了对抗原口袋的亲和度，该子代细胞就在生发中心获得巨量存活信号，呈现出显著超出随机基线的正向选择过剩（**$\Sigma_{\text{CDR}} > 0$**）。
* **三维免疫球蛋白折叠骨架区（`FWR1–3`）**：该骨架只维持稳定 $\beta$ 折叠筒架构，一旦乱突变就会使抗体蛋白整体折叠塌陷失去分泌能力而被负向清洗，因而表现出强烈负向保守选择压（**$\Sigma_{\text{FWR}} < 0$**）。如果全长上各处突变杂乱散布且 $\Sigma_{\text{CDR}} \approx \Sigma_{\text{FWR}}$，则极大概率混入了未经校正的个人 SNP 或高 `PCR` 测序噪点。

---

## 五、实战代码流程：`Immcantation (TIgGER + Change-O)`、`Dandelion` 与 `scRepertoire`

```r
# 1. R Immcantation：TIgGER 发现个体化种系 SNP 并在 SHazaM 双峰谷底处自动划分 SHM 家系
library(tigger)
library(shazam)

geno <- inferGenotype(db_heavy, germline_db = ighv_ref)
novel <- findNovelAlleles(db_heavy, germline_db = ighv_ref)
dist_ham <- distToNearest(db_heavy, vCallColumn = "v_call", jCallColumn = "j_call",
                          model = "ham", normalize = "len", nproc = 8)
thresh <- findThreshold(dist_ham$dist_nearest, method = "density") # 寻找典型 0.1–0.2 双峰间谷底！
# 随后交 CLI 执行：DefineClones.py -d db.tsv --act set --model ham --norm len --dist $thresh
```

```python
# 2. Python Dandelion（Suo 2024）：严谨踢除 2 IGH 双胞并构筑 V(D)J 连续发育特征空间
import dandelion as ddl
import scanpy as sc

vdj = ddl.read_10x_vdj("all_contig_annotations.csv")
ddl.tl.find_clones(vdj, key="junction_aa")
# 自动过滤多条重链 Doublet 畸形细胞并与 Scanpy 单细胞转录流合并对齐
adata, vdj = ddl.pp.check_contigs(vdj, adata)
ddl.tl.generate_network(vdj, min_size=1) # 产出 V(D)J Feature Space 与 GEX 联跑轨迹！
```

---

## 六、体细胞超突变与单细胞 V(D)J 排障检查表

| 异常现象 | 底层原因剖析 | 排查与修补策略 |
|---|---|---|
| **`SHazaM distToNearest` 找不到双峰谷底（全部压成一团 `0.3–0.4`）** | 样本自身多克隆过于高度分散且有效深测细胞太少，或混入了多种无关链重排 | 切换使用 `spectral` 核密度寻谷或取全局预设 `0.15` 起步检查，并先过滤仅保留全长 `productive` 重链 |
| **原本无亲缘关系的两株细胞竟呈 `5–6` 个相同位点“假体细胞超突变”** | 受试者自身种系携带参考数据库未登记的新 **`IGHV` 多态等位** | 先运行 `TIgGER::findNovelAlleles` 替换个人专属种系字典再回推真实体细胞超突变负荷 |
| **`10x scVDJ` 过滤完双链后丧失了过半高表达细胞** | 细胞上样浓度过高引发液滴双胞率暴增（超过 `8%–10%`），或微弱环境游离链粘连污染 | 联用 `GEX` 端 **`Scrublet / DoubletFinder`** 与 `Dandelion` 仅按高 UMI 主链保留真单细胞；容忍 `10–30%` 正常双 `TRA` |

---

## 关联关键词卡

* [B细胞SHM体细胞超突变与ChangeO克隆树](../关键词库/免疫信息学与免疫组库/B细胞SHM体细胞超突变与ChangeO克隆树.md)
* [单细胞VDJ整合Dandelion特征空间与双链去噪](../关键词库/免疫信息学与免疫组库/单细胞VDJ整合Dandelion特征空间与双链去噪.md)
* [单细胞组库可视化scRepertoire克隆追踪](../关键词库/免疫信息学与免疫组库/单细胞组库可视化scRepertoire克隆追踪.md)