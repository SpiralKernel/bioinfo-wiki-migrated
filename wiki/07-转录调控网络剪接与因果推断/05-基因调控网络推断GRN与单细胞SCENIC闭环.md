---
title: "05. 基因调控网络推断 GRN 与单细胞 SCENIC 闭环"
topic: "07-转录调控网络剪接与因果推断"
order: 5
depth: "GENIE3/GRNBoost2、cisTarget 剪枝、SCENIC+ 与 AUPRC 评估"
prerequisites: ["单细胞转录组（scRNA-seq）：质控、标准化与图聚类边界", "顺式调控模体 PWM 富集与染色质足迹分析"]
updated: "2026-12-17"
---

# 05. 基因调控网络推断 `GRN` 与单细胞 `SCENIC` 闭环

> **本篇定位**：第 01 篇讲的 `WGCNA` 只敢说“这群基因总是抱团起落”，既分不清谁指使谁，也看不见启动子上到底有没有绑定结合位点；而在单细胞时代，研究者迫切想画出一张有向**基因调控网络（Gene Regulatory Network, `GRN`）**：究竟是哪一个核心转录因子（Master Regulator TF）在直接驱动这群效应基因，以及它在哪个细胞亚群里被真正激活？本篇打通从树模型非线性共表达回归（`GENIE3 / GRNBoost2`）、**顺式模体修剪（`cisTarget`）**与 **`AUCell` 单细胞活性打分**（`pySCENIC`），到 **`scRNA + scATAC` 增强子驱动三元组 `SCENIC+`** 及调控网络稀疏评测标准（`AUPRC` vs `AUROC`）的完整方法论。
> **读完你将能**：① 看懂 **`pySCENIC`** 三步法如何用 `cisTarget` 基于 `NES > 3.0` 与前沿富集（Leading-edge）提取直属顺式候选靶标，从而构建有基序支撑的 **Regulon**；② 分辨离散 **`AUCell` 恢复曲线** 的教学含端点求和（**`11/15 = 0.7333` / `11/12 = 0.9167`**）与 **`pySCENIC 0.12.1 + ctxcore 0.2.0`**（`8/15 = 0.5333`）及 **R `AUCell`**（`8/9 = 0.8889`）真实代码口径差异，看懂为何排序能缓解（而非在有零值并列时完全免疫）测序深度差异；③ 理解 **`SCENIC+`（eRegulon）** 如何联合多组学增强子推断与独立 `CellOracle` 模拟，并分清稀疏 GRN 评测中 **`AUROC`、`AUPRC`、`Precision@k` 与 `Early Precision Ratio (EPR)`** 的核心差异。

---

## 1. 从共表达到有向调控网络：`GENIE3 / GRNBoost2` + `cisTarget` 剪枝

单靠转录组做调控推断面临一个根本困境：如果 `TF-A` 激活中间因子 `TF-B`，`TF-B` 再激活 `Gene-C`，那么 `TF-A` 和 `Gene-C` 的表达相关性一样极高，纯表达回归算法根本无法区分**直接调控（Direct target）**和**间接级联/共下游副效应（Indirect target）**！

**`SCENIC`（Single-Cell rEgulatory Network Inference and Clustering, Aibar et al., 2017）** 用优雅的三阶段“先撒网、再剪枝、后打分”破解了这一难题（详参 [基因调控网络 GRNBoost2 与 GENIE3](../关键词库/调控与因果/基因调控网络GRNBoost2与GENIE3.md) 与 [SCENIC 调控子 Regulon 与 AUCell 活性](../关键词库/调控与因果/SCENIC调控子Regulon与AUCell活性.md)）：

1. **阶段一（`GRNBoost2 / GENIE3` 回归共表达模块初筛）**：
   * 把每个靶基因表达量 $y_g$ 看作目标，用随机森林（`GENIE3`）或梯度提升决策树（`GRNBoost2`——基于 Dask 并行提速数十倍、专治几万细胞单细胞大矩阵！）预测哪些转录因子（候选 TF 集合）的组合最能非线性解释 $y_g$；
   * 输出原始有向候选权重边（`TF → Target importance`），**注意此步仍然包含大量间接共表达假阳性，绝不能直接当真调控关系发论文！**
2. **阶段二（`cisTarget` 顺式调控模体富集剪枝 $\to$ `Regulon`）**：
   * 对每个 `TF` 拉出的共表达目标基因集，提取它们转录起始位点（TSS）上下游区域（如 `10 kb up/down` 与 **`500 bp up / 100 bp down`** 排名库，注意版本匹配 `pySCENIC 0.12+` 的 **Feather v2** 格式），做无偏基序富集检验（`NES > 3.0`）并从恢复曲线的 **前沿子集（Leading edge）** 提取含直接基序支撑的候选靶标；
   * **大浪淘沙**：去除缺少对应 TF（或同族注释模体）基序支撑的间接共表达连边，留下“TF + 受顺式基序支撑的高可信候选靶基因团”作为 **调控子（Regulon）**（仍属候选推断，须配合表达与物理占据/扰动验证！）；
   * *典型坑点*：**一个物种如果没有匹配高质量预建顺式 Feather 排名数据库（例如非模式作物或鱼类），切忌硬套小鼠/人类库去跑 `cisTarget`！** 须使用 `create_cisTarget_databases` 基于该物种自身基因组 FASTA + 基因 TSS/峰区间 + 匹配基序从零现建本地库！

![GRNBoost2 候选树权重提取、cisTarget 顺式基序剪枝剔除间接连接生成 Regulon 流程图](assets/07-05-grnboost2-cistarget-scenic-pipeline.svg)

---

## 2. 单细胞级 `AUCell` 活性量化：排序抗噪机制与软件实现口径对比

拿到 `Regulon` 基因列表后，如何评估某个细胞里 `TF-A` 究竟有多活跃？由于单细胞测序（`scRNA-seq`）存在大量零值（Dropout）与细胞间总 UMI 深度巨大落差，直接把靶基因均值拉齐极易受总测序深度左右。**`AUCell` 在每个单细胞内部对全部基因按表达量降序排列计算恢复曲线下面积（AUC）**：对于同一向量做任意严格单调正缩放时内部排序不变，但需要注意**真实深度变化往往同时改写零值数量与大量零值并列打散（Ties，`--seed`）**，因此它能**极大缓解**而非绝对机械免疫所有深度差异！

* **手算玩具算例（对比教学含端点积分 vs `pySCENIC / R AUCell` 源码口径）**：
  设总检测基因库共 `10` 个基因，设顶部恢复阈值 `auc_threshold = 0.50`（前 `50%`，对应软件默认 `--auc_threshold 0.05` 在实操大库中的教学缩比），某 Regulon 含 `n = 3` 个靶基因，某单细胞中排在第 **`{1, 2, 4}`** 位（1-based 排位）：
  1. **含端点离散教学求和（$k=1 \dots m=5$）**：前 5 名累计命中序列为 **`[1, 2, 2, 3, 3]`**，累加面积 `1+2+2+3+3 = 11`——比矩形总面积 `5 × 3 = 15` 得 **`11/15 = 0.7333`**（若比自身理论可达上限 `1+2+3+3+3 = 12` 则得 `11/12 = 0.9167`）；
  2. **`pySCENIC 0.12.1 + ctxcore 0.2.0` 实际无权重源码口径**：`0.50 × 10` 在零基排名下取截点 `4`（对应 1-based 前 4 位），积分为 **`1 + 2 + 2 + 3 = 8`**，除以矩形 `5 × 3 = 15` 输出 **`8/15 = 0.5333`**；
  3. **R `AUCell` 包源码口径**：采用同一积分 `8` 除以该积分尺度下 3 基因最大可达面积 `4 + 3 + 2 = 9`（即排 1,2,3 时的步阶和），输出 **`8/9 = 0.8889`**！
  （不同版本/语言的绝对分母定义差异不影响同软件内跨细胞比较，但绝对不可把 R `AUCell` 与 `pySCENIC` 的数值直接混比！）

> **多组学进化：`SCENIC+`（eRegulon）弥补纯 RNA 启动子局限**
> 传统单细胞 `pySCENIC` 只扫描基因 TSS 附近固定窗口，容易漏掉远端调节基因表达的**增强子（Enhancer）**与染色质开闭态。
> **`SCENIC+`（Bravo González-Blas et al., 2023）** 接入同细胞（`10x Multiome`）或配对元细胞（Metacell）的 **`scATAC-seq` + `scRNA-seq`**，联合区域–基因相关性与重要度筛选候选三元关系：**TF 表达量 $\xrightarrow{\text{motif}}$ 开放增强子峰（Region，示意图以 `50–500 kb` 远端成环为例，实际搜索范围由配置参数决定） $\xrightarrow{\text{region-to-gene}}$ 靶基因表达**（组成候选 **`eRegulon`**）；进一步可结合 **`SCENIC+` 自带扰动模拟或独立工具 `CellOracle`** 开展 `in silico` TF 敲除分化流向推演（注意它们均属计算预测，最终仍须实验验证！详参 [单细胞多组学 SCENIC+ 与 enhancer 调控](../关键词库/调控与因果/单细胞多组学SCENIC+与enhancer调控.md)）！

![SCENIC+ 增强子可及性-基序-靶基因表达三元组 eRegulon 与 CellOracle 模拟敲除图](assets/07-05-scenic-plus-enhancer-driven-grn.svg)

---

## 3. 调控网络评估红线：极度稀疏下的 `AUROC` vs `AUPRC` / `Precision@k` / `EPR`

评估一个 GRN 算法或论文推断出的调控网络究竟准不准时，绝不可只看一张看似还不错的 `AUROC` 就宣告成功！原因与统计基座第 04 篇一脉相承——**全基因组尺度调控网络是极度类别不平衡（Extreme Class Imbalance）的稀疏图**：
* **数量级现实与四项指标严格区分**：假设候选全集包含 `500` 个 TF 与 `5,000` 个靶基因共 `2,500,000` 条潜在有向边（评测时须透明公开候选边全集范围、是否排除自环、以及 ChIP/扰动金标准以外未知边的处理方式），若真调控边仅占 **`1%–2%`**（正负比约 `1:49` 到 `1:99`）：
  * 注意在数学上**彻底无信息随机排序的期望 `AUROC = 0.50`**（`AUROC = 0.80+` 表明模型确实明显优于随机猜测，但因为在海量负边中只需容忍如 `FPR = 2%`——即对应约 **`49,000–49,500` 条假阳性边**——也能覆盖很多正边，致使 `AUROC` 往往对排序前端的大量假阳性极不敏感！）；
  * 在 **`AUPRC`（精确率–召回率曲线梯形积分面积）** 与前沿截断指标上则一目了然：当假阳性迅速淹没排名靠前连边时，整体 **`AUPRC`（如教学示意 `0.05`）** 及前 $k$ 条精确率 **`Precision@1,000`** 会大幅落入低谷！此外 `BEELINE` 基准（Pratapa et al., 2020）定义的 **早期精确率比（`Early Precision Ratio, EPR`）** 则是以**金标准正边总数为截断名次 $k$** 计算精确率（妥善处理并列得分），再除以同一候选边全集上的随机正例密度！
* **硬核验证标准**：① 任何 GRN 评测必须同步报告全集背景下的 **`AUPRC`、`EPR` 及固定排名 `Precision@k`**（不可单报 `AUROC`）；② 相关性与基序剪枝均属候选推断，主调控因子的定向因果效应必须衔接 **`Perturb-seq / CRISPRi` 敲低**（功能）与 **`ChIP-seq / CUT&Tag`**（物理结合）双证据闭环！

![AUCell 排序恢复曲线手算 11/15 与极端稀疏 GRN 中 AUROC 虚高 vs AUPRC 真实评估图](assets/07-05-aucell-sparsity-and-auprc-eval.svg)

---

## 4. 实战工作流模板：`pySCENIC` 命令行三步标准闭环

```bash
# --- 准备工作：从 Scanpy AnnData 导出含标准 Gene 与 CellID 的温和过滤原始计数矩阵到 .loom ---
# 注意：GRNBoost2 接受原始 Counts 或温和筛选表达矩阵（确保 TF 名单与基因名及 cisTarget 库 ID 一致）；切忌拿 Z-score 喂入！

# --- 步骤 1：GRNBoost2 高速树模型提取 TF → 靶基因共表达权重（--seed 控制回归器随机状态） ---
pyscenic grn \
  filtered_scrna.loom \
  allTFs_hg38.txt \
  -o adj.tsv \
  --method grnboost2 \
  --num_workers 16 \
  --seed 42

# --- 步骤 2：cisTarget 顺式基序修剪（pySCENIC 0.12+ 必配同物种 Feather v2 排名库与对应基序注释版本！--mask_dropouts 默认关闭） ---
pyscenic ctx \
  adj.tsv \
  hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather \
  hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather \
  --annotations_fname motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl \
  --expression_mtx_fname filtered_scrna.loom \
  --output regulons.csv \
  --mask_dropouts \
  --num_workers 16

# --- 步骤 3：AUCell 计算单细胞内各 Regulon 活性得分（默认 --auc_threshold 为 0.05；--seed 控制并列排名打破方式） ---
pyscenic aucell \
  filtered_scrna.loom \
  regulons.csv \
  --output scenic_auc_out.loom \
  --auc_threshold 0.05 \
  --num_workers 16 \
  --seed 42
# 随后用 RSS (Regulon Specificity Score) 提取亚群特异关键调控因子（如整合 scATAC 进一步上 SCENIC+）！
```

---

## 5. 配套关键词与参考文献

### 本篇关联关键词卡片
* **调控网络与单细胞推断（本篇新增）**：[基因调控网络 GRNBoost2 与 GENIE3](../关键词库/调控与因果/基因调控网络GRNBoost2与GENIE3.md) · [SCENIC 调控子 Regulon 与 AUCell 活性](../关键词库/调控与因果/SCENIC调控子Regulon与AUCell活性.md) · [单细胞多组学 SCENIC+ 与 enhancer 调控](../关键词库/调控与因果/单细胞多组学SCENIC+与enhancer调控.md)
* **前序衔接**：[顺式模体富集 HOMER 与 GC 背景匹配](../关键词库/调控与因果/顺式模体富集HOMER与GC背景匹配.md) · [分类评估 ROC 与 PR 及过拟合防线](../关键词库/统计与实验设计/分类评估ROC与PR及过拟合防线.md)

### 参考文献
1. **Aibar S, González-Blas CB, Moerman T, et al. (2017).** *SCENIC: single-cell regulatory network inference and clustering.* Nature Methods 14:1083–1086.
2. **Moerman T, Aibar Santos S, Bravo González-Blas C, et al. (2019).** *GRNBoost2 and Arboreto: efficient and scalable inference of gene regulatory networks.* Bioinformatics 35(12):2159–2161.
3. **Bravo González-Blas C, De Winter S, Hulselmans G, et al. (2023).** *SCENIC+: single-cell multiomic inference of enhancers and gene regulatory networks.* Nature Methods 20:1355–1367.
4. **Pratapa A, Jalihal AP, Law JN, Bharadwaj A, Murali TM (2020).** *Benchmarking algorithms for gene regulatory network inference from single-cell transcriptomic data (BEELINE).* Nature Methods 17:147–154.
