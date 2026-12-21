---
title: "定量蛋白组：TMT 比率压缩、SPS-MS3 与 MaxLFQ 延迟归一"
topic: "15-质谱蛋白组与非靶向代谢组全流程"
updated: "2026-12-19"
---

# `03｜定量蛋白组`：`TMT` 比率压缩、`SPS-MS3` 与 `MaxLFQ` 延迟归一

> **本篇定位**：定性看得准，不代表定量算得真。无标记定量（`LFQ`）为什么不能简单把肽段原始强度直接加和后除以上样总和？等重标记（`TMT / iTRAQ`）为什么明明真实差异高达 `10 倍`，跑到 `MS2` 定量却只敢吐出 `2.5 倍` 甚至淹没进噪音里？跨数百例患者分批打的 `TMT` 又该如何消除批次效应？

---

## 一、`MaxLFQ`（Cox 2014）：配对肽段比值重构与“延迟归一化”

在无标记定量（Label-Free Quantification）中，各样本彼此独立进样，不同实验管的上样总量偏差、某些样本天然缺失部分低信号肽段，使得“直接将各肽段信号简单相加再做样本总和归一化”在跨度大或高缺失蛋白上极其失真。`MaxLFQ`（Cox 等, *Molecular & Cellular Proteomics* 2014）给出了延续至今的黄金算法（图 15-03-1）：

![MaxLFQ配对肽段共享比值最小二乘重构与延迟归一化流程](assets/15-03-maxlfq-delayed-normalization.svg)

1. **只用“两两共有的精准肽段”算相对比值，拒绝缺失值拉偏总和**：
   * 在蛋白 P 内部比较任意两例样本 $i$ 与 $j$ 时，`MaxLFQ` 绝不去加总各自独有的碎片强弱，而是精确挑出 **在 $i$ 与 $j$ 中均同时高可信检出的共有肽段集合**，逐肽计算强度比的对数并取 **中位数（Median Pairwise Ratio）**，作为样本 $i$ 与 $j$ 之间该蛋白最不受单肽离群点破坏的真实倍数关系 $r_{ij}$。
   * 随后在所有成对样本关系上构建全局最小二乘线性方程组（最小化 $\sum (\log I_i - \log I_j - \log r_{ij})^2$），并按全部蛋白的原始总强度绝对标尺还原出既保持各样本相对倍比精密性、又可跨蛋白比拟的大概丰度量级。
2. **核心精髓——延迟归一化（`Delayed Normalization`）**：
   * 如果在建肽段比值前就草率用全局均值归一化每个进样运行，当某些处理组因分泌抑制或富集偏倚造成大量低丰度蛋白缺失时，均值基线早已歪曲；
   * `MaxLFQ` 先假设“绝大多数背景管家蛋白在不同样本之间保持恒定”，在算完两两特征比后才反解出每个样本最优的 **非线性/全局缩放系数 $N_s$**（通过使所有样本跨蛋白配对比值波动整体最小化来反推）。这一步被称为“延迟归一化”，从而以极大鲁棒性容忍了样本间实际蛋白质组动态范围剧烈变化的冲击（也是 `DIA-NN` 与 `MaxQuant` 核心定量骨干）。

---

## 二、`TMT / iTRAQ` 比率压缩危机（Ratio Compression）与 `SPS-MS3` 破解

多路等重化学标签（`TMT 10/11/16/18-plex` / `iTRAQ`）将最多 18 组样品肽段氨基端分别贴上“总分子质量一模一样、仅碳氮重同位素分布藏在报告基团 vs 平衡基团之间”的标签后混为一管进样——既消灭了进样批间缺失，又把机时成本除以 18。但它有一块极其致命的阿喀琉斯之踵：**比率压缩（Ratio Compression）**（图 15-03-2）：

![TMT MS2宽窗共分离干扰引起比率压缩与SPS-MS3同步母离子选择还原真实倍比](assets/15-03-tmt-ratio-compression-sps-ms3.svg)

1. **为什么 `TMT MS2` 会把 `10:1` 的剧烈差异压平缩水成 `2.5:1`？**
   * `MS1` 分选目标母离子送去碰撞池碎裂时，隔离窗宽度哪怕收紧到 `0.7–1.2 m/z`，在复杂细胞裂解液密集色谱峰下，依然不可避免地顺带放进了邻近质量相近、恰巧共同洗脱的**`1–3` 条毫无差异（`1:1:1:1...`）的背景干扰肽段（Co-isolation Interference）**！
   * 在常规 `MS2` 定量中，目标肽段和这些无关背景肽段在同一个池子里一起碎裂，吐出 **混在一起、根本分不清谁是谁的同一组低质荷比报告离子峰（Reporter Ions, e.g., `126–135N`）**！
   * 设想某样本真正差异靶蛋白是处理组 vs 对照组 `10 : 1`（例如 `100 : 10`），只要共分离背景噪音同时贡献了稳定 `50 : 50` 的同位素报告离子，仪器实测相加读数就变成了 **`(100+50) : (10+50) = 150 : 60 = 2.5 : 1`！** 不仅真实倍数严重缩水甚至误判为微小变化，有时若背景噪声呈相反微弱波动还会直接掩盖甚至颠倒微小差异方向。
2. **硬件级破局法：`SPS-MS3`（Synchronous Precursor Selection MS3, McAlister 等 2014）**：
   * 原理：在 `MS2` 阶段不再急着拿报告离子去定量，而是利用高分辨离子阱挑出确认专属来自于“目标靶肽段骨架自身”的多条干净 **`b/y` 主特征碎片峰（如同步并选 `Top-10` 干净子离子，排除杂峰）**，把这批纯洁的 `MS2` 片段再推进更高一级的 **`MS3` 高能碎裂（HCD）**。
   * 这批干净的子离子本身依然带着原汁原味、未被杂肽混入的 `TMT` 报告端——于是 `MS3` 震落下来的报告离子彻底甩掉了共分离背景污染，将原本压缩的 `2.5:1` 精准复原回接近真实物理倍率的 **`8:1–10:1`**（代价比 `MS2` 牺牲约 `15%–25%` 的循环扫描速度与轻微肽段鉴定数换取定量真实性；或通过 `FAIMS` 离子淌度额外隔绝共分离母离子辅助降噪）。

---

## 三、跨样本无标记 `MBR` 转移防线与多批次 `TMT` 桥接通道设计

1. **跨运行匹配（`MBR`, Match Between Runs）的“转移 `FDR`”隐患**：
   * 无论 `MaxQuant` 还是 `FragPipe / IonQuant`，面对 `DDA` 大队列缺失值都常默认提供 **`MBR`**：先对齐两针的保留时间，一旦发现样本 A 鉴定出某精确质量加准确保留时间窗内的肽段，哪怕样本 B 这张切片里没被 `Top-N` 抽签打出 `MS2` 二级谱，就直接从 B 的 `MS1` 同一时间窗里硬“挖回”母离子峰面积当成定量填上去！
   * **潜在灾难**：只要两例样本相差极大（如血清 vs 裂解液、或空白对照 vs 处理组）或 `RT` 对齐稍有飘移，未控制 **转移假发现率（`Transfer FDR` / `IonQuant FDR-controlled MBR`）** 的粗暴挖峰会把噪声背景基线或完全无关同质荷比峰强行安在缺失组上，平白把“真正不存在的零信号蛋白”填成假一致定量！必须开启 `MBR` 严格检验打分（如质量误差 `ppm`、同位素分布包络契合度与实验/诱饵匹配校验）。
2. **多套 `TMT` 超大队列实验（`> 18` 例样本）必须布设共有混合“桥接通道（Bridge / Reference Channel）”**：
   * 单套 `TMT-16` 最多同机跑 16 例样品；若你的队列有 120 位病人必须拆成 8 套 `TMT` 进样 8 轮怎么办？
   * 绝不能各自独立做内部中位数归一化后强行直接拼表！每套 `TMT` 内部共分选的肽段集合与共分离干扰底噪互有微差，不同套间毫无共同物理参考尺，拼在一起会产生毁灭性的批次割裂（Batch Effect）。
   * **黄金实验规范**：在拆标前从全部样本抽取等量微量上清汇成一管均匀混合标准品池（**`Pooled Bridge Reference`**），在**每一套（Set 1 ~ Set 8）中强制占用至少 1–2 个固定标记通道（如每套 `126` 都打完全一模一样的这管公共混池）**。下游首先将每套内部其余通道强度除以各自套内的 `Bridge` 通道实现跨套严格比率锚定，再做全局内参校准或 `limma::removeBatchEffect / ComBat` 精修消除剩余微差（图 15-03-3）。

![无标记MBR转移FDR隐患与多批次TMT公共桥接通道Bridge归一化设计](assets/15-03-mbr-fdr-and-tmt-bridge.svg)

---

## 四、实战工作流模板

### 4.1 `DIA-NN` 输出 `MaxLFQ` 矩阵 + R `MSstats` 差异建模与 MNAR 左截断缺失边界核查

```bash
# DIA-NN 启用 --reanalyse (MBR) 与 --matrices 自动产出基于 MaxLFQ 延迟归一化的蛋白矩阵 report.pg_matrix.tsv
diann \
  --dir mzml_dia/ \
  --fasta ref/uniprot_human_reviewed_cRAP.fasta \
  --fasta-search --predictor --gen-spec-lib \
  --qvalue 0.01 --reanalyse --matrices \
  --mass-acc 15 --mass-acc-ms1 15 --window 10 \
  --out results/report.tsv --threads 16
```

```r
library(MSstats)
library(data.table)

# 1. 读取 DIA-NN 长表（report.tsv）与实验分组注释表（Run, Condition, BioReplicate）
raw_diann <- fread("results/report.tsv")
annot <- fread("metadata/msstats_annotation.csv")

# 2. 转换为 MSstats 标准格式（在母离子与蛋白组双层强制 1% q-value）
quant_input <- DIANNtoMSstatsFormat(
  input = raw_diann,
  annotation = annot,
  global_qvalue_cutoff = 0.01,
  qvalue_cutoff = 0.01,
  pg_qvalue_cutoff = 0.01,
  use_log_file = FALSE
)

# 3. 延迟中位数归一化 + Tukey 中位数打磨汇总（TMP）
# MBimpute = TRUE 使用加速失效时间模型（AFT）按左截断 MNAR 处理缺失；
# 若需评估插补对结果的影响，可同时对照 MBimpute = FALSE 的非插补结果！
processed_imp <- dataProcess(
  quant_input,
  normalization = "equalizeMedians",
  summaryMethod = "TMP",
  censoredInt = "NA",
  MBimpute = TRUE,
  maxQuantileforCensored = 0.999,
  use_log_file = FALSE
)

# 4. 构造对比矩阵并做显著性检验（示例：Treat vs Control）
levels_cond <- levels(processed_imp$ProteinLevelData$GROUP)
comparison <- matrix(c(-1, 1), nrow = 1, dimnames = list("Treat_vs_Ctrl", levels_cond))
res <- groupComparison(contrast.matrix = comparison, data = processed_imp, use_log_file = FALSE)
fwrite(res$ComparisonResult, "results/msstats_diff_proteins.tsv", sep = "\t")
```

### 4.2 Python 实战：MNAR 左截断缺失值插补边界诊断 & 多批次 `TMT` 公共桥接通道（`Bridge`）归一化

```python
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

def audit_mnar_and_impute_safe(log2_mat: pd.DataFrame, group_map: dict, min_group_valid: float = 0.5,
                               downshift: float = 1.8, width: float = 0.3, seed: int = 42):
    """
    1) 检验缺失率与平均丰度的负相关性（确认是否符合 MNAR 检测限左截断机制）；
    2) 仅对至少在一组内有效检出率 >= min_group_valid 的蛋白执行有界左尾抽样（MinProb），
       防止对“全组全空”或“纯随机高丰度 MCAR 缺失”强行捏造假低值。
    """
    miss_rate = log2_mat.isna().mean(axis=1)
    mean_int = log2_mat.mean(axis=1)
    valid_both = miss_rate.gt(0) & mean_int.notna()
    rho, pval = spearmanr(miss_rate[valid_both], mean_int[valid_both])

    # 按分组过滤：至少有一个生物学分组满足 >= min_group_valid 检出率
    keep_mask = pd.Series(False, index=log2_mat.index)
    for grp in set(group_map.values()):
        cols = [s for s, g in group_map.items() if g == grp and s in log2_mat.columns]
        keep_mask |= (log2_mat[cols].notna().mean(axis=1) >= min_group_valid)

    filt = log2_mat.loc[keep_mask].copy()
    rng = np.random.default_rng(seed)
    imputed = filt.copy()
    for col in imputed.columns:
        obs = imputed[col].dropna()
        mu_shift = obs.mean() - downshift * obs.std()
        sd_shift = obs.std() * width
        na_idx = imputed[col].isna()
        imputed.loc[na_idx, col] = rng.normal(mu_shift, sd_shift, size=na_idx.sum())

    return {"mnar_spearman_rho": round(float(rho), 3), "mnar_p": float(pval), "kept_proteins": len(filt)}, imputed

def tmt_bridge_normalize(raw_tmt_by_plex: dict, bridge_col: str = "TMT126_Bridge") -> pd.DataFrame:
    """多套 TMT 队列基于各自套内公共 Bridge 通道完成跨批次比率锚定与列中位数对齐。"""
    norm_frames = []
    for plex_id, df in raw_tmt_by_plex.items():
        log2_df = np.log2(df.replace(0, np.nan))
        # 步骤 A：套内样本总强度中位数对齐（校正单通道上样微差）
        col_meds = log2_df.median(axis=0)
        log2_df = log2_df.sub(col_meds - col_meds.median(), axis=1)
        # 步骤 B：减去本套 Bridge 公共混池通道，转化为跨套可比的相对对数比值
        rel_df = log2_df.sub(log2_df[bridge_col], axis=0).drop(columns=[bridge_col])
        rel_df.columns = [f"{plex_id}_{c}" for c in rel_df.columns]
        norm_frames.append(rel_df)
    return pd.concat(norm_frames, axis=1, join="inner")
```

---

## 五、常见排障自查表

| 典型故障现象 | 高概率底层根因 | 立即核查与工程修复动作 |
|---|---|---|
| `TMT` 差异蛋白显著性很高（`FDR < 0.001`），但几乎所有 `|log2FC|` 都被压在 `0.2–0.5` 之间 | 常规 `TMT MS2` 宽隔离窗导致共分离干扰肽段引起严重比率压缩（Ratio Compression） | 核查质谱采集方法是否为 `MS2` 定量；若已测完数据切勿死守 `|log2FC| ≥ 1` 盲切，需结合阳性对照或靶向 `PRM` 验证真实倍数；新队列优先切 `SPS-MS3` 或 `FAIMS-MS2` |
| 多套 `TMT` 拼接后 `PCA` 样本严格按套号（Plex 1/2/3）分群，生物学差异完全被淹没 | 各套之间未布设或未正确扣除公共 `Bridge` 混池通道，直接拼合了原始报告离子强度 | 用 `tmt_bridge_normalize` 先按每套 `Bridge` 通道做比率锚定，再检查残余批次效应（仅在实验设计与批次非共线时辅以 `limma::removeBatchEffect`） |
| 无标记 `LFQ` 差异分析里冒出一批原本某组全缺失、插补后却算出极端显著 `FC` 的伪差异蛋白 | 对 `MCAR` 高丰度随机缺失错误套用了极低左尾 `MinProb` 插补，或未在 `MSstats` 对照无插补敏感性 | 运行 `audit_mnar_and_impute_safe` 检查缺失率与丰度的负相关（`rho < -0.5` 才支持左截断假设），并对高缺失蛋白要求至少在单组检出率 `≥ 50%–70%` |
| 开启 `MBR` 后原本预期不存在的外源敲除蛋白或空白组竟出现稳定定量值 | 跨运行匹配（`MBR`）缺少严格 `Transfer FDR` 校验，从噪声基线硬积分挖回假峰 | 在 `FragPipe / IonQuant` 中强制设置 `MBR FDR ≤ 0.01`，在 `DIA-NN` 中避免把基质差异悬殊的样本（如血清与组织裂解液）强行放在同一批次开启 `--reanalyse` |

---

## 关联关键词卡

* [无标记定量MaxLFQ与延迟归一化原理](../关键词库/质谱蛋白与代谢组/无标记定量MaxLFQ与延迟归一化原理.md)
* [TMT共分离干扰比率压缩与SPS_MS3](../关键词库/质谱蛋白与代谢组/TMT共分离干扰比率压缩与SPS_MS3.md)
* [运行间匹配MBR转移FDR与TMT桥接通道](../关键词库/质谱蛋白与代谢组/运行间匹配MBR转移FDR与TMT桥接通道.md)