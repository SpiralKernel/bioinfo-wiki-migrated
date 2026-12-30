---
title: "单细胞蛋白定量与脂质结构注释"
topic: "15-质谱蛋白组与非靶向代谢组全流程"
updated: "2026-12-30"
aliases: ["单细胞蛋白组 SCP 与脂质组学 MS-DIAL 注释实战"]
---

# 单细胞蛋白定量与脂质结构注释

> 两张表把同一信号写成 PC 34:1 和 PC 16:0/18:1。后一种写法更具体，却也声称知道两条链各有多长、分别在哪个位置。这些信息是从哪里来的？

第一节讨论单细胞蛋白组里辨认出肽段与量准每个细胞的信号有何区别。第二节从脂质名称里的下划线和斜杠出发，区分已经确定和仍不确定的结构。

相关阅读　[定量蛋白组中的比值压缩与跨样本匹配](03-定量蛋白组TMT比率压缩SPS_MS3与MaxLFQ延迟归一.md) · [从质谱特征到代谢物](05-非靶向代谢组XCMS与MZmine峰提取加合物去冗余.md) · [代谢物鉴定能精确到哪一步？](06-代谢物MSI四级置信标准GNPS分子网络与SIRIUS解析.md)

## 一、单细胞质谱蛋白组（`SCP`）：`SCoPE2` 载体通道陷阱、`scp` 质控与 `plexDIA`

单个细胞可提供的蛋白量有限。读单细胞质谱时，有两个问题要分开。第一，谱图中有多少信息能辨认出某条肽段？第二，来自目标细胞本身的定量信号够不够？加入载体后，第一个问题可能更容易回答，第二个问题仍取决于单细胞通道中的实际观测。

1. **多路标记载体策略（`SCoPE2`, Specht 等 *Genome Biology* 2021）及其定量陷阱**：
   在 `TMTpro 16/18-plex` 的一个通道里装入 **`100–200` 颗混合细胞作为“载体通道（Carrier / Booster Channel）”**，其余通道各装 1 颗单细胞（另留 1 个参考通道与 1 个空白阴性通道）。载体通道放大了 MS1 母离子信号并贡献足够的骨架碎片让二级谱被成功鉴定，但一旦贪心把载体倍数堆得过高（如 `> 200×–500×`），就会触发致命定量崩盘：
   * **AGC 空间电荷挤占（Ion Sampling Bottleneck）**：Orbitrap 离子阱每次自动增益控制（AGC）能装入的离子总数有物理上限；
   * **同位素杂质串扰与比率压缩**：载体通道（如 `126`）的 $^{13}\text{C}$ 同位素杂质（`~5%–8%`）会直接泄漏到相邻通道（如 `127C / 128N`，因此在 `SCoPE2` 设计中载体紧邻的 1–2 个通道必须强制留空！），叠加 MS2 共碎裂导致单细胞真实差异被严重压缩。

   > [!CAUTION]
   > **手算算例：为什么 `500×` 超大载体通道会让单细胞定量彻底失效？**
   > 设一次 MS2 扫描的 AGC 上限为 $5 \times 10^5$ 个离子，同批装入 `1` 个 `500×` 载体通道、`1` 个 `5×` 参考通道与 `12` 颗单细胞（合计 `517` 细胞当量）。则平均每颗单细胞分到的离子数仅为 $5\times 10^5 / 517 \approx 967$ 个；若目标肽段占比仅 `2%`，该单细胞实际进阱仅约 **`19` 个离子**！依据泊松计数噪声（$\text{CV} \approx 1/\sqrt{N}$），仅采样随机误差就高达 **`23%`**，远超生物学波动！这也是 Cheung 等（*Nat Methods* 2021）呼吁将载体严控在 **`20×–200×`** 并大幅拉高单细胞采集 `AGC` 与最大注入时间（`IT`）的物理根源。

2. **R/Bioconductor `scp` 质控体系（Vanderaa & Gatto, *Nat Protoc* 2023）与无标记 `plexDIA` 演进**：
   * **`scp` 专属过滤三板斧**：① 剔除载体紧邻泄漏通道与 `cRAP` 污染肽；② 计算 **样本/载体信号比（Sample-to-Carrier Ratio, `SCR`）**，过滤 `meanSCR` 异常偏高（如 `> 0.1` 或 `> 0.2`，提示背景污染或载体失效）的肽段；③ 计算每颗单细胞内部同蛋白多肽段的**中位变异系数（`medianCV`）**——空白孔（Blank）和裂解失败细胞的 `medianCV` 显著高于健康单细胞，借此精准切除空孔与死细胞，再做缺失值过滤与批效应校正。
   * **无载体新范式：`plexDIA`（Derks 等, *Nat Biotechnol* 2023）与窄窗无标记 DIA**：`plexDIA` 改用非同量异位标记 **`mTRAQ`（`Δ0 / Δ4 / Δ8`）** 在质量轴上物理错开 3 个样本，在 DIA 模式下同时采集 MS1 与 MS2，**彻底摆脱载体通道挤占与同量异位共碎裂压缩**；配合新一代高敏 `timsTOF SCP / Orbitrap Astral` 的窄窗无标记 DIA，单细胞鉴定深度已稳步突破 `3,000–5,000+` 蛋白。

---

## 二、脂质组学的同分异构体爆炸与 Liebisch (2020) 严格注释层级规范

先看两种可能的链组合。16:0 与 18:1 相加，总共 34 个碳、1 个双键。18:0 与 16:1 相加，也得到同样的总数。只知道总组成，还分不出是哪一种组合。

[LIPID MAPS 的简写说明](https://pmc.ncbi.nlm.nih.gov/articles/PMC7707175/)要求名称中的结构细节与证据相匹配。以下用二酰基磷脂酰胆碱（PC）举例。表中四行是逐步增加信息的示例，没有列出所有可能的结构层级。

| 名称示例 | 新增了哪一层信息 | 仍要注意什么 |
|---|---|---|
| `PC 34:1` | 两条脂肪酰链合计 34 个碳、1 个双键 | 未指定两条链各自的组成。 |
| `PC 16:0_18:1` | 两条链分别是 16:0 和 18:1 | 下划线表示未确定它们各自的 sn 位置。 |
| `PC 16:0/18:1` | 已有证据区分两条链在甘油骨架上的位置 | 斜杠仍未说明双键的具体位置。 |
| `PC 16:0/18:1(9Z)` | 还写出了双键在第 9 位且构型为 Z | 双键位置和构型都需要相应证据。单有精确质量不足以支持。 |

![脂质简写的总组成、链组成、位置和双键构型](assets/reading-15-lipid-names.svg)

*重点看第二行和第三行。下划线说明两条链的组成已经知道，斜杠还表示它们各自的位置也有证据支持。*

---

## 三、`MS-DIAL`（Tsugawa 等, *Nat Biotechnol* 2020）规则库匹配与反相 `ECN` 校验

**`MS-DIAL 4/5`** 是当前脂质组学公认的开源旗舰引擎，其内置基于真实裂解规律构建的规则库（**LipidBlast / MS-DIAL Lipidomics Library**），针对不同离子化模式执行差异化鉴定：
* **正离子模式（`ESI+`）**：中性脂（`TG / DG / CE`）以 `[M+NH4]+` 形式响应最强，而磷脂酰胆碱（`PC`）与鞘磷脂（`SM`）在 `MS/MS` 中往往只给出强烈的胆碱头基峰 `m/z 184.0733`，缺乏酰基链碎片，因此单看正离子通常只能报到 **`Species level`（`PC 34:1`）**；
* **负离子模式（`ESI-`）**：流动相加入甲酸铵/乙酸铵后，`PC` 形成 `[M+HCOO]-` 或 `[M+CH3COO]-` 加合物，经 HCD 裂解清晰释放两条脂肪酰基阴离子（`[FA1-H]-` 与 `[FA2-H]-`），顺理成章升级至 **`Molecular species level`（`PC 16:0_18:1`）**！

### 用等效碳数核对保留时间

在相同的反相色谱条件下，可以用同一脂质类别中的一组已知物来观察保留时间的变化趋势。等效碳数（ECN）是对这类趋势的一个粗略概括。
$$\text{ECN} = \text{CN} - 2 \times \text{DB}$$
$\mathrm{CN}$ 表示链的总碳数，$\mathrm{DB}$ 表示双键数。系数 2 是经验近似，同样的 ECN 并不意味着保留时间一定相同。

> [!TIP] 算一算 PC 34:1
> `PC 32:0` 的 ECN 为 32，`PC 34:1` 的 ECN 也是 $34-2\times1=32$。如果同一批次中的前者在 9.4 分钟出峰，后者却在 3.5 分钟出现，差别值得核对。仅凭这两个时间，还不能确定后者必然是误注，也不能凭空规定一个精确的合格时间窗。

---

## 四、实战代码：R `scp` 单细胞蛋白组质控与 Python `MS-DIAL` `ECN–RT` 审计

```r
# === 1. R/Bioconductor scp 单细胞蛋白组质控过滤核心流 ===
library(scp)
library(matrixStats)

# 从 FragPipe/MaxQuant PSM 表与样本设计表构建 QFeatures 对象
scp_qf <- readSCP(assayData = psm_table, colData = sample_meta,
                  runCol = "RawFile", quantCols = "Channel")
scp_qf <- zeroIsNA(scp_qf, i = names(scp_qf))
scp_qf <- filterFeatures(scp_qf, ~ Reverse != "+" & Potential.contaminant != "+")

# 计算样本/载体比 (SCR) 并剔除高污染/异常肽段 (meanSCR >= 0.1)
scp_qf <- computeSCR(scp_qf, i = names(scp_qf), colvar = "SampleType",
                     carrierPattern = "Carrier", samplePattern = "SingleCell",
                     sampleFUN = "mean", batch = "RawFile")
scp_qf <- filterFeatures(scp_qf, ~ !is.na(MeanSCR) & MeanSCR < 0.1)

# 聚合至肽段水平并计算单细胞内中位 CV，依据 Blank 分布切除空孔与低质细胞
scp_qf <- aggregateFeaturesOverAssays(scp_qf, i = names(scp_qf), fcol = "Sequence",
                                      name = paste0("pep_", names(scp_qf)), fun = colMedians, na.rm = TRUE)
scp_qf <- joinAssays(scp_qf, i = grep("^pep_", names(scp_qf)), name = "peptides")
scp_qf <- medianCVperCell(scp_qf, i = "peptides", groupBy = "Leading.razor.protein",
                          nobs = 5, norm = "div.median", colDataName = "MedianCV")
scp_clean <- subsetByColData(scp_qf, scp_qf$SampleType == "SingleCell" & scp_qf$MedianCV < 0.4)
```

```python
# === 2. Python 审计 MS-DIAL 脂质注释表：同一脂质类 ECN-RT 线性离群点拦截 ===
import re
import numpy as np
import pandas as pd

df = pd.read_csv("msdial_lipid_alignment.tsv", sep="\t")
df = df[df["Total score"] >= 70].copy()

def parse_ecn(name: str):
    pairs = re.findall(r"(\d+):(\d+)", str(name))
    return sum(int(c) for c, _ in pairs) - 2 * sum(int(d) for _, d in pairs) if pairs else np.nan

df["ECN"] = df["Metabolite name"].apply(parse_ecn)
df = df.dropna(subset=["ECN", "Average Rt(min)"])

# 按脂质亚类 (Ontology) 拟合 RT ~ ECN 线性模型，拦截 |残差| > 1.0 min 疑似误注
flags = []
for lipid_class, grp in df.groupby("Ontology"):
    if len(grp) < 5 or grp["ECN"].nunique() < 2:
        continue
    slope, intercept = np.polyfit(grp["ECN"], grp["Average Rt(min)"], 1)
    pred_rt = slope * grp["ECN"] + intercept
    resid = (grp["Average Rt(min)"] - pred_rt).abs()
    suspect = grp[resid > 1.0][["Metabolite name", "Ontology", "ECN", "Average Rt(min)"]].copy()
    suspect["Pred_RT"] = pred_rt[resid > 1.0].round(2)
    flags.append(suspect)

outlier_df = pd.concat(flags, ignore_index=True) if flags else pd.DataFrame()
print(f"检出违反 ECN-RT 规律的疑似误注脂质条目数: {len(outlier_df)}")
```

---

## 五、常见排障自查表与权威参考文献

| 异常现象 | 根因诊断 | 修复动作 |
|---|---|---|
| `SCoPE2` 空白孔（Blank）里居然也定量出上千个蛋白 | 载体通道（如 `126`）同位素杂质向紧邻 `127C / 128N` 通道泄漏，或进样交叉残留 | 设计实验时严格留空载体相邻 `1–2` 个通道，并启用 `scp::computeSCR` 与 `medianCV` 过滤 |
| 单细胞蛋白组不同批次聚类按“实验天/上机批次”而非细胞类型分开 | TMT 多批次间载体组成微差及单细胞极高缺失率引入强批次效应 | 使用公共 Reference 通道归一化，筛选高检出率蛋白后以 `ComBat / scBCA` 校正并用独立标志蛋白验真 |
| 脂质组结果表中把普通 CID/HCD 搜库结果写成 `PC 16:0/18:1(9Z)` | 工具导出默认结构模板或分析员未遵守 Liebisch (2020) 简写层级规范 | 批量回退为匹配实际物理证据的 `PC 16:0_18:1`（ESI- 确证链）或 `PC 34:1`（仅头基确证） |
| 反相脂质组里出现大量 `RT` 极早的 `PC / PE` 命中项 | 高丰度磷脂或甘油三酯在 ESI 源内裂解脱去脂肪链，假冒溶血磷脂或短链脂质 | 核查同一 `RT` 处是否存在高丰度母脂质共洗脱，并用 `ECN–RT` 回归拦截明显偏离直线的假注释 |

### 参考文献
1. **Specht H, Emmott E, Petelski AA, et al. (2021).** *Single-cell proteomic and transcriptomic analysis of macrophage heterogeneity using SCoPE2.* Genome Biology 22:50.
2. **Vanderaa C, Gatto L. (2023).** *Revisiting the thorny issue of missing values in single-cell proteomics.* Journal of Proteome Research 22(9):2775–2784.
3. **Derks J, Leduc A, Wallmann G, et al. (2023).** *Increasing the throughput of sensitive proteomics by plexDIA.* Nature Biotechnology 41:50–59.
4. **Liebisch G, Fahy E, Aoki J, et al. (2020).** *Update on LIPID MAPS classification, nomenclature, and shorthand notation for MS-derived lipid structures.* Journal of Lipid Research 61(12):1539–1555.
5. **Tsugawa H, Ikeda K, Takahashi M, et al. (2020).** *A lipidome atlas in MS-DIAL 4.* Nature Biotechnology 38:1159–1163.

---

## 延伸阅读与关联词卡

* [TMT 共分离干扰比率压缩与 SPS-MS3](../关键词库/质谱蛋白与代谢组/TMT共分离干扰比率压缩与SPS_MS3.md)
* [代谢组 MSI 四级鉴定置信标准与 MS1 陷阱](../关键词库/质谱蛋白与代谢组/代谢组MSI四级鉴定置信标准与MS1陷阱.md)
