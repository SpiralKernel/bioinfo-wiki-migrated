---
title: "单细胞蛋白组 SCP 与脂质组学 MS-DIAL 注释实战"
topic: "15-质谱蛋白组与非靶向代谢组全流程"
updated: "2026-12-21"
---

# `07｜单细胞蛋白组 SCP` 与脂质组学 `MS-DIAL` 注释实战

> **本篇定位**：过去五年质谱生信扩张最快的两个高难前沿，一是把蛋白组灵敏度推向单颗哺乳动物细胞（`~100–300 pg` 总蛋白）的**单细胞质谱蛋白组（Single-Cell Proteomics, `SCP`）**，二是面对海量结构同分异构体爆炸的**脂质组学（Lipidomics）**。前者如果盲目堆高 TMT 载体通道就会掉进离子抑制与比率压缩深坑；后者如果套用常规代谢组拿 MS1 乱报双键位置就会被审稿人直接退稿。本篇打通 **`SCoPE2 / scp / plexDIA`** 与 **Liebisch (2020) 脂质注释层级 + `MS-DIAL` + 反相 `ECN` 校验**全链路。
>
> **前置衔接**：常规 `TMT` 共分离比率压缩与 `MaxLFQ` 原理见[第 03 篇](03-定量蛋白组TMT比率压缩SPS_MS3与MaxLFQ延迟归一.md)；代谢组 `MSI` 四级确证与特征提取见[第 05 篇](05-非靶向代谢组XCMS与MZmine峰提取加合物去冗余.md)与[第 06 篇](06-代谢物MSI四级置信标准GNPS分子网络与SIRIUS解析.md)。

---

## 一、单细胞质谱蛋白组（`SCP`）：`SCoPE2` 载体通道陷阱、`scp` 质控与 `plexDIA`

单颗哺乳动物细胞不像 DNA/RNA 那样可以靠 PCR 指数扩增，进样总量比常规 Bulk 蛋白组小了整整 `3–4` 个数量级。为在单细胞尺度拿到可鉴定肽段，领域演进出两条代表性路线：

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

很多分析人员把脂质组当成普通非靶向代谢组处理，结果闹出经典学术事故——仅凭高分辨 MS1 精确质量就在文章里大书特书“发现 `PC 16:0/18:1(9Z)` 显著上调”。脂质分子由极性头基与多条脂肪酰基链排列组合而成，存在四层逐级嵌套的**同分异构体爆炸**：① **总碳链与总双键数**（如 `PC 34:1`）；② **酰基链组合**（`16:0_18:1` vs `18:0_16:1`）；③ **甘油骨架 `sn-1/sn-2` 区域位置**（`16:0/18:1` vs `18:1/16:0`）；④ **双键精确位点与顺反构型**（`9Z` vs `11Z` vs `9E`）。

国际脂质分类与命名委员会（**LIPID MAPS / Liebisch 等, *J Lipid Res* 2020**）制定了刚性红线——**你的物理质谱证据走到哪一层，命名就必须严格停在哪一层，严禁越级编造未测定的结构细节！**

| Liebisch (2020) 注释层级 | 规范简写示例 | 所需最低物理质谱证据 | 严禁越级红线 |
|---|---|---|---|
| **1. Species level（总碳数:总双键数）** | `PC 34:1` | 高分辨 MS1 精确质量 + 头基诊断碎片（如 ESI+ `m/z 184.0733`）+ 合理保留时间 | 仅此证据**禁止**拆分具体两条链长！ |
| **2. Molecular species level（酰基链组成）** | `PC 16:0_18:1` | 常规 CID/HCD MS/MS 检出两条游离脂肪酸阴离子碎片（如 ESI- 甲酸加合 `[M+HCOO]-` 裂解出 `m/z 255.23` 与 `281.25`） | **必须用下划线 `_`** 连接，明确表示 `sn-1/sn-2` 位置未知！ |
| **3. `sn`-Position level（精确 `sn` 位点）** | `PC 16:0/18:1` | 经标准品校准的碎片相对丰度比、或专门的 `OzID / EAD / 离子淌度` 证据 | **只有确证 `sn-1/sn-2` 顺序后才允许使用斜杠 `/`**！ |
| **4. Full structure / DB-position level** | `PC 16:0/18:1(9Z)` | 臭氧诱导解离（`OzID`）、Paternò–Büchi 衍生化或电子激活解离（`EAD`） | 常规 Orbitrap/Q-TOF 碰撞池（CID/HCD）**绝对无法**直接定出双键位点与顺反！ |

---

## 三、`MS-DIAL`（Tsugawa 等, *Nat Biotechnol* 2020）规则库匹配与反相 `ECN` 校验

**`MS-DIAL 4/5`** 是当前脂质组学公认的开源旗舰引擎，其内置基于真实裂解规律构建的规则库（**LipidBlast / MS-DIAL Lipidomics Library**），针对不同离子化模式执行差异化鉴定：
* **正离子模式（`ESI+`）**：中性脂（`TG / DG / CE`）以 `[M+NH4]+` 形式响应最强，而磷脂酰胆碱（`PC`）与鞘磷脂（`SM`）在 `MS/MS` 中往往只给出强烈的胆碱头基峰 `m/z 184.0733`，缺乏酰基链碎片，因此单看正离子通常只能报到 **`Species level`（`PC 34:1`）**；
* **负离子模式（`ESI-`）**：流动相加入甲酸铵/乙酸铵后，`PC` 形成 `[M+HCOO]-` 或 `[M+CH3COO]-` 加合物，经 HCD 裂解清晰释放两条脂肪酰基阴离子（`[FA1-H]-` 与 `[FA2-H]-`），顺理成章升级至 **`Molecular species level`（`PC 16:0_18:1`）**！

### 反相色谱（RP-LC）等效碳数（`ECN`）防误注铁律
即使二级谱打分超过 `800`，源内裂解（如 `PC` 在离子源内脱链伪装成 `LPC`）或共洗脱嵌合谱仍会制造大量假注释。在反相 C18/C30 柱上，同一脂质大类（同极性头基）的洗脱保留时间（`RT`）严格遵循 **等效碳数（Equivalent Carbon Number, `ECN`）** 单调线性规律：
$$\text{ECN} = \text{CN} - 2 \times \text{DB}$$
其中 $\text{CN}$ 为总脂肪酰基碳数，$\text{DB}$ 为总双键数（每个双键使分子极性增强、反相保留减弱，大致等效于减少 `~2` 个亚甲基碳）。
> [!TIP]
> **手算防误注算例**：在某次反相脂质组分析中，`PC 32:0`（$\text{ECN}=32$）出峰于 `9.4 min`，`PC 36:1`（$\text{ECN}=34$）出峰于 `10.8 min`。那么 `PC 34:1`（$\text{ECN}=34 - 2\times 1 = 32$）必须紧密洗脱在 **`~9.2–9.6 min`** 附近；若软件把一个出峰于 **`3.5 min`** 的峰注释为 `PC 34:1`，它 100% 是假注释或源内裂解伪影，必须在自动化审计中被一票否决！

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
