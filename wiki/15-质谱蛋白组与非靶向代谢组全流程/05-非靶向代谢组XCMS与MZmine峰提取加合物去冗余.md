---
title: "从质谱特征到代谢物"
topic: "15-质谱蛋白组与非靶向代谢组全流程"
updated: "2026-12-30"
aliases: ["非靶向代谢组：XCMS / MZmine 峰提取、加合物去冗余与 QC 校正"]
---

# 从质谱特征到代谢物

> 一张表有三万个峰，样本里就有三万种代谢物吗？同一个分子可以带上不同的离子，也可以出现同位素峰和碎片峰。反过来，不同分子也可能给出十分接近的信号。

“特征”先指在某个保留时间和质荷比附近观测到的信号。要把它归给某种代谢物，还需要结合[加合物关系](../关键词库/质谱蛋白与代谢组/电喷雾ESI加合物同位素与CAMERA去冗余.md)、碎片和[质量控制样本](../关键词库/质谱蛋白与代谢组/代谢组PooledQC漂移校正与RSD过滤.md)等信息。

## 一、`raw → mzML` 质心化、`XCMS (centWave)`/`MZmine` 与非线性峰对齐

1. **前置格式转化与质心化（`Centroiding` via `ProteoWizard msconvert`）**：
   * 非靶向液质原始数据在仪器内部以连续波形轮廓模式（`Profile Mode`）储存体积巨大且尖锐度不利算法扫描；入库前第一步需用 **`msconvert`**（勾选 `peakPicking vendor msLevel=1-`）按厂商底层原厂高精度算法转化为质心化的标准开放格式 **`.mzML`**，同时剥离正/负离子双模式切换采集时的交叉扫描串扰。
2. **色谱峰提取核心算法对比：`XCMS (centWave)` vs `MZmine`**（图 15-05-1）：
   * **`XCMS (centWave)`（Tautenhahn 等 2008）**：先在极严苛质荷比容差带（如 Orbitrap/Q-TOF 设 **`ppm = 5–15`**）下把跨越连续多个扫描周期的近同质荷比离子流串成 **`ROI`（感兴趣区域）**，随后采用不同尺度的 **墨西哥帽连续小波变换（Continuous Wavelet Transform, CWT）** 逐一卷积扫描每个 `ROI`，专门精准抓出宽窄不齐（如设置 **`peakwidth = c(5, 30)` 秒**）的共洗脱窄峰或拖尾宽峰，剔除长条化学污染毛刺噪声。
   * **`MZmine 3/4`（`ADAP` 模块）**：在图形化交互界面、高速大队列多线程调度与局部峰反卷积解混（如双峰粘连精准切割）及 `GNPS` 无缝直连导出方面表现尤为强势。
3. **滞留时间对齐（`Obiwarp`）与缺峰回填（`fillChromPeaks`）**：
   * 色谱柱随着进样次序累积会微微老化导致同一分子在后半批样本里提前或延后飘出 **`0.1–0.5 min` 保留时间（`RT`）**；利用 **`Obiwarp`** 等动态时间规整模型把全部运行曲线统一扭回公共基准时间轴后再行跨样本归类合并（`groupChromPeaks`）。
   * 若某些低信号峰只在 80% 样本被 `centWave` 捕捉到而在剩余 20% 刚好擦边漏过，最后必须执行 **`fillChromPeaks`** 直接到原始 `.mzML` 对应 `m/z × RT` 小矩形框里积分还原真实背景低强度，彻底摆脱大面积虚假硬零值！

![非靶向代谢组mzML质心化XCMS centWave小波提峰Obiwarp对齐与缺峰回填流水线](assets/15-05-xcms-centwave-and-mzmine.svg)

---

## 二、电喷雾 `ESI` 加合物、同位素包络与 `CAMERA` 去冗余（干掉 `10×` 假特征）

如果同一个分子 M 分别以 `[M+H]+` 和 `[M+Na]+` 出现，表中就可能有两条质荷比不同的记录。再加上同位素峰和源内碎片，一个分子可能对应更多特征。同一保留时间附近出现的一组峰也可能来自恰好一起流出的不同分子。**可重复检测的特征数、去冗余后的候选数、最终确认的化合物数**应分别报告。

![ESI正负离子加合物13C同位素与源内裂解导致单一分子派生十余特征与CAMERA聚类去冗余](assets/15-05-esi-adducts-camera-grouping.svg)

1. **三类孪生伪独立特征家族**：
   * **多价/加合离子系列（Adducts）**：在正离子模式（`ESI+`）中，同一个完整中性分子 `M` 可以同时抢夺质子（**`[M+H]+`, +1.0073 Da**）、溶液或玻璃瓶浸出的钠钾铵离子（**`[M+Na]+`, +22.9892 Da**；**`[M+K]+`, +38.9632 Da**；**`[M+NH4]+`, +18.0344 Da**），甚至自身双聚体 **`[2M+H]+`**；负模式（`ESI-`）常见 **`[M-H]-`、`[M+HCOO]-`（甲酸根）与 `[M+Cl]-`**。
   * **天然重同位素簇（Isotopes）**：凡含有 10 个碳原子以上的有机分子，在主单同位素峰右侧几乎必带清晰可见且高度呈固定化学计量比例的 **`¹³C`（`+1.00335 Da`）、`²¹³C` 或特征溴/氯双峰**。
   * **源内中性丢失裂解（In-source Fragmentation）**：尚未进入碰撞池，部分脆弱糖苷、醇类或羧酸在离子源高温高压下已经直接甩掉一分子水（`-H2O`, `-18.0106 Da`）或二氧化碳（`-CO2`），制造出另一个完整看似独立的新 `m/z` 峰！
2. **用 `CAMERA` / `RAMClustR` / `CliqueMS` 合并归组、阻止多重检验灾难**：
   * 利用所有衍生离子 **“源自同一个中性母体 $\implies$ 必定具有严丝合缝一模一样的色谱洗脱保留时间 `RT` 峰值形状，并且跨所有样品的峰高强度呈高度线性正相关（`Pearson r > 0.85`）”** 的物理铁律，先按 `RT` 共洗脱聚类（`PCgroups`），再逐对扫描是否恰好命中 `1.00335 Da` 同位素或标准加合精确质量差（如 `[M+Na]+` 与 `[M+H]+` 精确恒差 **`21.9819 Da`**）。
   * 聚并去冗余后，**仅选取每个独立分子组分里的主代表离子峰（如 `[M+H]+`）进入后续 `BH-FDR` 多重检验与通路分析**，避免把同一个分子在 12 个加合物峰上重复算 12 次显著从而虚增通路富集分！

---

## 三、`Pooled QC` 序列漂移校正（`LOESS / SERRF`）与 `RSD` 强制滤波

假设固定组成的质量控制样本在开头、途中和末尾的同一个峰，强度从 100、90 依次降到 80。它提示测量响应可能随进样次序变化。如果对照恰好都排在前面，处理组都排在后面，组别与时间就会混在一起。校正曲线能反映参照样本观察到的趋势，不能保证区分所有处理效应与批次效应。

非靶向液质单针跑 `15–30 min`，一次百例临床队列连续跑机长达数天！随着离子源锥孔逐渐被蛋白脂质焦糊污染、柱压微爬，质谱总体信号灵敏度往往呈缓慢非线性衰退或阶梯跳动（Run-order Drift），导致第 1 天进的对照组天然整体比第 3 天进的治疗组高出一截（图 15-05-3）：

![Pooled QC混标随进样次序漂移曲线与LOESS_SERRF校正及RSD大于30%特征过滤](assets/15-05-pooled-qc-drift-and-rsd.svg)

1. **实验设计的命根子——全程贯序穿插混标 **`Pooled QC`** + 空白基线 `Blank`**：
   * 将全部生物学样本各自取出等量微升液体混匀成一管 **`Pooled Quality Control (QC)`**。
   * 上机随机化打乱真实实验样本顺序（严禁“先跑完所有对照，再连着跑完所有疾病组”造成时间漂移与组别完美共线死结！），并且在序列最前连打 `5–10` 针 `QC` 平衡柱压后，**每间隔 `6–10` 例真实样本固定穿插一针同管 `Pooled QC`（以及定期空白溶剂 `Blank` 监视进样残留 Carryover）**。
2. **两道硬质控校验防线**：
   * **非线性信号漂移校准**：对于每一条特征峰，由于每一针 `Pooled QC` 在物理化学上都是同一管一模一样的样品，任何强度变动 `100%` 全是机器运行时间带来的仪器漂移！利用 **`statTarget (QC-RLSC)` / `LOESS` 局部多项式回归** 或现代随机森林模型 **`SERRF`** 拟合一条连续时间漂移曲线，对夹在两针 `QC` 之间的真实实验样本逐一做精确除数回调还原。
   * **双重硬过滤门禁**：
     * **去空白假背景**：剔除在样本平均信号不及 `Blank` 空白针 `3–5×` 的溶出塑料管/流动相化学杂质。
     * **强制剔除高波动特征**：校准结束后重新核算全部 `Pooled QC` 重复针上每个特征的相对标准偏差（**`RSD = SD / Mean` 或中位数稳健 `RSD_robust`**）——行业普遍将 **`QC RSD > 20%–30%`**（严格标靶 `20%`，常规非靶向探索 `30%`）的不稳特征直接剔出后续差异检验矩阵！

---

## 四、实战工作流模板

### 4.1 质心化转换 + R `xcms`（`CentWave` / `Obiwarp` / `PeakDensity` / `fillChromPeaks`）与 `CAMERA` 加合物注释

```bash
# 1. 非靶向液质原始文件转质心化 mzML（正/负离子模式建议拆目录独立处理，勿混在一个 XCMS 对象里）
msconvert raw_pos/*.raw --mzML --zlib --filter "peakPicking vendor msLevel=1-" -o mzml_pos/
```

```r
library(MSnbase)
library(xcms)
library(CAMERA)

# 1. 读取正离子模式 mzML 与样本元数据（包含 sample_name, sample_group, injection_order）
pheno <- read.csv("metadata/samples_pos.csv", stringsAsFactors = FALSE)
raw_data <- readMSData(files = file.path("mzml_pos", pheno$file_name),
                       pdata = new("NAnnotatedDataFrame", pheno),
                       mode = "onDisk")

# 2. CentWave 小波峰检测（Orbitrap 典型 ppm=5~10；Q-TOF 典型 ppm=15~25）
cwp <- CentWaveParam(
  ppm = 10,
  peakwidth = c(5, 30),      # 液相色谱峰宽范围（秒），须按实测标准品半峰宽标定
  snthresh = 6,
  prefilter = c(3, 1000),
  noise = 500,
  integrate = 2
)
xdata <- findChromPeaks(raw_data, param = cwp)

# 3. Obiwarp 非线性保留时间对齐 + PeakDensity 跨样本特征聚并 + 缺峰原始积分回填
xdata <- adjustRtime(xdata, param = ObiwarpParam(binSize = 0.6))
pdp <- PeakDensityParam(
  sampleGroups = pheno$sample_group,
  minFraction = 0.5,         # 至少在某分组 50% 样本中检出
  bw = 5,                    # 保留时间带宽（秒）
  binSize = 0.015
)
xdata <- groupChromPeaks(xdata, param = pdp)
xdata <- fillChromPeaks(xdata, param = ChromPeakAreaParam())

# 4. CAMERA 同位素与 ESI 加合物聚类去冗余（按共洗脱 RT + 峰形相关性合并伪特征）
xset <- as(xdata, "xcmsSet")
xsa <- xsAnnotate(xset)
xsaF <- groupFWHM(xsa, perfwhm = 0.6)
xsaI <- findIsotopes(xsaF, ppm = 10, mzabs = 0.01, maxcharge = 3)
xsaC <- groupCorr(xsaI, cor_eic_th = 0.75)
xsaFA <- findAdducts(xsaC, polarity = "positive", ppm = 10, mzabs = 0.01)

peak_table <- getPeaklist(xsaFA)
write.csv(peak_table, "results/xcms_camera_features_pos.csv", row.names = FALSE)
```

### 4.2 Python 实战：`Pooled QC` 序列漂移校正（`QC-RLSC` / `LOESS`）、`RSD` 滤波与加合物/同位素冗余核查

```python
import numpy as np
import pandas as pd
from statsmodels.nonparametric.smoothers_lowess import lowess

def qc_rlsc_loess_correct(int_mat: pd.DataFrame, meta: pd.DataFrame,
                          rsd_cutoff: float = 0.30, blank_ratio: float = 3.0):
    """
    int_mat : rows = features, cols = sample_id
    meta    : columns = ['sample_id', 'sample_type' ('Sample'/'QC'/'Blank'), 'injection_order']
    执行：(1) Blank 背景比过滤；(2) 基于 Pooled QC 进样顺序的 LOESS (QC-RLSC) 漂移校正；
         (3) 校正后 QC RSD <= 30% 硬门禁筛选。（大队列多非线性交互时可替换为 SERRF 随机森林模型）
    """
    meta = meta.sort_values("injection_order").reset_index(drop=True)
    qc_meta = meta.loc[meta["sample_type"] == "QC"]
    smp_meta = meta.loc[meta["sample_type"] == "Sample"]
    blk_meta = meta.loc[meta["sample_type"] == "Blank"]

    # 1. 去空白背景：样本中位数须 >= blank_ratio * Blank 中位数
    if len(blk_meta) > 0:
        smp_med = int_mat[smp_meta["sample_id"]].median(axis=1)
        blk_med = int_mat[blk_meta["sample_id"]].median(axis=1).replace(0, np.nan)
        keep_blk = blk_med.isna() | ((smp_med / blk_med) >= blank_ratio)
        mat = int_mat.loc[keep_blk].copy()
    else:
        mat = int_mat.copy()

    # 2. 逐特征拟合 Pooled QC 随进样顺序的 LOESS 漂移曲线并回调所有样本
    all_orders = meta["injection_order"].to_numpy(dtype=float)
    qc_orders = qc_meta["injection_order"].to_numpy(dtype=float)
    corrected = pd.DataFrame(index=mat.index, columns=meta["sample_id"], dtype=float)

    for feat, row in mat.iterrows():
        qc_vals = row[qc_meta["sample_id"]].to_numpy(dtype=float)
        valid = np.isfinite(qc_vals) & (qc_vals > 0)
        if valid.sum() < 4:
            continue
        # LOWESS 平滑拟合 QC 漂移基线并在全部进样次序插值
        smooth = lowess(qc_vals[valid], qc_orders[valid], frac=0.6, return_sorted=True)
        trend_all = np.interp(all_orders, smooth[:, 0], smooth[:, 1])
        qc_median = np.median(qc_vals[valid])
        raw_all = row[meta["sample_id"]].to_numpy(dtype=float)
        corrected.loc[feat] = raw_all / np.maximum(trend_all, 1e-9) * qc_median

    # 3. 校正后重算 Pooled QC 的 RSD = SD / Mean 并按阈值过滤
    qc_corr = corrected[qc_meta["sample_id"]]
    qc_rsd = qc_corr.std(axis=1) / qc_corr.mean(axis=1)
    passed = corrected.loc[qc_rsd <= rsd_cutoff].copy()
    return passed, qc_rsd

def flag_adduct_isotope_pairs(feat_meta: pd.DataFrame, intensity_df: pd.DataFrame,
                              rt_tol_sec: float = 3.0, ppm_tol: float = 10.0, min_r: float = 0.85):
    """快速审计特征表中残留的 13C 同位素（+1.00335 Da）与 Na/H 加合对（+21.98194 Da）。"""
    shifts = {"13C_isotope": 1.003355, "Na_vs_H_adduct": 21.981943, "NH4_vs_H_adduct": 17.026549}
    df = feat_meta.sort_values("rt_sec").reset_index(drop=True)
    pairs = []
    for i in range(len(df)):
        for j in range(i + 1, len(df)):
            if df.loc[j, "rt_sec"] - df.loc[i, "rt_sec"] > rt_tol_sec:
                break
            dmz = abs(df.loc[j, "mz"] - df.loc[i, "mz"])
            for label, target_dmz in shifts.items():
                if abs(dmz - target_dmz) / max(df.loc[i, "mz"], 100.0) * 1e6 <= ppm_tol:
                    r = intensity_df.loc[df.loc[i, "feature_id"]].corr(intensity_df.loc[df.loc[j, "feature_id"]])
                    if r >= min_r:
                        pairs.append((df.loc[i, "feature_id"], df.loc[j, "feature_id"], label, round(float(r), 3)))
    return pd.DataFrame(pairs, columns=["feat_a", "feat_b", "relation", "pearson_r"])
```

---

## 五、常见排障自查表

| 典型故障现象 | 高概率底层根因 | 立即核查与工程修复动作 |
|---|---|---|
| `XCMS` 提取出 `50,000+` 特征，且大量显著差异峰之间仅差 `1.0034 Da` 或 `21.9819 Da` | 未做 `CAMERA` / `RAMClustR` 加合物与同位素去冗余，同一代谢物被拆成十余个衍生特征重复参与多重检验 | 运行 `CAMERA` 或 `flag_adduct_isotope_pairs` 聚并同源组分，每个 `pcgroup` 仅保留主代表离子峰（如 `[M+H]+`）进入下游统计与通路富集 |
| `Pooled QC` 在 `PCA` 图上并未聚成紧凑一点，而是拖成长条带状横穿全图 | 连续多日跑机出现严重离子源污染漂移，或实验设计把对照/疾病组整块连续进样导致漂移与分组完全共线 | 先运行 `qc_rlsc_loess_correct`（或 `SERRF`）检查校正后 `QC` 聚类收敛度及 `QC RSD ≤ 30%` 留存率；若未随机打乱进样顺序造成共线，需评估重测而非强行过拟合拉平 |
| `Obiwarp` 保留时间对齐报错或对齐后大量真实色谱峰严重劈裂成两个独立特征 | 不同色谱柱批次或异常空针（Blank/洗柱针）混入参考对齐曲线，或 `PeakDensityParam(bw)` 过窄/过宽 | 先用提取离子流图（`EIC`）检查内标/代表峰实测 `RT` 偏移幅度，剔除损坏坏针后仅以稳定 `QC` 或正常样本引导 `Obiwarp`，将 `bw` 调整为 `RT` 波动幅度的 `1.5–2×` |
| 校正后特征表超过半数变量 `QC RSD > 30%`，有效代谢物损失惨重 | 混标 `Pooled QC` 制备后在进样盘内反复冻融或降解、前序 `5–10` 针柱平衡针未剔除，或 `CentWave` 的 `peakwidth` / `noise` 参数与仪器脱节 | 核查前 5 针平衡 `QC` 是否误纳入统计；检查内标峰强是否随时间单调衰减（提示样品盘温度失控降解）；基于实测标准品峰宽重新标定 `peakwidth` 与 `ppm` |

---

## 关联关键词卡

* [代谢组XCMS_centWave与MZmine峰提取](../关键词库/质谱蛋白与代谢组/代谢组XCMS_centWave与MZmine峰提取.md)
* [电喷雾ESI加合物同位素与CAMERA去冗余](../关键词库/质谱蛋白与代谢组/电喷雾ESI加合物同位素与CAMERA去冗余.md)
* [代谢组PooledQC漂移校正与RSD过滤](../关键词库/质谱蛋白与代谢组/代谢组PooledQC漂移校正与RSD过滤.md)
