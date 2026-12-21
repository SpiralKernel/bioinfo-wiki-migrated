---
title: "质谱采集模式 DDA 与 DIA、MSFragger 与 DIA-NN 检索"
topic: "15-质谱蛋白组与非靶向代谢组全流程"
updated: "2026-12-19"
---

# `01｜质谱采集模式 DDA 与 DIA`、`MSFragger` 与 `DIA-NN` 检索

> **本篇定位**：高分辨串联质谱（`LC-MS/MS`）是一切蛋白组上游分析的原始矿脉。为什么传统 `DDA` 跑大队列时半数蛋白满屏 `NA` 缺失值？为什么现代单细胞与临床队列全面转向 `DIA`？`MSFragger / FragPipe` 靠什么做到比传统引擎快十倍甚至敢开 `±500 Da` 开放检索？以及 `DIA-NN`（Demichev 等, *Nature Methods* 2020）如何在没有预先建库的情况下也能高精定量？

---

## 一、`DDA Top-N` 随机缺失机制 vs `DIA` 全窗口循环碎裂

液相色谱柱在不同保留时间（`RT`）下把成千上万条酶解肽段推入质谱仪电喷雾离子源（`ESI`），但二级碎裂（`MS2`）的扫描速度存在物理极限——`DDA` 与 `DIA` 给出了两条截然不同的采样策略（图 15-01-1）：

![DDA Top-N随机缺失与DIA全覆盖循环隔离窗对比](assets/15-01-dda-topn-vs-dia-windows.svg)

1. **数据依赖采集（`DDA`, Data-Dependent Acquisition）的“随机缺失（`Missingness`）宿命”**：
   * 在每个扫面周期内，质谱先做一针高分辨一级全扫（`MS1`），随后机器只挑信号强度排名前 `Top-10` 至 `Top-20` 的母离子，依次放进极窄的隔离窗（约 `1.2–2.0 m/z`）打碎测二级谱（`MS2`）。
   * **致命后果**：在共洗脱高峰拥挤期，第 21 名的中等丰度或低丰度肽段在样本 A 侥幸排进第 19 名被触发碎裂，在样本 B 因共洗脱干扰滑落到第 23 名便被直接跳过！这就造成跨样本矩阵存在大量“明明分子就在那里、只因随机抽签没抽中”的技术性 `NA` 缺失，极易误判或大幅削弱统计检验效能。
2. **数据非依赖采集（`DIA`, Data-Independent Acquisition / `SWATH-MS`）的全覆盖哲学**：
   * 不再临时按强度挑母离子，而是预先把全质荷比扫描区间（如 `400–1200 m/z`）切成若干较宽或可变宽度、边缘微重叠（如 `10–25 m/z`）的连续隔离窗口（`Windows`），不论丰度高低、每个循环一律顺序全覆盖放进去共碎裂。
   * **代价与解卷积核心**：同一个宽隔离窗内往往同时挤进 `5–20` 条不同共洗脱母离子，导致一张 `MS2` 谱图变成极度混杂的 **嵌合谱（Chimeric Spectrum）**。破解嵌合谱靠的不是“孤立地看一张 `MS2` 谱”，而是利用 **同一条母肽段的所有 `b/y` 碎片离子必须在色谱时间轴 `RT` 上完全同步起峰、同峰型、同比例回落（Co-elution XIC Profile）**，在时间维度将多条肽段干净拆解（解卷积）并实现极低缺失率定量。

---

## 二、现代高速搜索引擎双璧：`MSFragger / FragPipe` 与 `DIA-NN`

面对千万级谱图与百万级理论肽段，上代逐一穷举比对的引擎已不堪重负，现代流程围绕两大里程碑架构运行（图 15-01-2）：

![MSFragger FragPipe碎片索引开放检索与DIANN深度神经网络定量全流程](assets/15-01-msfragger-and-diann-pipeline.svg)

1. **`FragPipe` 生态基石：`MSFragger`（Kong 等, *Nature Methods* 2017）的倒排碎片索引（`Fragment-Ion Indexing`）**：
   * 传统引擎拿实验谱逐个去撞理论序列库，复杂度随搜库窗口宽度呈爆发级增长；`MSFragger` 将过程彻底颠倒，事先把全蛋白组的全部理论二级碎片按 `m/z` 建立全局稀疏哈希倒排索引表，查询单张实验谱只需一次常数级查表累加。
   * **革命性能力——开放检索（`Open Search`, 如 `[-150, +500] Da`）**：因为不再受窄母离子质量容差（`±10 ppm`）束缚，`MSFragger` 无需预先猜想所有修饰类型，就能在极短时间内一次性撞出样本中真实存在但未写在参数里的未知修饰、氨基酸置换、糖基化与交联偏移；串联 **`Percolator`（半监督 SVM 重打分）** 与 **`Philosopher`** 后即可高精度导出蛋白鉴定量表与实验谱图库（`spectral library`）。
2. **`DIA` 王牌引擎：`DIA-NN`（Demichev 等, *Nature Methods* 2020）**：
   * 专为极度复杂混杂的 `DIA` 嵌合洗脱曲线打造，首先提取目标肽段与诱饵（`Decoy`）多维碎片 `XIC` 轮廓及保留时间对齐（`iRT` 非线性校偏），构建 **峰值、共洗脱相关性、质量误差、峰对称性与跨片段干扰统计特征**。
   * **核心飞跃——全自动深度神经网络（`DNN`）集成打分与干扰剥离**：在多轮动态迭代中训练轻量前馈神经网络去判别真实共洗脱信号与共窗口随机噪音（把假发现率压到底线），并在定量阶段自动识别并剔除被其他共洗脱离子污染的个别子离子（`Fragment Interference Removal`），再结合 **`QuantUMS`** 与 `MaxLFQ` 产出超高完整度且高稳定性的蛋白定量表。

---

## 三、`DIA` 两大检索路线：实测谱图库 vs `in silico` 无库预测边界

拿着 `.raw / .mzML` 进 `DIA-NN` 前，最常卡住项目负责人的抉择是“到底花钱先跑几针分段 `DDA` / 气体分馏 `GPF` 建实测库，还是直接开 `DIA-NN` 深度学习无库模式（Library-free）”？（图 15-01-3）：

![实测DDA或GPF谱图库与DIANN无库in silico预测检索路径权衡](assets/15-01-dia-library-free-vs-dda-lib.svg)

| 对比维度 | 基于实测高质量谱图库（`DDA / GPF-DIA` 建库） | `in silico` 深度学习无库预测（`Library-free`） | 工程实战与防坑准则 |
|---|---|---|---|
| **核心原理** | 先用合并样本做高pH反相分级 `DDA`（如 6–24 馏分）或窄窗 `GPF-DIA`，靠 `FragPipe` 建高质量实测碎片离子强度与 `iRT` 库 | 直接向 `DIA-NN` 输入标准 `FASTA`，由内置深度学习模型现场从头预测每条理论肽段的理论 `MS2` 碎片强弱比例与 `RT` | 如今 `DIA-NN` **两步法（Empirical Lib Pass）**：第一轮拿 `FASTA` 预测库初筛高可信肽段生成样本自建“伪实测库”，第二轮再精扫全体样本 |
| **灵敏度与覆盖深度** | 对极低丰度膜蛋白/特定非寻常裂解酶或特种修饰谱型还原度**最逼近仪器物理极限** | 对常规胰酶（Trypsin）标准人/鼠模型已**逼近甚至在单细胞/微量样反超小分级 DDA 库** | 注意非规范酶（如 GluC/Chymotrypsin）或非典型罕见修饰，深度学习预测准确率会打折 |
| **搜索空间与算力陷阱** | 搜库空间小且精准，只查库里真实见过的肽段序列，背景假阳性压力小，速度极快 | 一旦盲目勾选 `Variable Modifications > 2` 或跨多物种混合宏蛋白组 `FASTA`，预测库瞬间膨胀数千万倍，不仅计算暴走，**严格 1% FDR 门槛也会被大量虚空候选拖垮反而丢失真检出** | 无库模式下**务必保持干净单一物种精简参考库、严格限制可变修饰数量（通常仅保留 `Oxidation (M)` 且上限 `1–2`），必要时采用“混合建库”折中** |

---

## 四、实战工作流模板

### 4.1 原始谱图转 `mzML` 与 `DIA-NN` 两步无库（Library-free）检索

```bash
# 1. Thermo .raw 转标准索引 mzML（Linux 推荐 ThermoRawFileParser；或 Windows/Wine 使用 ProteoWizard msconvert）
ThermoRawFileParser.sh -d=raw_files/ -o=mzml_files/ -f=2
# 若使用 msconvert（确保执行厂商级质心化，勿把 Profile 模式直接塞进搜库引擎）：
# msconvert raw_files/*.raw --mzML --zlib --filter "peakPicking vendor msLevel=1-" -o mzml_files/

# 2. DIA-NN 无库深度学习预测 + 两步法（Empirical Library Pass）定量骨架
# --fasta-search --predictor : 启用 FASTA 理论酶切 + 深度学习预测碎片强度与 iRT
# --gen-spec-lib --reanalyse : 第一轮筛选高可信肽段生成样本实测库，第二轮开启 MBR 精扫全队列
# --mass-acc / --mass-acc-ms1: 明确设定 MS2/MS1 质量容差（ppm）；设为 0 时由 DIA-NN 自动估测
# --window                   : 色谱洗脱扫描窗口宽度（扫描周期数）；设为 0 时自动估计
diann \
  --dir mzml_files/ \
  --fasta ref/uniprot_human_reviewed_cRAP.fasta \
  --fasta-search \
  --predictor \
  --gen-spec-lib \
  --out-lib results/diann_empirical.parquet \
  --out results/report.tsv \
  --matrices \
  --qvalue 0.01 \
  --reanalyse \
  --mass-acc 15 \
  --mass-acc-ms1 15 \
  --window 10 \
  --cut K*,R* \
  --missed-cleavages 1 \
  --min-pep-len 7 --max-pep-len 30 \
  --min-pr-charge 2 --max-pr-charge 4 \
  --unimod4 \
  --var-mods 1 \
  --var-mod UniMod:35,15.994915,M \
  --threads 16
```

### 4.2 Python（`pyteomics`）原始 `mzML` 体检：MS1/MS2 扫描数、TIC 漂移与 DIA 窗口/前体质量检查

```python
import numpy as np
import pandas as pd
from pyteomics import mzml

def audit_mzml_qc(mzml_path: str, ref_lock_mz: float = 445.120025):
    """统计 MS1/MS2 扫描数、TIC 随保留时间漂移、DIA 隔离窗分布及常见背景锁定离子质量偏差（ppm）。"""
    ms1_records, ms2_windows, lock_ppm_errors = [], [], []

    with mzml.read(mzml_path) as reader:
        for spec in reader:
            level = spec.get("ms level")
            rt = float(spec["scanList"]["scan"][0].get("scan start time", np.nan))
            tic = float(spec.get("total ion current", 0.0))

            if level == 1:
                ms1_records.append((rt, tic))
                # 检查聚硅氧烷背景校准离子（如 ESI+ 445.120025 m/z）质量偏差（ppm）
                mzs = spec.get("m/z array", np.array([]))
                ints = spec.get("intensity array", np.array([]))
                mask = np.abs(mzs - ref_lock_mz) / ref_lock_mz * 1e6 < 25.0
                if np.any(mask):
                    best_mz = mzs[mask][np.argmax(ints[mask])]
                    lock_ppm_errors.append((best_mz - ref_lock_mz) / ref_lock_mz * 1e6)
            elif level == 2:
                precursor = spec.get("precursorList", {}).get("precursor", [{}])[0]
                iso = precursor.get("isolationWindow", {})
                target = iso.get("isolation window target m/z")
                lo = iso.get("isolation window lower offset", 0.0)
                hi = iso.get("isolation window upper offset", 0.0)
                if target is not None:
                    ms2_windows.append((round(float(target), 2), round(float(lo + hi), 2)))

    ms1_df = pd.DataFrame(ms1_records, columns=["rt_min", "tic"])
    win_df = pd.DataFrame(ms2_windows, columns=["target_mz", "width_mz"])

    # 评估 TIC 稳定性：对比梯度中段（25%–75% RT）中位数与尾段衰减比
    q25, q75 = ms1_df["rt_min"].quantile([0.25, 0.75])
    mid_tic = ms1_df.loc[ms1_df["rt_min"].between(q25, q75), "tic"].median()
    summary = {
        "ms1_scans": len(ms1_df),
        "ms2_scans": len(win_df),
        "ms2_per_ms1_cycle": round(len(win_df) / max(len(ms1_df), 1), 2),
        "unique_dia_windows": win_df.drop_duplicates().shape[0],
        "median_mid_rt_tic": f"{mid_tic:.2e}",
        "tic_cv_mid_rt": round(ms1_df.loc[ms1_df["rt_min"].between(q25, q75), "tic"].std() / max(mid_tic, 1.0), 3),
        "median_lock_ppm": round(float(np.median(lock_ppm_errors)), 2) if lock_ppm_errors else np.nan,
        "iqr_lock_ppm": round(float(np.subtract(*np.percentile(lock_ppm_errors, [75, 25]))), 2) if lock_ppm_errors else np.nan,
    }
    return summary, ms1_df, win_df.value_counts().head(5)

# 示例调用：
# qc_stats, ms1_curve, top_windows = audit_mzml_qc("mzml_files/Sample01.mzML")
# print(qc_stats)
```

---

## 五、常见排障自查表

| 典型故障现象 | 高概率底层根因 | 立即核查与工程修复动作 |
|---|---|---|
| `DIA-NN` 鉴定蛋白数暴跌（远低于同平台常规水平）或运行耗时激增数倍 | `FASTA` 混入多物种冗余序列、未删非规范 isoform，或无库模式勾选了过多可变修饰（`--var-mods > 2`）导致理论库爆炸、1% FDR 门槛被诱饵挤压 | 替换为单一物种 UniProt Reviewed（Swiss-Prot）精简库 + `cRAP`，将可变修饰收敛至仅 `Oxidation (M)`（`--var-mods 1`），核查酶切与固定修饰 `Carbamidomethyl (C)` |
| 某几针样本 TIC 中段骤降或呈锯齿状断崖归零，下游矩阵整列高缺失 | 电喷雾喷针堵塞、气泡进样或色谱柱压异常触发喷雾中断 | 先运行 `audit_mzml_qc` 检查各针 `ms1_scans` 与 `tic_cv_mid_rt`；将喷雾中断针从建库与定量矩阵中剔除并安排复测，切忌强靠 `MBR` 补齐 |
| `DIA-NN` 报质量误差警告或 `MSFragger` 鉴定率极低但 TIC 正常 | 仪器长时间未校正导致前体/碎片整体漂移超 `±15–20 ppm`，或 `.raw` 转 `.mzML` 时漏做 `peakPicking` 质心化 | 检查 `median_lock_ppm`（若整体偏移 `> 10 ppm` 须重校仪器或在搜索阶段放宽初始质量校准窗口/开启 `--mass-acc 0` 自动优化）；确认 `mzML` 为 Centroid 模式 |
| `DDA` 大队列跨样本缺失值超 40%，`PCA` 首主成分被上机批次主导 | `DDA Top-N` 固有随机欠采样与未控制 `RT` 漂移的 `MBR` 叠加 | 优先在实验设计阶段切向 `DIA`；既有 `DDA` 数据开启 `IonQuant` 受控 `MBR`（`MBR FDR ≤ 0.01`），并对高缺失特征严格设定组内检出率门禁后再做统计建模 |

---

## 关联关键词卡

* [质谱采集DDA随机缺失与DIA嵌合解卷积](../关键词库/质谱蛋白与代谢组/质谱采集DDA随机缺失与DIA嵌合解卷积.md)
* [深度学习DIANN与MSFragger开放检索](../关键词库/质谱蛋白与代谢组/深度学习DIANN与MSFragger开放检索.md)
* [混合谱图库与DIANN无库预测边界](../关键词库/质谱蛋白与代谢组/混合谱图库与DIANN无库预测边界.md)