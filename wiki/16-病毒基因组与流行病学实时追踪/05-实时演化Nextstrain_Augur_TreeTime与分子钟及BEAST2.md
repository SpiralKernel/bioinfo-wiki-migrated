---
title: "实时演化追踪：Nextstrain / TreeTime 与 BEAST 2 动力学"
topic: "16-病毒基因组与流行病学实时追踪"
updated: "2026-12-19"
---

# `05｜实时演化追踪`：`Nextstrain / TreeTime` 与 `BEAST 2` 动力学

> **本篇定位**：光把一批病毒分类贴上“属于某某谱系”还远不够回答公共卫生最迫切的三个问题：“这场疫情究竟几号悄悄传入本地的？”、“病毒是一次引入多点扩散还是反复境外多次输入？”、“封控或疫苗是否真的压垮了它的有效传播再生数 $R_e$？”。本篇打通 **实时开源追踪标准 `Nextstrain (Augur + TreeTime)`** 与 **贝叶斯系统动力学引擎 `BEAST 2`** 的核心数理引擎与“分子钟陷阱”。

---

## 一、`Nextstrain` 开源生态：`Augur`、`TreeTime` 与 `Auspice` 实时协同

2018 年起由 Trevor Bedford 与 Richard Neher 团队在 *Bioinformatics* 正式推出的 **`Nextstrain`**（Hadfield 等 2018），彻底定义了现代病原体基因组实时监视系统的工程标准（图 16-05-1）：

![Nextstrain实时演化引擎架构：Augur筛选对齐构树加上TreeTime分子钟再到Auspice交互地图](assets/16-05-nextstrain-augur-treetime-clock.svg)

1. **`Augur` 后端分析工具集（模块化 Snakemake 流）**：
   * `augur filter` 按采样时间/地理权重亚采样去偏（防止某一测序强国百万条冗余重复株彻底淹没全球视图） $\to$ `augur align` $\to$ `augur tree` 调用 `IQ-TREE / FastTree` 算出初始最大似然替换速率进化树（以“每碱基替代数 `subs/site`”为枝长尺度）。
2. **`TreeTime`（Sagulenko 等, *Virus Evolution* 2018）注入“真实日历时间轴”**：
   * 替换率进化树只能告诉你“谁突变更多”，而 **`TreeTime`** 读取每一条采样毒株自带的精准 **采样日期标签（Collection Date）**，通过极大似然分子钟回归把冰冷的突变数换算成直观的 **真实日历时间进化树（Time-calibrated Tree / Timetree）**，同步推断每一个内部祖先节点的产生年月（`tMRCA`）、祖先氨基酸替变以及跨大洲/跨城市传播迁移轨迹（Ancestral Trait / Mugration Model）。
3. **`Auspice` 交互式前后端看板**：将带有时空、突变热图和地理传播飞线的 `.json` 渲染成全网可交互探索的实时流行仪表盘。

---

## 二、先做 **Root-to-Tip 回归**！别对“毫无时间信号”的乱数据硬跑分子钟！

拿到十条间隔不到一周采样的病毒或者一堆采样日期写错年份的混乱序列，就直接丢给时间树/分子钟软件是初学者最高发的硬伤——哪怕输入全是随机时间标签，贝叶斯或极大似然程序也总能强行硬吐出一颗“看似貌似挺好看”的时间树！必须先过 **Root-to-Tip 回归时间信号体检（`TempEst` / `TreeTime clock`）**（图 16-05-2）：

![分子钟时间信号验证：Root-to-Tip线性回归斜率r方与异常日期钟差离群点踢除](assets/16-05-root-to-tip-temporal-signal.svg)

1. **核心数学直觉**：
   * 把未加任何时间约束的常规最大似然（`ML`）树选出合理外群或最小残差置根后，测量树根到达每一个叶节点毒株的累计遗传距离 $d_i$（纵轴 Root-to-tip Divergence），对应该样本的真实采样时间 $t_i$（横轴 Sampling Date）做简单一元线性散点回归！
2. **三大诊断读数防坑法**：
   * **斜率 $k$**：直接对应估算的 **平均分子进化速率（`Substitution Rate`, 单位通常为 `substitutions/site/year`——如 SARS-CoV-2 经典约为 `~0.8×10^-3 ~ 1.1×10^-3`, 约每两周多出 1 个突变）**；若回归斜率是负数或几乎贴地平躺（$R^2 \approx 0$），说明采样时间跨度太短、累积突变太少（信息不足 `Insufficient Temporal Signal`），强行估算任何 `tMRCA` 起源日期皆毫无统计意义！
   * **离群噪点抓错（Clock Outliers）**：某些样本如果远远飞高落在回归拟合直线上方几倍标准差外（`Residual > 3–4 IQR`），常见仅有两种解释：① 数据库把“发病/采样日期”错录成晚了一两年的“论文录入或再测日期”；② 该患者体内发生了高度异常的超速演化（慢性感染加速或重组）或含大段未剪干净的测序错乱碱基！**`TreeTime` 与 `BEAST` 运行前务必剔除错录时钟离群样本！**

---

## 三、`BEAST 2`（Bouckaert 等 2014）贝叶斯系统动力学：从进化树反演 $N_e(t)$ 与 $R_e(t)$

虽然 `TreeTime` 快到几分钟搞定十万条树，但当论文需要严密给出含 **95% 最高后验密度置信区间（`95% HPD`）** 的流行动力学参数推断、整合严格 vs 宽松对数正态分子钟（Relaxed Molecular Clock）与精确疫病参数变化时，全球金标准仍是 **`BEAST 2`**（Bouckaert 等, *PLoS Computational Biology* 2014）（图 16-05-3）：

![BEAST 2贝叶斯动力学模型对比：溯祖天际线反推Ne(t)与出生死亡模型推断有效再生数Re(t)](assets/16-05-beast2-skyline-ne-and-re.svg)

| 核心动力学模型族 | 底层统计学原理与输出核心物理量 | 常见误用盲区与采样偏倚警戒 |
|---|---|---|
| **1. 溯祖非参数天际线模型<br>（`Bayesian Skyline / Skygrid`）** | 假定群体只是庞大感染池里的一小撮随机微弱采样，通过树内分支合并聚集的快慢反推 **有效种群规模随时间轨迹 $N_e(t)$**（在传染病里大致正比于流行期活跃感染总人数规模变化趋势） | **`N_e(t)` 绝不是简单直接等于真实流行病学“每日确诊病例绝对人数”！** 它同时受到世代间隔与传播异质性（超级传播者导致方差加大进而压低表面 `N_e`）复合缩放 |
| **2. 生死天际线模型<br>（`Birth-Death Skyline, BDSKY`）** | 显式参数化每一个被感染病人“传染出下一个病人（Birth $\lambda$）”、“康复/死亡退出传播链（Death $\delta$）”以及**“患者被抽中测序入库比例（Sampling Proportion $\psi$）”**，直接输出公共卫生最直观的关键指标——**分段有效再生数 $R_e(t)$**（>$1$ 爆发扩张；<$1$ 衰减受控） | **极其敏感于采样率突然大变！** 假如某周政府突然狂加免费测序使得入库量暴涨十倍，如果不把该时段采样比例参数 `Sampling Proportion` 设置为随时间分档变动，模型会误把“测得更多”假算成 **$R_e$ 虚假陡升！** |

---

## 四、实战工作流模板

### 4.1 `IQ-TREE2` 构树 + `TreeTime` 时间信号校验 + `Nextstrain Augur` 完整实时演化骨架

```bash
# 1. 最大似然进化树构建（枝长为替换数 subs/site，无时间约束，供 Root-to-Tip 时间信号体检）
iqtree2 -s results/aligned_qc_pass.fasta -m GTR+G -nt AUTO -bb 1000 --prefix results/ml_tree

# 2. TreeTime 独立分子钟回归体检（自动检测离群时钟样本并输出斜率与 R²）
treetime clock \
  --tree results/ml_tree.treefile \
  --dates metadata/samples.tsv \
  --aln results/aligned_qc_pass.fasta \
  --outdir results/treetime_clock

# 3. Nextstrain Augur 核心实时追踪骨架（亚采样 -> 对齐 -> 构树 -> 时间校准 -> 地理迁移 -> Auspice 导出）
augur filter \
  --sequences data/sequences.fasta --metadata metadata/samples.tsv \
  --group-by region year month --sequences-per-group 50 \
  --min-length 27000 --output results/filtered.fasta

augur align --sequences results/filtered.fasta --reference-sequence ref/reference.gb \
  --output results/aligned.fasta --fill-gaps --nthreads 8

augur tree --alignment results/aligned.fasta --output results/tree_raw.nwk --nthreads 8

# --clock-filter-iqd 4 : 自动剔除残差超过 4 倍四分位距的错录日期/超速异常离群样本
augur refine \
  --tree results/tree_raw.nwk --alignment results/aligned.fasta --metadata metadata/samples.tsv \
  --output-tree results/timetree.nwk --output-node-data results/branch_lengths.json \
  --timetree --coalescent opt --date-confidence --clock-filter-iqd 4

augur ancestral --tree results/timetree.nwk --alignment results/aligned.fasta \
  --output-node-data results/nt_muts.json --inference joint

augur traits --tree results/timetree.nwk --metadata metadata/samples.tsv \
  --columns region division --confidence --output-node-data results/traits.json

augur export v2 \
  --tree results/timetree.nwk --metadata metadata/samples.tsv \
  --node-data results/branch_lengths.json results/nt_muts.json results/traits.json \
  --auspice-config config/auspice_config.json --output auspice/outbreak.json
```

### 4.2 Python 实战：复现 **Root-to-Tip 时间信号回归（TempEst 逻辑）**、离群排查与 SNP-时间窗假传播链初筛

```python
import numpy as np
import pandas as pd
from Bio import Phylo
from scipy.stats import linregress, poisson

def root_to_tip_temporal_audit(newick_path: str, meta_tsv: str, iqd_cutoff: float = 4.0):
    """
    复现 TempEst / TreeTime clock 核心逻辑：
      - 计算无时间约束 ML 树根到每个叶节点的累计遗传距离；
      - 与采样十进制年份（decimal_year）做线性回归，评估进化速率斜率、R² 与时间信号显著性；
      - 以 4×IQR 残差门禁揪出错录采样日期或超速异常离群毒株。
    """
    tree = Phylo.read(newick_path, "newick")
    meta = pd.read_csv(meta_tsv, sep="\t")
    dt = pd.to_datetime(meta["date"], errors="coerce")
    meta["decimal_year"] = dt.dt.year + (dt.dt.dayofyear - 1) / 365.25
    date_map = dict(zip(meta["strain"], meta["decimal_year"]))

    rows = []
    for tip in tree.get_terminals():
        if tip.name in date_map and np.isfinite(date_map[tip.name]):
            rows.append((tip.name, date_map[tip.name], float(tree.distance(tree.root, tip))))
    df = pd.DataFrame(rows, columns=["strain", "decimal_year", "rtt_divergence"])

    fit = linregress(df["decimal_year"], df["rtt_divergence"])
    df["pred_div"] = fit.slope * df["decimal_year"] + fit.intercept
    df["residual"] = df["rtt_divergence"] - df["pred_div"]
    med = df["residual"].median()
    iqr = float(np.subtract(*np.percentile(df["residual"], [75, 25])))
    df["is_clock_outlier"] = (df["residual"] - med).abs() > iqd_cutoff * max(iqr, 1e-9)

    summary = {
        "n_tips": len(df),
        "clock_rate_subs_per_site_yr": round(float(fit.slope), 6),
        "r_squared": round(float(fit.rvalue ** 2), 4),
        "p_value": float(fit.pvalue),
        "temporal_signal_ok": bool(fit.slope > 0 and fit.rvalue ** 2 >= 0.1 and fit.pvalue < 0.01),
        "n_outliers": int(df["is_clock_outlier"].sum()),
    }
    return summary, df

def screen_transmission_pair(snp_diff: int, delta_days: float,
                             genome_len: int = 29903, sub_rate_yr: float = 9e-4,
                             max_direct_snps: int = 2, max_serial_days: float = 14.0):
    """
    结合 SNP 距离阈值与采样时间窗快速排除假直接传播链：
    若两者 SNP 差远超分子钟泊松上界（或时间差超合理代际窗），提示存在未采样中间宿主或独立输入。
    （精细推断未采样病例与传播方向请将时间树输入 R 包 TransPhylo::inferTTree）
    """
    expected_snps = genome_len * sub_rate_yr * (abs(delta_days) / 365.25)
    p_obs_or_more = float(poisson.sf(max(snp_diff - 1, 0), max(expected_snps, 1e-6)))
    plausible_direct = (snp_diff <= max_direct_snps) and (abs(delta_days) <= max_serial_days)
    return {
        "expected_snps": round(expected_snps, 2),
        "poisson_tail_p": round(p_obs_or_more, 4),
        "plausible_direct_link": plausible_direct,
    }
```

> **精细传播树补充（R `TransPhylo` 骨架）**：当需要显式估算未采样中间感染者概率与谁传给谁的方向后验时，可将 `TreeTime` 或 `BEAST 2` 产出的严格定标时间树输入 `TransPhylo`：
> ```r
> library(ape); library(TransPhylo)
> phy <- read.tree("results/timetree.nwk")
> ptree <- ptreeFromPhylo(phy, dateLastSample = 2026.50)
> # w.shape / w.scale 参数化世代间隔 Gamma 分布（单位：年），dateT 为采样截止日期
> res <- inferTTree(ptree, mcmcIterations = 50000, w.shape = 2.0, w.scale = 2.5 / 365, dateT = 2026.55)
> ```

---

## 五、常见排障自查表

| 典型故障现象 | 高概率底层根因 | 立即核查与工程修复动作 |
|---|---|---|
| Root-to-Tip 回归斜率为负或 $R^2 < 0.05$，时间树给出的 `tMRCA` 置信区间横跨数年 | 采样时间窗口过短（如仅跨越 1–2 周）、样本包含大量重组合并株或置根外群选择错误 | 在 `TempEst` 中开启 Best-fitting Root 复核，剔除重组体与时钟离群点；若真实时间信号仍不足，切勿强估自由速率，须在 `TreeTime --clock-rate` 或 `BEAST 2` 中使用强信息文献先验速率 |
| `BEAST 2` 跑完 `BDSKY` 显示某周有效再生数 $R_e(t)$ 突然飙升，与实际流行病学病例数矛盾 | 该时段本地加强测序导致入库采样率骤增，而 `BDSKY` 模型把 `Sampling Proportion (ψ)` 设成了全程恒定常数 | 按监测政策节点为 `Sampling Proportion` 设置分段切换时间点，或在 `Tracer` 中联合对照非参数 `Skygrid` 轨迹与确诊病例曲线交叉验证 |
| `BEAST 2` MCMC 运行结束后 `Tracer` 显示关键参数 `ESS < 100`、后验轨迹剧烈漂移不收敛 | 参数化过于复杂（如小样本硬套高维非参数模型）、初始链长不足或严格分子钟无法容纳极快演化的慢性感染株 | 延长 MCMC 步数（如 `10^8` 步并合理加大 Burn-in）、简化替变/时钟模型先验，确保全部核心参数 `ESS ≥ 200` 且至少两条独立 MCMC 链收敛至一致后验分布 |
| `augur traits` 地理溯源几乎把所有外部输入都归因给了测序量最大的某个地区/国家 | 公共库存在极端地理采样偏倚，未在 `augur filter` 做时空均衡亚采样 | 必须在构树前按 `--group-by region year month` 严格执行亚采样平衡，并反复做多次随机亚采样敏感性试验确认祖先地理结论稳健 |

---

## 关联关键词卡

* [实时演化Nextstrain_Augur与TreeTime时间树](../关键词库/病毒基因组与流行病/实时演化Nextstrain_Augur与TreeTime时间树.md)
* [分子钟时间信号RootToTip线性回归检验](../关键词库/病毒基因组与流行病/分子钟时间信号RootToTip线性回归检验.md)
* [BEAST2贝叶斯天际线有效种群Ne与再生数Re](../关键词库/病毒基因组与流行病/BEAST2贝叶斯天际线有效种群Ne与再生数Re.md)