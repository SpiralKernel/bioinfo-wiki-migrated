---
title: "低比例观测与抽样波动"
topic: "16-病毒基因组与流行病学实时追踪"
updated: "2026-12-30"
aliases: ["宿主内准种 iSNV 检测：iVar、LoFreq 与双重复校验"]
---

# 低比例观测与抽样波动

> 同样是 1%，可能来自 100 次观测中的 1 次，也可能来自一万次观测中的 100 次。如果只看保留两位小数的比例，读者看不出两者包含的信息量有多大差别。

看到小比例时，同时看分子、分母和[观测是否独立](../关键词库/统计与实验设计/样本量与独立实验单元.md)。增加观测数有助于减小部分随机误差，无法自动消除系统偏差。

## 一、为什么普通生殖细胞变异软件（`GATK / FreeBayes`）会彻底崩坏？

想象从一批票据中发现 1 张录入有误。若总共抽查 100 张，再增加 1 张错误，比例就从 1% 变成 2%。若原来是 10,000 张中有 100 张错误，增加 1 张后变成 1.01%。同样多一个观测，对比例的影响取决于分母。

二倍体人类基因组做变异检测只需区分等位频率 `0% / 50% / 100%` 三档；而单个患者鼻腔里的万亿级病毒粒子是一个频率连续覆盖 `0.5%` 到 `99%` 的群体海洋！要在这片汪洋中挖出真 `iSNV` 并过滤 `0.1%–1%` 的逆转录及测序背景噪点，核心依赖两大专为低频准种锻造的工具框架（图 16-03-1）：

![病毒准种亚群体连续频率谱与RT-PCR测序背景噪声3%分水岭](assets/16-03-quasispecies-isnv-threshold-3pct.svg)

1. **为什么低频 `iSNV` 默认防线常划在 `3% (0.03)` 左右？**
   * 从样品核酸抽提 $\to$ 逆转录酶把 RNA 转成 cDNA（本身出错率即达 `10^-4 ~ 10^-5`）$\to$ `35–40` 轮多重 PCR 扩增聚合酶滑脱 $\to$ 二代测序错读率（`~0.1%–0.5%`），多层实验化学误差叠加使 **`< 1%–2%` 频段充斥了海量根本不可复现的技术假象**。
   * **Grubaugh 等（*Genome Biology* 2019）通过大量人工混标对照证实**：在保证足够病毒模板载量（如 **`Ct < 25` 或高拷贝输入**）与高覆盖深度（常要求 **`≥ 100×–400×`**）下，将 **`iVar`** 默认 **`min-frequency` 设为 `3% (0.03)`** 并配合质量阈值（`Phred q ≥ 20`），能显著压死绝大多数实验室随机噪音！

---

## 二、`LoFreq`（Wilm 等 2012）的碱基质量泊松–二项检验与链偏倚过滤

面对要求探测低于 `3%` 的超高深（如 `> 5,000×` 超深无偏测序或低至 `1%` 频率的早期耐药亚株），简单拿个“死频 3% 硬切线”既显得粗糙又无统计学 $P$ 值护航。**`LoFreq`（Wilm 等, *Nucleic Acids Research* 2012）** 给出了近乎完美的数理底盘（图 16-03-2）：

![LoFreq质量感知泊松二项分布模型与正反链偏倚DP4过滤逻辑](assets/16-03-lofreq-poisson-binomial-strand-bias.svg)

1. **放弃“均等出错率二项分布”，拥抱碱基质量感知的“泊松–二项分布（Poisson-Binomial）”**：
   * 常规工具偷懒把每条读段当成同等质量（同一平均错率 $p$）来套普通二项分布；而真实比对堆栈里，每个覆盖同一坐标的碱基都带着完全不同的 `Phred Q` 分数、比对 `MAPQ` 映射可信度与插入缺失周边上下文误差！
   * `LoFreq` 将该位点全部 $N$ 条支持读段各自独立的精确错误概率 $p_1, p_2, \dots, p_N$ 逐一联合建模成一个 **泊松–二项精确概率分布**，严格检验“观测到的 $k$ 条突变读段仅仅是由这一组参差不齐测序错误凑巧累加而成的 $P$ 值有多小”，无需预设死频率截断即可精准分辨哪些 `0.5%` 突变在超深 `10,000×` 高质量中心位点上极度可信，而哪怕 `4%` 却全挤在烂质量末端的假变异瞬间毙命！
2. **链偏倚铁闸（`Strand Bias, SB / DP4`）**：
   * 文库制备酸化脱嘌呤或测序局部回文卡壳造成的假突变往往高度集中地单边出现在全正链（如正链 `18` 条突变、负链 `0` 条）上；
   * `LoFreq`（及 `iVar`）内置精确 Fisher 检验与 `DP4` 双向计数，凡存在极端链偏倚的变异条目（如显著 `SB` 超标）一律打入黑名单拦截剔除。

---

## 三、区分“真 `iSNV`”、“技术假象”与“混合共感染（Co-infection）”的三大实战准则

拿到低频变异表先别急着往进化生物学故事上套——必须过这三道审稿核查关卡（图 16-03-3）：

![双独立PCR技术重复交叉取交集消除伪iSNV及分辨多株混合共感染](assets/16-03-technical-replicates-vs-coinfection.svg)

| 判别难题 | 技术假阳性或交叉污染的“特征犯罪指纹” | 不可妥协的排查校验方法 |
|---|---|---|
| **1. RT-PCR 早期突变扩增爆发（Bottleneck PCR Jackpot）** | 在第 2 轮 PCR 就随机错了一个碱基、之后顺着 35 轮扩增指数放大成看似高达 `5%–15%` 的完美高频突变！**单次建库哪怕测 10,000× 深度也完全看不出来，甚至正反链都很均衡！** | **PrimalSeq / iVar 黄金铁律**：将原提取 RNA 一分为二做 **两次完全独立的逆转录+PCR建库技术重复（Technical Replicates）**！只保留**同时在 Rep 1 和 Rep 2 均被检出 `≥ 3%` 的交集 `iSNV`**，彻底灭绝 PCR 早期爆发假阳性！ |
| **2. 高危实验室极微弱交叉污染或低载量假频** | 病毒真实输入模板拷贝数太少（例如 **`Ct > 30`** 仅有区区十几个真实 RNA 分子入池），任意随机误差在 10 条模板里直接占据 `10%–30%` 荒诞频率！ | 对样本严格限定入组 **`Ct ≤ 25`**（或 `≥ 1,000` 拷贝/微升输入）才能报告定量 `iSNV` 频率；高 `Ct` 样本只许做共识水平鉴定 |
| **3. 同一毒株微演化 vs 两株迥异毒株同时“共感染（Co-infection）”** | 病人体内若恰好同时感染了两个不同分枝（如 `Delta + Omicron` 混感），表上会突然在全基因组同时冒出 **`15–30` 个原本互相高度连锁、且整条基因组呈现出极其接近同一固定亚频（如清一色全是 `35% vs 65%`）的特异标定突变！** | 若两个共存亚型间的多个共现突变在同一张双端 `Illumina` 或长读长 `ONT` 物理单分子读段上能**观察到严格共现连锁（Phased Co-occurrence / Haplotype Reconstruction）**，即锁定为混株共感染或潜在重组前置温床，切忌误当作“单个病毒超高突变速率爆发”报道！ |

---

## 四、实战工作流模板

### 4.1 双技术重复 `iVar` 交集校验 & `LoFreq` 泊松–二项高敏 `iSNV` 检测

```bash
# 路线 A：PrimalSeq / iVar 双独立 RT-PCR 技术重复（Rep1 & Rep2）交集防 PCR Jackpot 伪影
for rep in rep1 rep2; do
  samtools mpileup -aa -A -d 0 -B -Q 0 --reference ref/MN908947.3.fa ${rep}.trimmed.sorted.bam | \
    ivar variants -p ${rep}.isnv -q 20 -t 0.03 -m 100 -r ref/MN908947.3.fa
done

# 仅保留在两次独立建库重复中 100% 同时检出（-t 1.0）的高可信 iSNV
ivar filtervariants -t 1.0 -p sample.concordant_isnv rep1.isnv.tsv rep2.isnv.tsv

# 路线 B：LoFreq 质量感知泊松-二项模型 + 链偏倚精确检验（适合高深度无偏/超敏低频分析）
lofreq viterbi -f ref/MN908947.3.fa rep1.trimmed.sorted.bam | samtools sort -@ 4 -o rep1.viterbi.bam
lofreq indelqual --dindel -f ref/MN908947.3.fa -o rep1.indelqual.bam rep1.viterbi.bam
samtools index rep1.indelqual.bam

lofreq call-parallel --pp-threads 8 --call-indels \
  -f ref/MN908947.3.fa -o rep1.lofreq.raw.vcf rep1.indelqual.bam

# 强制覆盖深度 >= 100x、显著链偏倚过滤（FDR < 0.01 剔除）与最小频率 1%
lofreq filter -i rep1.lofreq.raw.vcf -o rep1.lofreq.flt.vcf \
  --cov-min 100 --af-min 0.01 --sb-alpha 0.01 --sb-mtc fdr
```

### 4.2 Python 实战：基于供体–受体共享 `iSNV` 频率的 Beta-Binomial 传播瓶颈（$N_b$）极大似然估计

```python
import numpy as np
from scipy.stats import binom, beta

def estimate_bottleneck_beta_binomial(donor_freqs: np.ndarray, recipient_freqs: np.ndarray,
                                      var_threshold: float = 0.03, nb_max: int = 200):
    """
    复现 Sobel Leonard et al. (J Virol 2017) 精确 Beta-Binomial 传播瓶颈大小 Nb 极大似然估计：
      - donor_freqs     : 供体宿主体内检出的 iSNV 频率数组（0 < p_i < 1）
      - recipient_freqs : 对应位点在受体内测得的同碱基频率（未检出/低于阈值记 0 或 < var_threshold）
      - 原理：若瓶颈大小为 Nb，进入受体的变异粒子数 k ~ Binomial(Nb, p_i)；
              给定 0 < k < Nb 时，受体扩增后的观测频率服从 Beta(k, Nb - k)。
    """
    nb_grid = np.arange(1, nb_max + 1)
    log_liks = np.zeros_like(nb_grid, dtype=float)

    for idx, nb in enumerate(nb_grid):
        ll = 0.0
        ks = np.arange(1, nb)  # 中间态 1 .. Nb-1
        for p, q in zip(donor_freqs, recipient_freqs):
            if q < var_threshold:
                # 变异在受体丢失或低于检测阈值 T：P(k=0) + sum_{k=1}^{Nb-1} P(k) * BetaCDF(T; k, Nb-k)
                prob = binom.pmf(0, nb, p)
                if nb > 1:
                    prob += np.sum(binom.pmf(ks, nb, p) * beta.cdf(var_threshold, ks, nb - ks))
            elif q >= 1.0 - var_threshold:
                # 变异在受体固定：P(k=Nb) + sum_{k=1}^{Nb-1} P(k) * BetaSF(1-T; k, Nb-k)
                prob = binom.pmf(nb, nb, p)
                if nb > 1:
                    prob += np.sum(binom.pmf(ks, nb, p) * beta.sf(1.0 - var_threshold, ks, nb - ks))
            else:
                # 变异在受体呈多态共存：sum_{k=1}^{Nb-1} P(k) * BetaPDF(q; k, Nb-k)
                prob = np.sum(binom.pmf(ks, nb, p) * beta.pdf(q, ks, nb - ks)) if nb > 1 else 1e-300
            ll += np.log(max(float(prob), 1e-300))
        log_liks[idx] = ll

    best_idx = int(np.argmax(log_liks))
    nb_mle = int(nb_grid[best_idx])
    # 基于似然比 χ²(1) 截断（ΔLL <= 1.92）给出 95% 置信区间
    ci_mask = log_liks >= (log_liks[best_idx] - 1.92)
    return {
        "Nb_MLE": nb_mle,
        "Nb_95CI": (int(nb_grid[ci_mask][0]), int(nb_grid[ci_mask][-1])),
        "max_logLik": round(float(log_liks[best_idx]), 2),
    }

# 示例演练：呼吸道飞沫传播常见的极窄瓶颈（多数供体低频 iSNV 在受体归零，少数高频随机固定或留存）
# donor = np.array([0.05, 0.08, 0.12, 0.18, 0.35, 0.42])
# recip = np.array([0.00, 0.00, 0.00, 0.00, 0.00, 0.99])
# print(estimate_bottleneck_beta_binomial(donor, recip, var_threshold=0.03))
```

---

## 五、常见排障自查表

| 典型故障现象 | 高概率底层根因 | 立即核查与工程修复动作 |
|---|---|---|
| 样本报出上百个 `1%–5%` 的低频 `iSNV`，但两次技术重复的重叠率不足 `10%` | 样本初始病毒载量过低（`Ct > 28–30`）导致严重 PCR 瓶颈放大（Jackpot Effect），或将未剪引物/末端低质碱基放进了统计 | 仅对 `Ct ≤ 25` 且覆盖深度 `≥ 100×–400×` 的样本开展定量 `iSNV` 分析；坚持双独立 RT-PCR 重复并用 `ivar filtervariants -t 1.0` 取严格交集 |
| 同一批不同患者的低频表里竟然全部反复出现完全相同的 3–5 个 `3%–8%` 位点 | 极可能是系统性平台测序上下文误差（如 Illumina GGC 错读、同聚物滑脱）、引物错配漏切或批次间微量交叉污染，而非真实趋同进化 | 核查这些共有低频位点的正反链分布（`ALT_RV` / `DP4`）、是否位于扩增子引物重叠边界及 `NTC` 是否有同位点信号；高危系统噪声位点应列入掩蔽黑名单 |
| 传播瓶颈 `Nb_MLE` 算出高达几十上百，与呼吸道病毒常见极窄瓶颈（`Nb ≈ 1–3`）严重背离 | 供体与受体共享了相同的实验室系统性伪 `iSNV`（误被当成共同传代变异），或实为共同暴露于同一源头而非直接供受体传播 | 先用双重复 + 链偏倚 + 引物边界过滤彻底清污假 `iSNV`，并核对流行病学接触史；重新估算时测试不同频率阈值（`3%` vs `5%`）下的 `Nb` 稳健性 |
| 单一患者样本中突然出现 `20+` 个频率高度齐整（全在 `30%–40%` 附近）的亚共识突变 | 并非突发超高突变率，而是两株不同进化谱系的同时“共感染（Co-infection）”或混管交叉污染 | 检查这些位点是否精确对应两个已知流行谱系的特征突变谱，并用双端或长读长物理单分子验证单倍型连锁（Phased Co-occurrence），排查实验端是否混管 |

---

## 关联关键词卡

* [病毒准种与iVar低频iSNV百分之三阈值](../关键词库/病毒基因组与流行病/病毒准种与iVar低频iSNV百分之三阈值.md)
* [高敏变异检测LoFreq泊松二项与链偏倚](../关键词库/病毒基因组与流行病/高敏变异检测LoFreq泊松二项与链偏倚.md)
* [iSNV双技术重复交叉验证与共感染辨别](../关键词库/病毒基因组与流行病/iSNV双技术重复交叉验证与共感染辨别.md)
