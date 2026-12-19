---
title: "低深度似然 ANGSD 与 NGSadmix"
category: "群体遗传与选择"
aliases: ["ANGSD", "NGSadmix", "PCAngsd", "lcWGS", "genotype likelihood", "realSFS"]
updated: "2026-12-14"
summary: "低深度测序（1×-5×）硬阈值分型会造成高达 50% 杂合丢失，ANGSD/PCAngsd/NGSadmix 直接对完整基因型似然概率积分，绕过硬判决获得无偏结构与 SFS。"
---

# 低深度似然 ANGSD 与 NGSadmix

## 一句话定义

在平均覆盖度只有 **1×～5× 的低深度全基因组重测序（lcWGS）** 下，单样本任意位点往往只抓到区区几条 reads，无法可靠敲定唯一 `0/1` 硬基因型。以 **`ANGSD`、`PCAngsd`、`NGSadmix`** 为代表的似然框架不把基因型敲死为离散整数，而是将每一种候选基因型的相对似然 $L(g \mid D)$ 保留在概率积分中直接估计群体结构、祖源比例与位点频率谱（SFS）。

## 二项抽样证明与硬分型 vs 似然工作流对照

对真实杂合子（`A/G`）若**该位点恰有 $d$ 条独立等概率测序读段**，所有读段全落在同一等位基因（另一侧完全未抽到）的概率为 $2 \times 0.5^d$：
* **`d = 2×` 深度**：单侧抽样概率 **`50.0%`**（每两个该深度杂合点约有 1 个只读到一侧等位）；
* **`d = 4×` 深度**：**`12.5%`**；`10×` 降至 `0.20%`；`30×` 降至 $1.86 \times 10^{-9}$。

| 分析目标 | 较高深度（如 ≥15×）硬分型常用路线 | 低深度（1×–5× lcWGS）似然标准路线 | 常见踩坑警告 |
|---|---|---|---|
| **主成分分析 PCA** | `plink2 --pca`（LD 剪枝后） | `angsd -doGlf 2 -doCounts 1` → **`PCAngsd`** | 混合高/低深度样本时必须排查深度与 PC1 是否强相关 |
| **祖源混合比例** | `ADMIXTURE` | `angsd -doGlf 2 -doCounts 1` → **`NGSadmix`** | 单看硬分型做低深度 ADMIXTURE 会高估纯合或引入深度伪影 |
| **SFS / $\pi$ / $F_{ST}$** | All-sites VCF → **`pixy`**（$\pi/d_{XY}/F_{ST}$） | `angsd -doSaf 1` → **`realSFS` / `thetaStat`** | **跑 `-doSaf` 时严禁加 `-SNP_pval` 与 `-minMaf`！** |

## 高频误区与坑点

1. **拿去跑 PCA/NGSadmix 的 `-SNP_pval 1e-6 -minMaf 0.05` 参数顺手去跑 `-doSaf` 算 $\pi$ 或 Tajima's D**：一旦加了多态检验与 MAF 过滤，SFS 里的不变位点和稀有单例就会全被踢掉，瞬间摧毁多样性分母与中性谱校验。
2. **用 `angsd -setMinDepth/-setMaxDepth` 却忘加 `-doCounts 1`**：不加 `-doCounts 1` 时总深度门槛根本不会过滤；另外即便有基因型似然，极低深度（如 `<0.5×`）下仍需靠**增大群体样本数 $N$** 弥补个体信息量不足。

## 延伸阅读

* 理论推导与 `ANGSD` / `PCAngsd` / `NGSadmix` 命令模板：[03. 群体结构、祖源推断与低深度基因型似然模型 · 第 3、4 节](../../02-群体遗传与选择信号/03-群体结构祖源与低深度似然模型.md)
* 关联词条：[基因型似然与 PL/GQ](../变异与比对/基因型似然与PL_GQ.md) · [核苷酸多样性 $\pi$ 与 Watterson $\theta_W$](核苷酸多样性pi与Watterson_theta.md)
