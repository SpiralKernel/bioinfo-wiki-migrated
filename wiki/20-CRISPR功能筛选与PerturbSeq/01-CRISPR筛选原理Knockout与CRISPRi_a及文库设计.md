---
title: "功能筛选图中的变化是相对谁而言？"
aliases: ["CRISPR 筛选原理：Knockout 与 CRISPRi/a 及文库设计"]
topic: "20-CRISPR功能筛选与PerturbSeq"
updated: "2027-01-01"
---

# 功能筛选图中的变化是相对谁而言？

> 同一个数值，和起点比可能上升，和另一组比却可能下降。读 CRISPR 功能筛选论文时，先在图注里找出作者比较了哪两组，再用一句话说明纵轴的正负方向。

---

## 一、三大扰动模式：`CRISPR-KO`、`CRISPRi` 与 `CRISPRa` 的机制分工（图 20-01-1）

![CRISPR三大混合筛选机制对比：KO切出DSB不可逆移码、CRISPRi用dCas9-KRAB可逆闭锁染色质、CRISPRa凭VP64/VPR超额激活](assets/20-01-crispr-ko-vs-crispri-crispra-mechanisms.svg)

| 维度与机制参数 | `CRISPR-KO` (SpCas9) | `CRISPRi` (dCas9-KRAB) | `CRISPRa` (dCas9-VP64 / VPR / SAM) |
|---|---|---|---|
| **分子效应域** | 野生型双链内切酶切割产生 `DSB`，依 `NHEJ` 修复引入移码丢失功能（Loss-of-Function） | 催化失活 **`dCas9`** 融合 **`KRAB`**（或 `Zim3`）招募 `KAP1/SETDB1` 沉积 `H3K9me3` 异染色质阻遏转录 | **`dCas9`** 融合多组激活子招募 `Pol II` 强行启动沉默基因（Gain-of-Function） |
| **靶点窗口定位** | 蛋白编码外显子前 `5%–65%` 区域（避开最后外显子与极端 `N` 端替代起始） | 紧密锁定基因转录起始位点 **`TSS -50 ~ +300 bp`**（核心高敏区 `+25 ~ +100 bp`） | 紧密锁定 **`TSS -400 ~ -50 bp`** 上游启动子开放区域 |
| **非编码与 lncRNA 适用** | **极差**（短插入缺失通常毁不掉非编码区也无法稳定关停缺乏阅读框的 `lncRNA`） | **首选利器**（直接关闭启动子或远端增强子活性，且几乎无 `DSB` DNA 损伤反应伪影） | **不可替代**（研究沉默发育基因、功能冗余家族及非编码增强子过表达激活表型） |
| **典型混淆壁垒** | 高拷贝 `CNV` 扩增区触发多发 `DSB` 毒性假阳性、以及 `In-frame` 同义框内突变的逃逸 | 双向启动子（Bidirectional Promoters）物理间距 `< 1 kb` 时容易“一箭双雕”误关邻近基因 | 内源原本高表达到饱和的管家基因几乎再无上调空间 |

* **设计第一原则（同义表达陷阱）**：在 **`CRISPRi`** 中，若同一位点存在多个替代转录起始位点（Alternative `TSS`），必须针对主表达异构体的真实 `TSS` 布点，否则 `dCas9-KRAB` 压不住下游主启动子。

---

## 二、混合筛选工程原则：`MOI ≤ 0.3`、`500×` 全程覆盖与 `Gini` 均匀度（图 20-01-2）

![混合CRISPR文库扩增覆盖瓶颈：MOI≤0.3确保单细胞单引导、300-500x最低细胞代表度与质粒Gini<0.15均匀控制](assets/20-01-library-coverage-500x-gini-qc.svg)

1. **为什么慢病毒转染必须压低至 `MOI ≈ 0.3`（Multiplicity of Infection）？**
   * 慢病毒侵染服从 **Poisson 泊松分布** $P(k) = \frac{\lambda^k e^{-\lambda}}{k!}$：
     * 若 `MOI` ($\lambda$) 设在 `0.3`，感染进细胞群体中有 $22.2\%$ 仅拿 `1` 条 `sgRNA`，仅约 **`3.7%`** 的细胞不小心双感染了 `≥2` 条 `sgRNA`（在所有阳性受染细胞里双感染占比仅 $~14\%$）；
     * 反之若偷懒放到 `MOI = 1.0`，阳性感染细胞中将有超过 **`41.8%`** 同时塞进 2–4 条完全无关的 `sgRNA`，导致表型互相掩护与统计检验噪声失控。
2. **全程 `300–500×` 覆盖度底线（Coverage Bottleneck）**
   * 假定一条全基因组人类文库（如 `Brunello / Gattinara / Dolcetto`）包含 **`80,000` 条 `sgRNA`**：在慢病毒转导、每一次传代留存（Split Passage）以及最终抽提基因组 DNA 做靶向扩增测序（`gDNA PCR`）的**每一个节点**，细胞数与最终有效测序分子数均不得低于 `80,000 × 500 = 40,000,000`（`4×10^7` 个细胞 / 对应至少 `160–240 μg` `gDNA` 全量投入扩增）。
   * 任何一步发生瓶颈缩水（例如只取 `20 μg` DNA 扩增），都会将原始正态计数的计数分布撕裂成大量随机“掉失零位点（Dropout Zeros）”与假富集尖峰。
3. **质粒基准 `T0` 的分布质控红线**
   * **`Gini` 系数**（衡量 `sgRNA` 读段分配不平等程度）：合格原代质粒库与感染早期 `T0` 基线需控制在 **`Gini < 0.1–0.2`**（常见优秀值 `< 0.12`），`Zero-count`（缺失 `sgRNA`）比例须 **`< 0.5%–1%`**，第 90 与第 10 百分位读数比（`90th / 10th percentile`）理想应 **`< 4–6`**。

---

## 三、`sgRNA` 理性评分矩阵：`Azimuth`（Rule Set 2/3）与 `CFD` 脱靶剪裁（图 20-01-3）

![sgRNA文库打分矩阵：Azimuth靶向切割活性、CFD错配惩罚脱靶筛查与多条独立sgRNA冗余投票逻辑](assets/20-01-ontarget-azimuth-vs-offtarget-cfd.svg)

* **在靶活性模型 (`Azimuth` / Doench 2016 Rule Set 2 & Rule Set 3)**
  * 单纯挑选紧邻 `NGG PAM` 的 20 nt 远远不够：序列位置特异碱基偏好（如紧邻 PAM `-1` 位置最喜 `G` 而避忌 `C/T`）、全局 GC 含量（避开 `< 35%` 或 `> 75%` 及连续四个 `TTTT` —— **Pol III U6 启动子提前终止信号。**）以及切口位点处的蛋白二级结构均大幅影响切割效力。
  * 现代基因库针对每个基因必须至少设计 **`4–6` 条独立靶向 `sgRNA`**，并额外混入 **`500–1,000` 条无靶向阴性对照（Non-targeting Controls, NTC）** 与靶向无功能安全港（Safe-Harbor / Intergenic）对照，用于构筑经验零假设基准。
* **脱靶风险过滤 (`CFD` Cutting Frequency Determination Score)**
  * 比对基因组潜在错配位点时，`Cas9` 对远离 `PAM` 末端的 `PAM-distal`（第 1–8 nt）错配极为宽容，却对近 `PAM` 核心区（**`Seed` 区 `8–12 nt`**）及 `NAG / NCG` 非经典 `PAM` 呈加权惩罚；`CFD` 实测拟合矩阵（Doench et al., 2016）比死卡 `≤ 3 mismatches` 的旧工具精准得多，应剔除命中非目标编码区外显子且 `CFD > 0.2` 的高危脱靶 `sgRNA`。

---

## 四、数学推导：为什么慢病毒筛选严格死卡 `MOI ≤ 0.3`？

单细胞成功转导落入慢病毒颗粒数 $K \sim \text{Poisson}(\lambda = \text{MOI})$，各条件严格服从条件比例分布：
$$\Pr(K = 0) = e^{-\lambda}, \quad \Pr(K = 1) = \lambda e^{-\lambda}, \quad \Pr(K \ge 2) = 1 - e^{-\lambda}(1 + \lambda)$$
* 当设低感染率 **$\lambda = 0.3$** 时：阳性受染总占比为 $1 - e^{-0.3} \approx 25.92\%$；在这部分经抗生素筛选活下来的阳性细胞中，带单一 `sgRNA` 占比为 $\frac{0.3e^{-0.3}}{25.92\%} \approx \mathbf{85.8\%}$，而误吞 $\ge 2$ 条多重混合感染比例仅为 $\frac{3.70\%}{25.92\%} \approx \mathbf{14.2\%}$。
* 反之若为图省材料直接按 **$\lambda = 1.0$** 猛滴病毒：阳性细胞高达 $1 - e^{-1} \approx 63.2\%$，其中仅持单向导仅剩 $58.2\%$，高达 **$\mathbf{41.8\%}$** 阳性细胞均同时敲除了 2 条以上基因，相互掩盖真实表型或制造假协同噪声。

---

## 五、实战质控脚本：`mageck count` 提取计数矩阵与基线 `Gini` / 覆盖度体检

```bash
# 1. 从原始双端/单端 FASTQ 提取各样本 sgRNA 计数并生成汇总 QC 报表
mageck count \
  -l human_brunello_library.csv \
  -n screen_qc \
  --sample-label Plasmid_T0,Day0,Day14_DMSO_Rep1,Day14_DMSO_Rep2,Day14_Drug_Rep1,Day14_Drug_Rep2 \
  --fastq T0.fq.gz D0.fq.gz DMSO_R1.fq.gz DMSO_R2.fq.gz Drug_R1.fq.gz Drug_R2.fq.gz \
  --norm-method median
```

```python
import pandas as pd
import numpy as np

# 2. 快速审计 T0 基线样本的 Gini 系数、Zero-count 丢包率与 90th/10th 分位均匀度比
counts = pd.read_csv("screen_qc.count.txt", sep="\t")
t0 = np.sort(counts["Plasmid_T0"].values.astype(float))
n = len(t0)
gini = (2 * np.sum(np.arange(1, n + 1) * t0) / (n * np.sum(t0))) - (n + 1) / n
zero_pct = np.mean(t0 == 0) * 100
ratio_90_10 = np.percentile(t0, 90) / max(np.percentile(t0, 10), 1e-6)
print(f"Gini={gini:.3f} (<0.2 pass) | Zeros={zero_pct:.2f}% (<1% pass) | 90/10={ratio_90_10:.2f} (<6 pass)")
```

---

## 六、文库构建与 `T0` 基线异常排障诊断表

| 质控异常报警 | 根因排查 | 挽救与改进操作 |
|---|---|---|
| **`Plasmid_T0` 测序 `Gini > 0.25` 且 `Zero-count > 2%`** | 扩增感受态摇菌偏斜，或合成芯片扩增循环数过高导致拷贝扭曲 | **不可强跑后续传代。** 换低温电转感受态或降 `PCR` 环数重扩质粒池后再包装慢病毒 |
| **相比质粒库，`Day0` 早期细胞 `Gini` 突然恶化且重复相关性 `< 0.7`** | 转导细胞规模严重不足 `300×` 或抽提 `gDNA` 投入总量小于必需当量（`80k` 文库需 `160–240 μg`） | 清查转染总皿细胞数、合并扩增全部 `gDNA` 管上机测序，核对测序下机总有效映射读段率 (`Mapped ≥ 70%`) |
| **某条 `CRISPRi` 靶基因完全失灵无下降，但同细胞其他通路均敏感** | 目标基因采用替代下游 `TSS` 或该 `sgRNA` 序列含隐匿 `TTTT` 提前终止信号 | 比对本细胞系 `CAGE / ATAC` 验证主活跃启动子 `TSS`，替换不含 `Pol III TTTT` 截断信号的向导序列 |

---

> [!question]- 把甲减乙换成乙减甲，原来的结果变了吗？
> 差值的正负会互换，原来的观测没有改变。跨图比较时要把方向说清楚。

相关基础　[实验设计与统计功效，怎样数独立重复？](../00-公共基座/实验设计与统计基础/实验设计与生物学重复及统计功效.md)

## 关联关键词卡

* [基因编辑筛选CRISPR_KO_CRISPRi与CRISPRa机制差异](../关键词库/CRISPR功能筛选与扰动/基因编辑筛选CRISPR_KO_CRISPRi与CRISPRa机制差异.md)
* [混合文库覆盖度500x与Gini均匀度基线质控](../关键词库/CRISPR功能筛选与扰动/混合文库覆盖度500x与Gini均匀度基线质控.md)
* [sgRNA设计打分Azimuth靶向效率与CFD脱靶惩罚](../关键词库/CRISPR功能筛选与扰动/sgRNA设计打分Azimuth靶向效率与CFD脱靶惩罚.md)
