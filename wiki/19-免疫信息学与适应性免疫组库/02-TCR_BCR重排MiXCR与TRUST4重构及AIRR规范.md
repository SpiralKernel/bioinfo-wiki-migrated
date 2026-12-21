---
title: "TCR / BCR 重排：MiXCR 与 TRUST4 重构及 AIRR 规范"
topic: "19-免疫信息学与适应性免疫组库"
updated: "2026-12-20"
---

# `02｜TCR / BCR 重排`：`MiXCR` 与 `TRUST4` 重构及 `AIRR` 规范

> **本篇定位**：脊椎动物淋巴细胞靠体细胞 **`V(D)J` 基因片段随机剪接重组** 以及末端脱氧核苷酸转移酶（`TdT`）在接头处随机塞入 `N/P` 碱基，制造出天文数字级别的多样性免疫库——**任何一本标准参考基因组上，都不存在你体内此刻正在增殖的那条 `TCR CDR3` 完整序列！** 本篇拆解靶向组库标准引擎 **`MiXCR`**、直接从普通组织转录组挖掘 `TCR/BCR` 的 **`TRUST4`** 以及 **`AIRR`** 社区规范与扩增不均度指标防误导。

---

## 一、`MiXCR`（Bolotin 等, *Nat Methods* 2015）：V(D)J 种系锚定与 `UMI` 聚簇纠错

专为 **`TCR`（α/β/γ/δ）** 与 **`BCR`（免疫球蛋白重链 IGH、轻链 IGK/IGL）** 靶向扩增建库（`5' RACE / Multiplex PCR`）打造的 **`MiXCR`**（Bolotin 等, *Nature Methods* 2015）遵循严密的三级漏斗（图 19-02-1）：

![MiXCR三步漏斗核心机制：k-mer对齐种系VDJ碎片、跨越接合拼接出完整CDR3序列与UMI纠错克隆聚类](assets/19-02-mixcr-vdj-cdr3-assembly.svg)

1. **`Align`（局部 k-mer 种子对齐种系基因段）**：把读段匹配到 `IMGT` 参考 `V`、`D`、`J` 及恒定区 `C` 基因库（特别处理 `CDR3` 最外缘两个高度保守定位地标：上游 **`104` 号半胱氨酸 `Cys (C)`** 到下游 **`118` 号苯丙氨酸/色氨酸 `Phe/Trp (F/W)`** 之间就是千变万化的抗原直接接触核心 **`CDR3` 环区**！）。
2. **`Assemble`（局部重叠群拼接与测序错纠偏）**：哪怕原始 reads 有微弱随机错误，只要核心 `CDR3` 相同或极相近低频副本呈围绕主克隆辐射状分布，算法将其合并聚拢至同一真克隆型（Clonotype）防把错读算成成百上千虚假“稀有微克隆”。
3. **`UMI` 去重定量铁律**：由于 `5' RACE / PCR` 循环对不同长度扩增效率有明显偏倚，定量真实克隆细胞拷贝数时务必用带有 **`UMI` 分子标签（如 `MIGEC / MiXCR` `refineTagsAndSort`）** 的流程合并 PCR 副本！

---

## 二、`TRUST4`（Song 等, *Nat Methods* 2021）：不花冤枉钱，从现有 `Bulk RNA-seq` 挖出 `TCR/BCR`

手上已经有几千例 `TCGA` 或临床肿瘤普通 **`Bulk RNA-seq`** 数据，没法重采血去做专项 `TCR-seq` 怎么办？哈佛刘小乐团队推出的 **`TRUST4`**（Song 等, *Nature Methods* 2021）给出极致方案（图 19-02-2）：

![TRUST4工作机制图：从普通肿瘤微环境Bulk RNA-seq筛选未映射及免疫座读段de novo拼出全长CDR3克隆](assets/19-02-trust4-bulk-rnaseq-de-novo.svg)

1. **提取与快速 `de novo` 锚定组装**：从 `.bam` 直接挑出落进 `14/7/2/22` 号染色体重排区与所有未成功比对（`Unmapped`, 恰恰装着带有大段陌生 `N/P` 随机插入的 `CDR3` 读段！）的候选碎片，基于紧凑高度优化的后缀树与图局部从头拼装出完整跨越 **`V-D-J` 接合点的真实 `CDR3`** 及上游可变区序列。
2. **明确能力边界与灵敏度定位**：
   * 在肿瘤免疫浸润（`TME`）较丰富的样本中，`TRUST4` 能够精准捕获占主导优势扩增的前 `Top` 克隆型（`Clonotype Overlap` 极高）以及大量浆细胞高表达的 `BCR` 重链分枝；
   * **绝对盲区注意**：普通 `Bulk RNA-seq` 里 `T/B` 细胞自身仅占极少数且不受靶向引物放大，对于“血液或低浸润冷肿瘤里极其稀有的孤立微克隆”，`Bulk RNA-seq + TRUST4` 召回率远低于专精深度靶向扩增测序（且受样本自身 `T` 细胞浸润总比例严重混杂）。

---

## 三、`AIRR` 规范字段（`rearrangement.tsv`）、假克隆筛除与克隆指数防坑

不同分析软件输出千奇百怪格式会导致无法复用！国际 **`AIRR`（Adaptive Immune Receptor Repertoire）社区** 立下了统一的表格契约（关键字段：`sequence_id`, `v_call`, `d_call`, `j_call`, `junction_aa`, `cdr3_aa`, `productive`, `duplicate_count`）（图 19-02-3）：

![AIRR标准清洗规则：过滤productive=FALSE非生产性重排与平衡不同总读深度的归一化Gini及Shannon多样性](assets/19-02-airr-productive-clonality-diversity.svg)

1. **先剃除非生产性重排（Non-productive Rearrangements, `productive == FALSE`）**：
   * 淋巴细胞两条同源染色体先重排其中一条，若运气不好移码（`Out-of-frame`）或在中途意外造出终止密码子（`Stop Codon`），细胞会被保留着这条**永远翻译不出功能受体的“历史残次品废基因”**，然后转去重排另一条染色体并正常活下来！做蛋白识别与克隆扩增分析前，除非特意研究基因组演化残余信号，**务必过滤只留 `productive == TRUE`（In-frame 且无终止子）**！
2. **克隆扩增指数（`Clonality = 1 - Pielou's Evenness`, `Gini`, `Shannon Entropy`）千万注意“测序深浅偏差”！**
   * 直接拿 100 万读段的样本 A 和只测了 5 万读段的样本 B 比较原始“检出独立克隆数（Richness）”，样本 A 永远高出十倍；在统计多样性和扩增集中度前必须先进行 **等深度稀疏抽样平衡（Rarefaction / Downsampling）** 或采用抗深度偏差的 **`Chao1` / `1 - Normalized Shannon`（Clonality Index, 值域 `0–1`，越接近 `1` 代表少数组特异克隆强势霸屏扩增！）**。

---

## 四、数学公式：克隆性指数与等深度稀释（`Rarefaction`）定标

给定已清除非生产性重排（仅留 `productive == TRUE`）且经 `UMI` 去重后含 $N$ 个独立克隆型、各克隆分子占比为 $p_i = n_i / \sum_{k=1}^N n_k$ 的免疫组库样本，**香农多样性熵** 与 **克隆集中度 (`Clonality`)** 严格定义如下：
$$H = -\sum_{i=1}^{N} p_i \ln(p_i), \qquad \text{Clonality} = 1 - \frac{H}{\ln(N)} \quad (N > 1)$$
需注意该公式仅定义于 $N > 1$（当样本呈极端单克隆 $N = 1$ 时按定义直接记为 $\text{Clonality} = 1.0$，避免除以 $\ln(1) = 0$）。当千万细胞均等分散时 $H \to \ln(N)$，故 $\text{Clonality} \to 0$；一旦某单一抗原驱动克隆霸占全池 $95\%$ 拷贝，熵 $H$ 趋向极小而 $\text{Clonality} \to 1$。注意 $N$（总观察独特克隆种类数）强烈依赖抽样总深度 $M$ ——跨样品对比丰富度之前务必将所有样本按共同最小阈值 $M_{\min}$（如均抽样至 `10,000` 个有效 `UMI` 免疫分子）无放回重抽样拉平，防止把测得深错当免疫多样性高！

---

## 五、实战代码：`MiXCR` 全长组装、`TRUST4` 常规 RNA-seq 反推与 `AIRR` 清洗

```bash
# 1. MiXCR：带 5' RACE UMI 的靶向 TCR/BCR 全自动组装与纠错（支持生成 AIRR 标准格式）
mixcr analyze generic-amplicon-with-umi \
  --species hsa \
  --rna \
  --tag-pattern "^(UMI:N{12})(R1:*)\^(R2:*)" \
  --floating-left-alignment-boundary --floating-right-alignment-boundary \
  sample_R1.fq.gz sample_R2.fq.gz mixcr_out/sample

# 2. TRUST4：无需专门 VDJ 富集，直接从现有肿瘤 Bulk RNA-seq BAM 从头组装免疫受体！
run-trust4 \
  -b tumor_rnaseq.bam \
  -f hg38_bcrtcr.fa --ref human_IMGT+C.fa \
  -t 16 -o trust4_out/sample
```

```python
import pandas as pd
import numpy as np

# 3. 依据 AIRR rearrangement.tsv 清理 Non-productive 并计算 Clonality 指数
df = pd.read_csv("sample_airr.tsv", sep="\t")
# 兼容 AIRR 可选字段 cdr3_aa 与必填连接区字段 junction_aa（优先使用 cdr3_aa，缺失时回退 junction_aa）
clone_col = "cdr3_aa" if ("cdr3_aa" in df.columns and df["cdr3_aa"].notna().any()) else "junction_aa"
# 按 AIRR 规范，分子计数优先使用 UMI 折叠计数（umi_count / consensus_count）；无 UMI 时才回退 duplicate_count
count_col = next((c for c in ("umi_count", "consensus_count", "duplicate_count") if c in df.columns), None)

prod = df[(df["productive"] == True) & (df[clone_col].notna())].copy()
counts = prod.groupby(clone_col)[count_col].sum().values if count_col else prod.groupby(clone_col).size().values
counts = counts[counts > 0]
p = counts / counts.sum() if counts.sum() > 0 else np.array([])

if len(p) == 0:
    clonality = np.nan
elif len(p) == 1:
    clonality = 1.0  # 极端单克隆 (N = 1) 按定义记为 1.0，避免除以 ln(1) = 0 产生 ZeroDivisionError / NaN
else:
    clonality = 1.0 - (-np.sum(p * np.log(p)) / np.log(len(p)))

print(f"Clone={clone_col}, Count={count_col}, Productive clonotypes={len(p)}, Clonality={clonality:.4f}")
```

---

## 六、免疫组库组装与统计常见排障自查表

| 异常表现 | 底层原因剖析 | 排查与纠正举措 |
|---|---|---|
| **`1-read` 微克隆数量畸高且全是仅差主克隆 `1 bp` 的近亲** | 测序误差未经质量和频率聚类合并，或未跑 `UMI` 纠错 | 检查 `MiXCR assemble` 错误聚类参数是否被关闭，确认是否真带入 `UMI` 去重步骤 |
| **样本 A（热肿瘤）`TRUST4` 克隆数是样本 B（冷肿瘤）的 `20` 倍** | 肿瘤微环境整体浸润 `T/B` 淋巴细胞绝对总量相差巨大 | 严禁直接对比原始克隆数；按样本总免疫读段占比评估浸润强度，并对总有效受体读段做等量抽样归一 |
| **`productive == TRUE` 过滤完后只剩不到 `20%` 读段** | 实验以基因组 `gDNA` 建库（含大量失活单倍型重排残片与假基因），或存在引物非特异扩增 | 基因组 `gDNA` 建库先天带入近 `50%` 历史无效等位重排属正常现象；严密滤除后仅保留有功能翻译记录算多样度 |

---

## 关联关键词卡

* [免疫组库MiXCR_UMI纠错与CDR3组装](../关键词库/免疫信息学与免疫组库/免疫组库MiXCR_UMI纠错与CDR3组装.md)
* [肿瘤微环境RNAseq反推TRUST4重构](../关键词库/免疫信息学与免疫组库/肿瘤微环境RNAseq反推TRUST4重构.md)
* [AIRR标准规范与克隆扩增Gini_Shannon指标](../关键词库/免疫信息学与免疫组库/AIRR标准规范与克隆扩增Gini_Shannon指标.md)