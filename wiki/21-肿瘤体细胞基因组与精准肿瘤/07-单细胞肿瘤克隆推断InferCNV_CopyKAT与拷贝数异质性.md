---
title: "单细胞肿瘤克隆推断：InferCNV、CopyKAT 与拷贝数异质性"
topic: "21-肿瘤体细胞基因组与精准肿瘤"
updated: "2026-12-30"
---

# `07｜单细胞肿瘤克隆推断`：`InferCNV`、`CopyKAT` 与拷贝数异质性

> **本篇定位**：[专题二十一第 02 篇](02-肿瘤纯度倍性ASCAT_PURPLE与亚克隆PyCloneVI.md) 展示了如何从 Bulk DNA 还原肿瘤纯度与亚克隆进化，但 Bulk 测序永远是数万个癌细胞的平均混合信号。进入单细胞分辨率后，从 `scRNA-seq` 直接推算大尺度体细胞拷贝数变异（`CNAs`）成为区分恶性上皮细胞与正常上皮细胞、并追踪瘤内亚克隆（Subclones）的黄金手段。然而，**单凭基因表达推拷贝数极易踩进两大深坑：选错非恶性参考细胞导致把组织特异高表达基因簇（如 `chr6p` MHC 区）当成假扩增，以及对纯表达无变化的拷贝中性杂合缺失（`cnLOH`）彻底失明！**

---

## 一、从 `scRNA-seq` 推断大尺度拷贝数的核心原理与参考细胞铁律

单细胞 RNA 测序存在极高的单基因转录爆发与技术脱扣（Dropout），不可能靠单个基因的表达高低判断其 DNA 拷贝数。**`InferCNV`**（Patel et al., 2014; Tirosh et al., 2016）与 **`CopyKAT`**（Gao et al., 2021）的底层共性在于**利用基因组空间连续性做降噪平均**：
1. 将所有检测到的表达基因严格按染色体物理坐标顺序排列；
2. 对每个细胞减去参照二倍体细胞的基线表达后，沿染色体以 **`101` 个相邻基因**为滑动窗口（如金字塔加权移动平均或高斯核平滑）取均值，抵消单个基因的随机表达波动，从而浮现跨越整条染色体臂或兆碱基（`≥ 5–10 Mb`）的大尺度扩增（Gain）与缺失（Loss）。

![相邻基因表达整体偏移和单个基因偏高的区别](assets/reading-21-block-pattern.svg)

*两排分别表示两种假设情形，数字是表达偏移的示意值。看到一段连续偏高值得进一步核实，单凭表达图不能确定 DNA 改变。*

> [!CAUTION]
> **致命红线——必须选对“同组织谱系正常二倍体参考细胞”！**
> 很多初学者在分析肺腺癌或结直肠癌时，随手把 `T 细胞 + 巨噬细胞` 设成 `InferCNV` 的 `ref_group_names` 去对比肿瘤上皮细胞。后果极其严重：免疫细胞高表达 `chr6p`（HLA/MHC 基因簇）与 `chr14`（免疫球蛋白重链）而上皮细胞低表达，于是所有正常上皮与肿瘤上皮在热图上都会在 `chr6p` 整齐显现一条**巨大的“假性缺失”**，而上皮特异高表达的角蛋白基因簇（`chr12 / chr17`）则被误判为**全员“假性扩增”**！
> * **工程规范**：永远优先纳入**同组织正常上皮细胞**（可来自癌旁正常对照组织或同一队列中确认二倍体的正常上皮）作为主参考；若仅剩免疫/基质细胞作参考，必须在下游严格剔除已知谱系特异高表达基因簇，或直接升级至整合等位基因相位的 **`Numbat`**！

---

## 二、纯表达推断的盲区与 `Numbat` 联合单倍型 `BAF + 表达` 破局

仅看总基因表达强度（`InferCNV / CopyKAT`）有一个数学上无法克服的硬盲区：它只能看到总拷贝数相对倍性均值的偏移，**既看不见全基因组加倍（WGD 整体四倍体）的绝对基线，也完全看不见总拷贝数仍等于 2 的拷贝中性杂合缺失（`cnLOH`, `2+0`）**！

**`Numbat`**（Gao et al., *Nat Biotechnol* 2023）彻底改变了单细胞克隆推断范式：它先利用群体参考单倍型（如 `1000 Genomes` + `Eagle2`）对样本内杂合种系 SNP 执行长程定相（Haplotype Phasing），把每条单细胞读段映射回父源/母源单倍型并聚合成跨基因块的**单倍型 B 等位基因频率（`BAF`）**，随后在联合**隐马尔可夫模型（`HMM`）**中融合“表达深度比 + 单倍型 `BAF` 偏斜”，一次性识别真二倍体、`cnLOH` 与亚克隆系统发育树：

| 真实染色体拷数状态 | 父/母单倍型拷贝 (`Major+Minor`) | `InferCNV / CopyKAT`（仅总表达深度） | `Numbat`（表达深度 + 定相 `BAF` 联合 HMM） |
|---|---|---|---|
| **正常二倍体（Diploid）** | `1 + 1`（总 CN = 2） | 平坦基线（$\approx 0$） | 深度平坦 + `BAF ≈ 0.5` $\implies$ **精准判为正常二倍体** |
| **拷贝中性 LOH（`cnLOH`）** | `2 + 0`（总 CN = 2） | **平坦基线（完全漏检，误当正常！）** | 深度平坦 + **`BAF` 强烈偏离至 `0` 或 `1`** $\implies$ **清晰检出 `cnLOH`！** |
| **单拷贝缺失（Loss / Del）** | `1 + 0`（总 CN = 1） | 下调信号（受表达噪声干扰易模糊） | 深度下降 + `BAF` 偏斜双证据互证，大幅降低假阴性 |
| **单拷贝扩增（Gain / Amp）** | `2 + 1`（总 CN = 3） | 上调信号 | 深度上升 + `BAF` 偏离至 `0.33 / 0.67`，可区分不平衡扩增与平衡四倍体 |

* **手算直觉（为何长程单倍型定相让超稀疏 `scRNA-seq` 能算出 `BAF`？）**：在 10x 3' `scRNA-seq` 中，单个杂合 SNP 在单颗细胞里平均仅被 `0.05` 条读段覆盖，单点完全没法算等位比。但经过群体参考单倍型定相后，整条染色体臂上 `500` 个杂合 SNP 的父源/母源等位基因相位被串联成统一方向，单颗细胞跨全臂汇总即可攒出 `20–50` 条带相位的等位读段！设某臂发生 `cnLOH`（`2+0`），单细胞汇总测得 `28` 条单倍型 A 读段、`0` 条单倍型 B 读段，二项检验零假设（$p = 0.5$）下的偶然概率低至 $2 \times 0.5^{28} \approx \mathbf{7.5 \times 10^{-9}}$，铁证如山！

---

## 三、`scDNA-seq` 亚克隆树与“遗传克隆 vs 非遗传转录可塑性”解耦

肿瘤耐药与转移究竟是由**特定 DNA 突变/CNV 亚克隆的达尔文自然选择**驱动，还是由**同一遗传克隆内癌细胞的非遗传表观/转录状态切换（Transcriptional Plasticity）**驱动？
* **单细胞转录组 UMAP 聚类的陷阱**：常规 `scRNA-seq` 聚类把细胞按“细胞周期、缺氧应激、EMT 间质化”分成簇——**同一个 UMAP 簇里常混着多个独立 DNA 亚克隆，而同一个遗传亚克隆又常常横跨多个功能状态簇！**
* **解耦方案**：
  1. **直接基因型–表型解耦**：将 `Numbat` 在同一批 `scRNA-seq` 细胞上推断出的**遗传亚克隆标签（Clone 1/2/3）**与无监督转录程序（如 NMF 模块：EMT、增殖、干扰素响应）做列联表与熵分析，检验某耐药表型是锁死在特定拷贝数亚克隆内（遗传驱动），还是在各克隆间均匀分布（非遗传可塑性）；
  2. **高分辨率金标准 `scDNA-seq`**：若需精确到 `< 1 Mb` 局灶扩增（如 `ecDNA`、`MYC` 微扩增）或单碱基点突变共现树，则需采用无扩增偏倚的直接文库构建 **`DLP+`**（Laks et al., 2019，全基因组单细胞拷贝数）或靶向扩增子 **`Tapestri`** 平台（单细胞 SNV + 表面蛋白），再与同块组织 `scRNA-seq` 通过拷贝数锚点对齐（如 `CloneAlign`）。

---

## 四、实战代码：R `InferCNV` 规范流程与 `Numbat` 联合推断

```r
# --- 模块 A：InferCNV（严守同谱系正常参考细胞 + 过滤低表达噪声基因） ---
library(infercnv)

infercnv_obj <- CreateInfercnvObject(
  raw_counts_matrix = counts_mat,           # 基因×细胞原始整数 counts（切忌传入 log/SCT 矩阵！）
  annotations_file  = "cell_annot.tsv",     # 两列无表头: cell_id \t cell_type
  delim             = "\t",
  gene_order_file   = "gencode_v44_pos.tsv",# 四列: gene_symbol \t chr \t start \t end
  ref_group_names   = c("Normal_Epithelial")# 优先使用同组织正常上皮；绝不盲用纯免疫细胞！
)

infercnv_obj <- infercnv::run(
  infercnv_obj,
  cutoff            = 0.1,      # 10x Genomics 稀疏数据用 0.1；Smart-seq2 全长数据用 1
  out_dir           = "infercnv_out",
  cluster_by_groups = TRUE,
  denoise           = TRUE,
  HMM               = TRUE,     # 开启 i6 HMM 离散状态估算亚克隆拷贝态
  num_threads       = 8
)
```

```r
# --- 模块 B：Numbat 联合单倍型 BAF 与表达深度推断（前置先跑官方 pileup_and_phase.R 生成 df_allele） ---
library(numbat)
# lambdas_ref 可由同组织正常细胞经 aggregate_counts(ref_counts, ref_annot) 生成
out <- run_numbat(
  count_mat   = tumor_and_normal_counts, # 基因×细胞原始 UMI 矩阵
  lambdas_ref = ref_internal,            # 正常二倍体表达参考轮廓
  df_allele   = df_allele,               # pileup_and_phase.R 产出的单细胞定相等位基因计数表
  genome      = "hg38",
  t           = 1e-5,                    # HMM 状态转移概率
  ncores      = 8,
  plot        = TRUE,
  out_dir     = "numbat_out"
)
# 提取单细胞恶性后验概率 p_cnv、拷贝数片段（含 cnLOH 标记）与克隆进化树：head(out$clone_post)
```

---

## 五、单细胞克隆推断常见排障自查表 & 参考文献

| 常见故障 / 误判现象 | 根因诊断 | 工程修正对策 |
|---|---|---|
| 所有上皮细胞在 `chr6p` 整齐出现大块“缺失”，`chr12` 出现“扩增” | 错把免疫细胞当唯一参考组，将组织谱系差异表达当成了拷贝数变异 | 补充同组织正常上皮进入 `ref_group_names`，并叠加 `Numbat` 定相 `BAF` 验证 |
| 已知肿瘤存在明显 `17p (TP53)` 杂合缺失，但 `InferCNV / CopyKAT` 毫无信号 | 该 `17p` 发生了总拷贝数仍等于 `2` 的 **`cnLOH`（`2+0`）**，纯表达深度完全不可见 | 切换至 `Numbat` 联合单细胞定相 `BAF` 精准捕捉 `cnLOH` 事件 |
| `InferCNV` 把高度增殖的正常细胞误标为癌细胞，或 HMM 运行爆内存 | 未过滤低质量/核糖体/细胞周期干扰，或全队列几万细胞未分患者独立运行 | 始终**按单个患者独立跑 `InferCNV / Numbat`**（跨患者杂合种系 SNP 不同且肿瘤进化独立！） |
| `CopyKAT` 在低纯度或近二倍体（如白血病/部分肉瘤）肿瘤中把恶性细胞全判为二倍体 | 该癌种本身驱动事件是点突变/融合而非大尺度非整倍体（CNV-quiet 肿瘤） | 不可单靠 RNA-CNV 判恶性，应联合 `VarTrix / SComatic` 提取单细胞体细胞点突变或融合读段交叉确认 |

### 参考文献
1. **Patel AP, Tirosh I, Trombetta JJ, et al. (2014).** *Single-cell RNA-seq highlights intratumoral heterogeneity in primary glioblastoma.* Science 344(6190):1396–1401.
2. **Tirosh I, Izar B, Prakadan SM, et al. (2016).** *Dissecting the multicellular ecosystem of metastatic melanoma by single-cell RNA-seq.* Science 352(6282):189–196.
3. **Gao R, Bai S, Henderson YC, et al. (2021).** *Delineating copy number and clonal substructure in human tumors from single-cell transcriptomes (CopyKAT).* Nature Biotechnology 39:599–608.
4. **Gao T, Soldatov R, Sarkar H, et al. (2023).** *Haplotype-aware analysis of somatic copy number variations from single-cell transcriptomes (Numbat).* Nature Biotechnology 41:417–426.
5. **Laks E, McPherson A, Zahn H, et al. (2019).** *Clonal decomposition and DNA replication states defined by scaled single-cell genome sequencing (DLP+).* Cell 179(5):1207–1221.
