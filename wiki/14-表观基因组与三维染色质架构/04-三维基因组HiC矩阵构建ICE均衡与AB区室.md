---
title: "三维基因组HiC矩阵构建ICE均衡与AB区室"
topic: "14-表观基因组与三维染色质架构"
updated: "2026-12-19"
---

# `04｜三维基因组 Hi-C` 矩阵构建、`ICE` 均衡与 `A/B` 区室

> **本篇定位**：在一维线性序列上相隔几十万个碱基的增强子与启动子，为何在细胞核里却能像开关一样严丝合缝发生物理对接？答案藏在**三维染色体折叠结构**里。本篇打通 `Hi-C / Micro-C` 接触矩阵从原始嵌合读段质控、**`Juicer (.hic)` vs `Cooler (.cool / .mcool)`** 双生态容器、**`ICE / KR` 矩阵迭代均衡**到多兆碱基 **`A/B` 区室正负定号防反转**的全流程。

---

## 一、`Hi-C` / `Micro-C` 空间捕获原理与 `Cooler` vs `Juicer` 生态选型

`Hi-C` 通过甲醛把细胞核内空间邻近的染色质交联固定、用限制性内切酶（如 `MboI / DpnII` 四碱基酶，或在超精细 `Micro-C` 中直接改用**微球菌核酸酶 MNase** 打碎到单核小体分辨率 `~150 bp`！）切割后末端加生物素重连、最后双端上机测序抓出跨空间嵌合接头（图 14-04-1）：

![Hi-C与Micro-C接触捕获及Juicer (.hic) 与Cooler (.cool/.mcool) 双核心容器](assets/14-04-hic-workflow-cooler-juicer.svg)

| 对比维度 | `Juicer` 生态（Aiden Lab, **`.hic`**） | `Cooler / HiGlass` 生态（Mirny Lab, **`.cool / .mcool`**） |
|---|---|---|
| **存储与核心工具链** | 单一压缩二进制 `.hic` 多分辨率包；GPU 加速提速且天然配合 `Juicebox` 交互预览 | 基于 HDF5 分块稀疏矩阵（`.cool` 单分辨率 / `.mcool` 多分辨率缩放金字塔）；无缝接轨 Python `cooltools / bioframe / hicexplorer` |
| **原生均衡算法** | **Knight–Ruiz (`KR`) 均衡**（数值矩阵极速对称平衡） | **迭代校正 (`ICE`, Iterative Correction)**（使矩阵各行各列总和恒等收敛） |
| **读段核心质控关口** | **务必用双端独立比对（Pairtools / Juicer）**：切忌普通 BWA 默认当连续短插入片段处理；健康 `Hi-C` 文库**顺式同染色体接触（`cis`）远高于反式跨染色体接触（通常 `cis > 60%–75%`）**，且必须踢除未切开自连（Dangling ends / Self-circles `< 1–2 kb`）伪信号！ |

---

## 二、`ICE / KR` 矩阵迭代均衡与距离幂律衰减曲线 $P(s)$

拿到原始接触计数矩阵 $M_{ij}$（基因组第 $i$ 个 bin 与第 $j$ 个 bin 之间捕获到的跨接读段对数）后，**绝不允许拿未经归一化的裸矩阵直接比强弱或画热图**——因为酶切位点密度、片段可比对性（Mappability）与 GC 含量会使某些 bin 天生比邻近 bin 更容易被捕获数倍！

![原始接触偏差vs ICE/KR迭代平衡使得行列和相等以及接触概率幂律衰减曲线P(s)](assets/14-04-ice-kr-normalization-ps.svg)

1. **`ICE / KR` 均衡数学本质（Matrix Balancing）**：
   * 假设每段 bin $i$ 带有未知局部技术偏倚系数 $b_i$，则观测计数近似等于 $M_{ij} \approx b_i b_j T_{ij}$；
   * `ICE` 算法通过反复迭代行除/列除（并先遮蔽覆盖低于下限的稀疏低覆 bin），解出偏向向量 $\mathbf{b}$，从而使得修正后的真接触矩阵 $\tilde{T}_{ij}$ **每一行与每一列的交互总和严格相等**（等价于消除一维测序可读性偏差，图 14-04-2）。
2. **随线性距离衰减特征曲线 $P(s)$（Contact Probability vs Genomic Separation）**：
   * 即使完全不看局部结构，两段 DNA 在细胞核内的三维碰撞概率随着一维碱基距离 $s$ 增加呈典型**幂律急剧衰减**（在 `100 kb – 5 Mb` 区间呈现经典的近似 $P(s) \sim s^{-1}$ 分形球状体斜率特征）。
   * 下游比较不同条件下的局域相互作用高低时（以及算 `TAD` 边界和 `A/B` 区室），**必须先算得“观测接触数 ÷ 该距离下的全染色体期望均值 $P(s)$”即 `Observed / Expected (O/E)` 矩阵**，否则对角线附近天然高的 100 倍距离近距离接触会直接淹没一切远距物理信号！

---

## 三、`A / B` 空间区室识别与 `PC1` 符号任意反转陷阱

把经 `O/E` 除掉距离效应后的矩阵继续取**皮尔逊相关系数矩阵**，就会惊讶地发现整条染色体在 `100 kb – 1 Mb` 尺度自动分裂成高度正相关与负相关交替的“国际象棋棋盘”方格——这正是著名的 **`A` 区室（开放、常染色质、富含基因与 `H3K27ac`）** 与 **`B` 区室（致密、异染色质、富集 `H3K9me3` 与贴近核纤层 `LAD`、贫基因）**！

![基于O/E相关矩阵分解PC1识别A与B区室必须绑定基因密度或H3K27ac定正负号](assets/14-04-ab-compartments-pc1-sign.svg)

> [!CAUTION]
> **致命高频低级错觉：`PC1 > 0` 不一定就是 `A` 区室！**
> 在对每一条染色体单独跑特征值分解（PCA / Eigenvector decomposition）时，任何特征向量 $\mathbf{v}_1$ 与 $-\mathbf{v}_1$ 在线性代数上**完全等价**！软件运行第 `chr1` 时可能输出“正值代表 `A`”，而同一批代码跑到 `chr2` 时符号随机倒转为“负值代表 `A`”；或者对照组与处理组各跑一遍 PCA 后正好有一组第 `chr3` 翻了个符号——粗心者直接把对照组 `+` 减处理组 `-`，瞬间报出“全染色体 `chr3` 整体发生史诗级 `A→B` 大翻转”的纯属乌龙假结论！
>
> **唯一强制校对标准（Phasing Eigenvector Sign）**：
> 提取 **`PC1` 特征向量后，立刻计算它与已知每 bin 的“GC 含量 / 蛋白编码基因密度 / H3K27ac ChIP 均值”的皮尔逊相关系数！若相关性为负（`r < 0`），立即将整条染色体的 `PC1` 向量乘以 `-1` 整体翻转，强制锁死 `PC1 > 0 严格对应开放活跃的 A 区室`！**（`cooltools eigs-cis --phasing-track` 原生支持自动定号校对）

---

## 四、`Hi-C` 接触矩阵构建、`ICE` 均衡与 `A/B` 区室定号实战工作流模板

```bash
# 1. Hi-C 专用 BWA-MEM 参数（-S 跳过配对抢救，-P 独立配对，-5 优先 5' 端主比对，-M 标次级比对）
#    经管道直连 pairtools 四连击：parse -> sort -> dedup -> split
bwa mem -SP5M -t 16 hg38.fa hic_R1.fq.gz hic_R2.fq.gz \
  | pairtools parse --min-mapq 40 --walks-policy 5unique \
      --max-inter-align-gap 30 --chroms-path hg38.chrom.sizes --nproc-in 4 --nproc-out 4 \
  | pairtools sort --nproc 8 \
  | pairtools dedup --mark-dups --output-stats sample.dedup.stats --nproc-in 4 --nproc-out 4 \
  | pairtools split --output-pairs sample.nodups.pairs.gz --output-sam sample.nodups.bam

# 检查 cis 顺式占比（健康文库通常 cis > 60%–75%）与 PCR 重复率
grep -E "^(total|total_nodups|cis|trans|cis_20kb\+)" sample.dedup.stats

# 2. Cooler 构建 10 kb 稀疏矩阵 -> ICE 均衡 -> 多分辨率 .mcool 金字塔
cooler cload pairs -c1 2 -p1 3 -c2 4 -p2 5 \
  hg38.chrom.sizes:10000 sample.nodups.pairs.gz sample.10kb.cool
cooler balance -p 16 sample.10kb.cool

cooler zoomify --balance -p 16 \
  -r 10000,25000,100000,500000 \
  -o sample.mcool sample.10kb.cool

# 3. 制备 100 kb GC 含量轨（或基因密度轨），用 cooltools eigs-cis 强制定向 A/B 区室符号（E1 > 0 恒为 A）
cooltools genome binnify hg38.chrom.sizes 100000 > bins_100kb.bed
cooltools genome gc bins_100kb.bed hg38.fa > gc_100kb.tsv

cooltools eigs-cis \
  --phasing-track gc_100kb.tsv::GC \
  -o sample_ab_100kb \
  sample.mcool::resolutions/100000
# 输出 sample_ab_100kb.cis.vecs.tsv，其中 E1 即经 GC 定号锁定正负的 A/B 区室特征值
```

---

## 五、`Hi-C` 矩阵构建、`ICE` 均衡与 `A/B` 区室常见排障自查表

| 异常表现 | 底层原因剖析 | 排查与纠正举措 |
|---|---|---|
| **`cis` 接触比例 `< 50%`、`trans` 跨染色体连接泛滥** | 交联不充分或连接步骤发生大量细胞间随机非特异互连，导致文库充满背景噪声 | 核查 `sample.dedup.stats` 中 `cis` 与 `cis_20kb+` 有效长距顺式占比；若 `trans > 50%` 表明建库失败，严禁强行下探高分辨环 |
| **某条染色体在对照 vs 处理组间报出“整条染色体 `A↔B` 彻底翻转”** | 特征向量分解存在 $\pm \mathbf{v}_1$ 符号自由度，两组独立分解在该染色体恰好正负号相反 | 必须通过 `cooltools eigs-cis --phasing-track` 绑定 GC 含量、基因密度或 `H3K27ac` 强制锁死 `E1 > 0` 为 A 区室 |
| **`cooler balance` 迭代不收敛，或大面积 bin 均衡权重变为 `NaN`** | 测序深度过浅导致所选分辨率下矩阵过于稀疏，或低可比对性重复区占比过高 | 调粗分辨率（如先从 `25 kb / 50 kb` 试起）并检查 `mad_max` / `min_nnz` 稀疏过滤门槛，勿在低深文库硬拉 `1–5 kb` 矩阵 |
| **长距嵌合连接捕获量极低、近距离自连比例暴涨** | 误用普通 WGS `bwa mem` 默认配对策略强行拉近配对，或未过滤 `< 1–2 kb` Dangling ends / Self-circles | 严格使用 `bwa mem -SP5M` 配合 `pairtools parse`，并在统计有效 `cis` 对时剔除近距未切自连伪信号 |

---

## 关联关键词卡

* [HiC接触矩阵格式Cooler与Juicer平衡](../关键词库/表观与三维染色质/HiC接触矩阵格式Cooler与Juicer平衡.md)
* [矩阵均衡ICE与KR及接触距离衰减Ps](../关键词库/表观与三维染色质/矩阵均衡ICE与KR及接触距离衰减Ps.md)
* [三维AB区室PC1基因密度定号校准](../关键词库/表观与三维染色质/三维AB区室PC1基因密度定号校准.md)
