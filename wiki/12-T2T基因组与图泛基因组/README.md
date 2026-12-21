---
title: "12. T2T 基因组与图泛基因组 · 专题导航"
topic: "12-T2T基因组与图泛基因组"
updated: "2026-12-21"
---

# 专题十二：T2T 基因组与图泛基因组

本专题在基础比对与组装（专题六）、结构变异初探（专题一）之上，全面迈入无间隙端粒到端粒（Telomere-to-Telomere, **T2T**）与非线性图泛基因组（**Pangenome Graph**）前沿技术体系，沿着“**超长混合组装定相（`Verkko / hifiasm --ul` + `Switch vs Hamming`）→ 抛光反致错陷阱与着丝粒 `HOR / rDNA` 暗区（`Merqury QV / Flagger / StainedGlass / tidk`）→ 原生 `5mC / 6mA` 修饰直读与 `Fiber-seq`（`Dorado MM/ML / modkit`）→ 图泛基因组构建（`Minigraph-Cactus` vs `PGGB`）→ 图比对、`PanGenie` 无比对分型与 `PAV / Heaps` 防假缺失 → 跨参考坐标 `LiftOver` 陷阱与 `SV-eQTL / 图 GWAS` → 多倍体定相、`SubPhaser` 亚基因组拆解与 `Merqury` 多重峰质控**”推进，共 **7 篇核心长文**、**18 张关键词卡片**与 **18 张出版级 SVG 配图**。

> **前序基座与跨专题衔接**：常规测序 `HiFi / ONT` 物理原理见 [专题一第 02 篇](../01-测序技术与基因组变异/02-三代单分子长读长测序原理.md)；`SV / CNV` 常规调用与左对齐见 [专题一第 05/07 篇](../01-测序技术与基因组变异/05-结构变异CNV与PAV.md)；`BWT / FM-index` 与常规组装评价指标 `N50 / BUSCO` 见 [专题六第 02 篇](../06-序列比对组装与分子演化/02-索引结构BWT与从头基因组组装评估.md)。

---

## 长文阅读主线（7 篇）

| 序号 | 篇目 | 核心解决的问题 | 状态 |
|---:|---|---|---|
| 01 | [T2T 超长组装架构：`Verkko / hifiasm` 与单倍型定相](01-T2T超长组装架构Verkko与hifiasm单倍型定相.md) | `PacBio HiFi` + `ONT Ultra-Long (≥100 kb)` 图简化桥接、`Verkko` vs `hifiasm --ul`；Trio 与 Hi-C 分相原理及 **Switch Error vs Hamming Error** 算例；`CHM13v2.0` 补齐 `~200 Mb` 与 `tidk` 端粒校验 | **已完成（3 张配图）** |
| 02 | [T2T 抛光质控与着丝粒 `HOR / rDNA` 暗区解析](02-T2T抛光质控与着丝粒HOR_rDNA暗区解析.md) | **短读长 Illumina 抛光反而在 `rDNA/HOR` 引入假移码错（McCartney 2022）**；`Merqury QV = -10 log10(P)`（`QV50` = 99.999%）、`Flagger` 检测折叠重复、着丝粒 `HumAS-HMMER / StainedGlass` | **已完成（3 张配图）** |
| 03 | [长读长原生表观修饰：`5mC / 6mA` 与 `Fiber-seq` 解码](03-长读长原生表观修饰5mC_6mA与FiberSeq解码.md) | 无重亚硫酸盐降解直接读取 `Dorado 5mCG_5hmCG / 6mA`、`BAM MM/ML (0–255)` 编码与 `modkit pileup` 阈值；单倍型特异甲基化 `ASM`；**`Fiber-seq`** 同分子共测 `5mC + 6mA` 足迹穿透着丝粒暗区 | **已完成（3 张配图）** |
| 04 | [图泛基因组构建：`Minigraph-Cactus` vs `PGGB` 与图拓扑](04-图泛基因组构建MinigraphCactus与PGGB拓扑.md) | 单参考“参考偏倚”丢弃非参考序列；`GFA`（`S/L/W/P`）与 `rGFA` 稳定性；**`Minigraph-Cactus`（参考锚定无环 DAG）vs `PGGB`（`wfmash+seqwish+smoothxg` 无偏全比对有环图）** 权衡与 `odgi/vg` 处理 | **已完成（3 张配图）** |
| 05 | [泛基因组图比对、复杂变异 `PanGenie` 分型与 `PAV` 统计](05-泛基因组图比对基因分型PanGenie与PAV统计.md) | `vg giraffe` 与 `GraphAligner` 图映射；**`PanGenie` 单倍型 k-mer 短读长分型**突破重复区；`Heaps` 定律（开放 `γ > 0` vs 闭合 `γ < 0`）与 **`Liftoff` 破除“基因漏注释假 PAV”谬误** | **已完成（3 张配图）** |
| 06 | [T2T 参考迁移 `LiftOver` 陷阱与 `SV-eQTL / 图 GWAS` 闭环](06-T2T参考迁移LiftOver陷阱与SV_eQTL图GWAS.md) | `GRCh38 ↔ CHM13` 与作物品种跨版本 `UCSC liftOver / Liftoff` 分裂与倒位风险、严禁盲搬汇总统计；`SV-eQTL` 与图泛基因组捕获缺失遗传力及完整 T2T 审计清单 | **已完成（3 张配图）** |
| 07 | [多倍体基因组定相、亚基因组拆解与 `Merqury` 质控实战](07-多倍体基因组定相亚基因组拆解与Merqury质控实战.md) | 同源 vs 异源多倍体组装塌陷机制；**`hifiasm --n-hap` + Hi-C** 多倍体定相与 `--hom-cov` 锚定；**`SubPhaser`** 借亚基因组特异重复 `k-mer` 无先验拆解异源亚基因组；**`Merqury`** `QV` 算例与 `1x/2x/3x/4x` 多重峰拷贝谱审计 | **已完成（独立长文）** |

---

## 本专题配套关键词库（18 张词卡）

* **T2T 组装与分相（第 01 篇）**：[T2T 混合组装 Verkko 与 hifiasm_UL 策略](../关键词库/T2T与泛基因组/T2T混合组装Verkko与hifiasm_UL策略.md) ｜ [单倍型分相 Trio_HiC 与开关错汉明错](../关键词库/T2T与泛基因组/单倍型分相Trio_HiC与开关错汉明错.md) ｜ [端粒基序检测 tidk 与无间隙 CHM13 指标](../关键词库/T2T与泛基因组/端粒基序检测tidk与无间隙CHM13指标.md)
* **抛光质控与着丝粒（第 02 篇）**：[短读长抛光反致错与 rDNA_HOR 假共识](../关键词库/T2T与泛基因组/短读长抛光反致错与rDNA_HOR假共识.md) ｜ [组装质控 Merqury_QV 公式与 Flagger 折叠识别](../关键词库/T2T与泛基因组/组装质控Merqury_QV公式与Flagger折叠识别.md) ｜ [着丝粒高阶重复 HOR 与 StainedGlass 热图](../关键词库/T2T与泛基因组/着丝粒高阶重复HOR与StainedGlass热图.md)
* **长读长原生表观组（第 03 篇）**：[长读长原生修饰 5mCG 与 Dorado_MM_ML 标签](../关键词库/T2T与泛基因组/长读长原生修饰5mCG与Dorado_MM_ML标签.md) ｜ [碱基修饰堆积 modkit 阈值与单倍型 ASM](../关键词库/T2T与泛基因组/碱基修饰堆积modkit阈值与单倍型ASM.md) ｜ [染色质纤维 Fiber_seq 的 6mA 足迹与暗区可及](../关键词库/T2T与泛基因组/染色质纤维Fiber_seq的6mA足迹与暗区可及.md)
* **泛基因组图谱构建（第 04 篇）**：[泛基因组图拓扑 GFA 格式与 rGFA 坐标系](../关键词库/T2T与泛基因组/泛基因组图拓扑GFA格式与rGFA坐标系.md) ｜ [建图流程 Minigraph_Cactus 与 PGGB 无参对比](../关键词库/T2T与泛基因组/建图流程Minigraph_Cactus与PGGB无参对比.md) ｜ [参考偏倚消除与单倍型路径压缩边界](../关键词库/T2T与泛基因组/参考偏倚消除与单倍型路径压缩边界.md)
* **图分型与 PAV 统计（第 05 篇）**：[图比对器 vg_giraffe 与 GraphAligner 长读长映射](../关键词库/T2T与泛基因组/图比对器vg_giraffe与GraphAligner长读长映射.md) ｜ [非比对分型 PanGenie 与多态复杂 SV 解码](../关键词库/T2T与泛基因组/非比对分型PanGenie与多态复杂SV解码.md) ｜ [泛基因 PAV 统计 Heaps 定律与 Liftoff 防假缺失](../关键词库/T2T与泛基因组/泛基因PAV统计Heaps定律与Liftoff防假缺失.md)
* **参考迁移与群体应用（第 06 篇）**：[参考迁移 GRCh38 与 CHM13 的 LiftOver 分裂陷阱](../关键词库/T2T与泛基因组/参考迁移GRCh38与CHM13的LiftOver分裂陷阱.md) ｜ [结构变异 SV_eQTL 与泛基因组图 GWAS 关联](../关键词库/T2T与泛基因组/结构变异SV_eQTL与泛基因组图GWAS关联.md) ｜ [T2T 泛基因组工程闭环与跨版本复现审计](../关键词库/T2T与泛基因组/T2T泛基因组工程闭环与跨版本复现审计.md)

---

返回[知识库总览](../README.md) ｜ 返回[专题十一导航](../11-生物基础模型与Transformer应用/README.md) ｜ 进入[关键词库总目录](../关键词库/README.md)
