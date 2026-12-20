---
title: "全长 cDNA 建库：PacBio Iso-Seq、ONT 与内引发偏倚"
topic: "17-全长异构体与表观转录组"
updated: "2026-12-19"
---

# `01｜全长 cDNA 建库`：`PacBio Iso-Seq`、`ONT` 与内引发偏倚

> **本篇定位**：短读长 `RNA-seq` 每次只能偷窥 `150 bp` 碎片，面对一个拥有 `10` 个外显子、相距 `5 kb` 的两个可变剪接位点“到底是不是同一条全长 mRNA 分子上的组合”，短读长全凭 EM 概率盲猜！长读长一次拉通端到端全长，但同样藏着两颗致命水雷：**“读得够长 ≠ 真全长 `5'→3'`”**，以及 **“基因组富 `A` 区伪装成 `poly(A)` 尾巴制造大量截断假转录本”**。

---

## 一、`PacBio Iso-Seq` 核心前处理：`lima` 去引物与 `isoseq refine` 去嵌合

拿到 `PacBio HiFi` 环形一致性读段（`Q20+ / > 99.9%` 高准度单分子全长读长）后，千万别直接拿去比对组装，必须先经过严格的两道信号提纯（图 17-01-1）：

![PacBio IsoSeq上游流水线：HiFi CCS经过lima切双端引物与isoseq refine剥polyA去嵌合产出FLNC](assets/17-01-isoseq-lima-refine-pipeline.svg)

1. **`lima` 切除 `5'` / `3'` 扩增引物与验证首尾双端完整性**：
   * 在模板切换法（Template-Switching, `TSO` + `Oligo-dT`）建库过程中，真正的完整 cDNA 分子左端应严密携带 **`5'` TSO 接头**、右端严密携带 **`3'` 反转录接头**，称为 **全长读段（`FL`, Full-Length Reads）**。
   * 运行 `lima --isoseq` 剥除两端人工引物与样本条码；凡缺少任一侧引物者说明建库断片或聚合酶半途脱落，不可进入精编异构体库。
2. **`isoseq refine` 抓 `poly(A)` 尾 + 灭绝双分子人工嵌合（Concatemers）**：
   * 参数 `--require-polya` 强制检验 `3'` 端确实带着连续的腺苷酸 `poly(A)` 尾方判为方向锁定且结构可信的 **全长非嵌合读段（`FLNC`, Full-Length Non-Concatemer）**，并顺带切干净拖尾防止比对软件软裁剪混乱。
   * 如果连接阶段意外把两条不相关的 cDNA 首尾粘连在同一个环形哑铃接头里（内部中间多出一套对称接头序列），`refine` 会当场拆分或剔除这类假融合读段，避免后期错判成“新型肿瘤融合基因”！
   * 对应在 **`ONT PCR-cDNA / 直接 cDNA`** 流程上，这一角色由 **`Pychopper`** 完成方向翻转（将所有读段整齐转正为正义链方向）与全长识别。

---

## 二、头号假异构体制造机：内部寡聚 dT 错误引发（`Intrapriming`）

为什么拿长读长一通无脑聚类，动辄会生出几万条看起来像“新发现截断短亚型”的怪东西？元凶几乎总指向逆转录反应里的经典物理偷跑事件——**内引发（`Intrapriming / Internal Priming`）**（图 17-01-2）：

![寡聚dT引物错误退火到内含子或外显子富A区域制造假3端截断转录本机制](assets/17-01-internal-oligodt-intrapriming.svg)

1. **物理偷跑成因**：
   * 建库使用的 **`Oligo(dT)` 引物**本意是去结合成熟 mRNA 最末端的真正 `poly(A)` 尾巴；
   * 然而在真核基因组内含子、Alu 重复元件或某些富含腺嘌呤的编码外显子中间，天然分布着大量连续 `8–15 nt` 以上的 **`A-rich` 基因组序列**！在反转录温度波动下，引物顺手就“中途搭车”退火到前体 pre-mRNA 或成熟转录本内部的 `A-rich` 区起跑反转录。
2. **生信端绝对拦截特征**：
   * 由于测序读出来的右端自带了人工 `Oligo-dT` 接头加几颗真基因组自带的 `A`，单看 `FLNC` 外貌极其逼真地长成一条“全长 `5'→3'` 新短异构体”，实际上却是从一个长内含子中途生砍断头的残片！
   * **审计铁律**：把疑似新发现异构体的 `3'` 终止位点投影回参考基因组，向其 **`3'` 下游检查紧邻的 `20 bp` 基因组原始序列**——只要这段基因组底序列的腺苷酸比例 **`%A ≥ 60%–75%`**（或紧邻即有连续 ≥6 个纯基因组 `A` 滑串）且无任何已知 `Poly(A)` 信号，八九成就是 **内部引发假象**，务必优先清洗剔除！

---

## 三、`PacBio Iso-Seq` vs `ONT PCR-cDNA` vs `ONT Direct RNA (DRS)` 选型边界

| 技术平台路线 | 原始读长精度与错误谱 | 核心不可替代优势 | 最致命盲区与避坑要求 |
|---|---|---|---|
| **1. `PacBio Iso-Seq` / `Kinnex` (`HiFi`)** | 单分子一致 **`Q20–Q30+`**（`> 99.9%`），极低 Indel | **精确捕获单碱基微剪接边界、体细胞点突变连锁（Phased Isoform）**与融合结构零错位 | 必须经历反转录 cDNA 与 PCR（偏短片段、存在 RT 模板切换与 PCR 重复失真、丢掉原生 `RNA` 修饰） |
| **2. `ONT PCR-cDNA` / `Direct cDNA`** | 约 **`Q14–Q20`**（存在轻微 Indel 误差，对准参考需配高质量剪接对齐 `minimap2 -ax splice`） | 成本极低、单张 `PromethION` 芯片可跑出数千万级海量全长计数 | 依然经过反转录（有 `Intrapriming` 与 `RT-switching` 伪影）；`Direct cDNA` 无需 PCR 但需极高微克级纯 mRNA 起始量 |
| **3. `ONT Direct RNA (DRS, RNA004)`** | 如今 `RNA004` 化学体系已跃升至 `Q17–Q20` 水平 | **全宇宙唯一零反转录、零扩增！直接穿孔读取原始单分子 mRNA**：彻底免疫 `RT` 与 `PCR` 偏倚、直接称出真实物理 `poly(A)` 长度，且原汁原味保留 **`m6A / ψ` 碱基表观修饰电流**！ | 对输入总 RNA/mRNA 纯度与完整性要求高（微克级，新试剂盒逐步下探纳克级）；由于测序马达蛋白从 `3'` 端拽入并受微弱读断限制，极少部分极长转录本仍会出现 `5'` 端缓慢衰减截断 |

![PacBio IsoSeq HiFi高精度定剪接 vs ONT PCR cDNA高定量 vs ONT Direct RNA直接读取修饰与polyA长度对比](assets/17-01-pacbio-hifi-vs-ont-drs-cdna.svg)

---

## 关联关键词卡

* [全长转录组IsoSeq流程lima与refine去嵌合](../关键词库/全长异构体与表观转录/全长转录组IsoSeq流程lima与refine去嵌合.md)
* [寡聚dT内引发假截断Intrapriming陷阱](../关键词库/全长异构体与表观转录/寡聚dT内引发假截断Intrapriming陷阱.md)
* [PacBio_IsoSeq与ONT直接RNA_DRS对比](../关键词库/全长异构体与表观转录/PacBio_IsoSeq与ONT直接RNA_DRS对比.md)