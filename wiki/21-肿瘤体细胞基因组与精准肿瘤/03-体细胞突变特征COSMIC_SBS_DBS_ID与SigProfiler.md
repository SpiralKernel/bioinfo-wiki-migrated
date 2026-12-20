---
title: "体细胞突变特征：COSMIC SBS / DBS / ID 与 SigProfiler 提取"
topic: "21-肿瘤体细胞基因组与精准肿瘤"
updated: "2026-12-20"
---

# `03｜体细胞突变特征`：`COSMIC SBS / DBS / ID` 与 `SigProfiler` 提取

> **本篇定位**：癌症基因组就像一本记录了患者几十年暴露史和体内修复故障史的“分子档案日记”：日晒紫外线专门砸双联嘧啶、抽烟多环芳烃专门打在特定鸟嘌呤语境、而体内 `APOBEC` 酶暴走或错配修复瘫痪会留下一排一排独门印记。**Alexandrov 等（*Nature* 2020）** 建立的 **`COSMIC` 突变特征框架** 把散乱的点突变转化为高度可解释的致癌病因图谱。但生信初学者最容易掉进 **`Refitting` 过度拟合** 的深坑——给一个总共才 `40` 个突变的白血病强行拆出 15 种毫无关联的环境病因！

---

## 一、`COSMIC v3` 突变分类矩阵：96 三联体 `SBS`、78 `DBS` 与 83 `ID`（图 21-03-1）

![COSMIC mutational signature 标准化矩阵分类结构：6类主碱基替换配左右5'与3'相邻碱基构成96频道SBS、78连续双碱基DBS与83微量缺失微同源ID通道](assets/21-03-cosmic-96-trinucleotide-sbs-framework.svg)

| 突变特征通道 | 标准维度分解结构（Alexandrov et al., *Nature* 2020） | 核心生物学辨识价值 |
|---|---|---|
| **`SBS-96`（Single Base Substitutions）** | 按嘧啶参考归并出 6 类单替换（`C>A, C>G, C>T, T>A, T>C, T>G`）× 左邻 `4` 碱基 × 右邻 `4` 碱基 = **`96` 三核苷酸上下文通道** | 识别年龄时钟 `SBS1/5`、`APOBEC (SBS2/13)`、紫外线 `SBS7a/b`、烟草 `SBS4`、马兜铃酸 **`SBS22`** 等主力线索 |
| **`DBS-78`（Doublet Base Substitutions）** | 相邻双碱基同时发生连续替换的 **`78`** 类独立互斥双连模式 | 紫外线诱发极特征的 **`CC>TT` (`DBS1`)**、铂类顺铂耐药损伤 **`DBS5`**、烟草 **`DBS2`** |
| **`ID-83`（Small Insertions & Deletions）** | 基于扩增缩聚（均聚物单碱基滑动如 `[T]n`）vs 微同源介导连接（`MMEJ` 微同源长度）及长度分箱成 **`83`** 类上下文 | 微卫星错配失活 (`dMMR/MSI`) 标志性单碱基收缩 **`ID1/ID2`**，以及同源重组 `BRCA` 缺损特有的 **微同源长缺失 `ID6`**！ |

---

## 二、`SigProfilerExtractor` `de novo NMF` 提取 vs 已知特征 `Refitting` 过拟合陷阱（图 21-03-2）

![SigProfilerExtractor（Islam 2022）de novo NMF矩阵分解与单样本已知库Refitting对比：盲目对全库60+个SBS做最小二乘拟合会制造荒谬伪病因](assets/21-03-sigprofiler-nmf-denovo-vs-refitting.svg)

1. **队列级无偏发现：`SigProfilerExtractor`（Islam et al., *Cell Genomics* 2022）**
   * 当手头拥有大型队列（例如 `50–500` 例全基因组测序 `WGS` 样本）时，把全部病人的突变矩阵 $V_{96 \times G}$ 通过 **非负矩阵分解（`NMF`）** 近似拆成“特征基谱 $W_{96 \times K}$”×“暴露强度 $H_{K \times G}$”。
   * `SigProfilerExtractor` 在多层稳定性 Silhouette 轮廓系数和重构 Frobenius 残差降幅拐点之间自动选择最优特征数量 $K$，并将最终提取出的未知特征按余弦相似度（Cosine Similarity）对接已知 `COSMIC` 库及剥离合并特征成分。
2. **临床小样本高危陷阱：`Refitting`（如 `MutationalPatterns / deconstructSigs`）盲目乱装！**
   * 若患者仅仅测了 `1` 份靶向外显子 `WES` 甚至 `Panel` 样本（仅含 `30–80` 个体细胞突变！），此时绝对跑不动 `de novo NMF`；很多人便调用现成软件用全体 **`COSMIC 60+` 个参考特征去非负最小二乘强拟合（NNLS Refitting）**。
   * **荒谬后果**：为了凑出最优数学余弦相似度 `0.92`，算法会强给一位室内办公、滴酒不沾的白领血液癌样本里硬塞进 `5% 紫外线晒伤 + 8% 烟草诱变 + 4% 马兜铃酸` 等毫无道理的杂音信号！
   * **合规解决方案**：只保留本癌种先验生物学已验证存在特征白名单（Tissue-specific priors），结合 **`SigProfilerAssignment` 惩罚稀疏正则或要求单特征暴露贡献比例 > `5%–10%` 且绝对归因计数门槛（仅 ≥ `100` WGS / 足够 WES 突变量方作病因推断）**，并剔除已知测序假影特征（`COSMIC Sequencing Artifacts SBS27/43/45..60`）。

---

## 三、核心内源与外源致癌病因指纹图谱对照（图 21-03-3）

![核心COSMIC内源与环境突变印迹图谱解码：年龄时钟SBS1 CpG脱氨、APOBEC抗病毒酶误伤SBS2/13、dMMR与POLE超突变及UV CC>TT](assets/21-03-endogenous-apobec-mmr-vs-exogenous-uv.svg)

* **衰老与分子钟特征 (`SBS1` & `SBS5`)**：几乎存在于所有正常与肿瘤细胞；`SBS1` 源于 5-甲基胞嘧啶在 **`NpCpG` 三联体** 自发脱氨引发的 `C>T`，忠实累积随细胞有丝分裂年龄直线增长。
* **`APOBEC` 胞苷脱氨酶风暴 (`SBS2` & `SBS13`)**：专盯单链 `TpCpW`（W = A/T）位点猛砸出 `C>T` 与 `C>G`，常见呈沿染色体重排断端成群暴走的 **`Kataegis` 局部密集群**。
* **修复瘫痪与超突变体 (`POLE` & `dMMR`)**：外切酶结构域 **`POLE` 校对失活 (`SBS10a/b`)** 可将全外显子突变量狂拉破 `100 mut/Mb`；而 **`dMMR/MSI` (`SBS6/15/21/26/44 + ID1/2`)** 与 **`HRD BRCAness` (`SBS3 + ID6` 微同源缺失)** 则是直接决定免疫治疗或 `PARP` 抑制剂敏感性的精准分型利器！

---

## 四、数学规范：为什么 `WES` 拟合 `COSMIC` 必须先做三联体机会比例校正？

`COSMIC` 官方参考谱库（$W^{\text{WGS}}_{96 \times K}$）基于人类全基因组序列背景（`WGS`）构建；而人类编码外显子靶区（`WES`）富含高 GC 启动子与 `CpG` 岛。记某种特定三联体上下文 $i \in \{1,\dots,96\}$ 在全基因组的物理出现次数为 $G^{\text{WGS}}_i$，而在目标捕获 `Panel/WES` 靶区出现次数为 $G^{\text{WES}}_i$。直接统计 `WES` 突变计数向量 $v^{\text{WES}}_i$ 时，必须先乘以机会比缩放因子还原等密度背景向量：
$$v^{\text{scaled}}_i = v^{\text{WES}}_i \cdot \frac{G^{\text{WGS}}_i / \sum_j G^{\text{WGS}}_j}{G^{\text{WES}}_i / \sum_j G^{\text{WES}}_j}$$
若遗漏此步直接拿 `WES` 计数去套 `WGS` 参考库，含高 `CpG` 频率特征的 `SBS1 (NpCpG→NpTpG)` 将被系统性人为拉高约 **`1.8–2.5` 倍**，严重挤占正常时钟 `SBS5` 与其他病因分配份额。

---

## 五、实战代码：`SigProfilerExtractor` 队列分解与 `SigProfilerAssignment` 审慎拟合

```python
from SigProfilerExtractor import sigpro as sig
from SigProfilerAssignment import Analyzer as Analyze

# 1. 大队列 WGS (≥ 50 例)：执行无偏 de novo NMF 提取（评估 K = 1..15 稳定性与残差拐点）
sig.sigProfilerExtractor(
    input_type="vcf",
    output="sig_denovo_out",
    input_data="./wgs_somatic_vcfs/",
    reference_genome="GRCh38",
    minimum_signatures=1,
    maximum_signatures=15,
    nmf_replicates=100,
    opportunity_genome="GRCh38"
)

# 2. 单样本 / WES：避免对着全 60+ 谱库盲拟合！限定本癌种先验列表 + 启用惩罚稀疏分配
Analyze.cosmic_fit(
    samples="./wes_vcfs/",
    output="./wes_assignment_out/",
    input_type="vcf",
    context_type="96",
    genome_build="GRCh38",
    cosmic_version=3.4,
    exome=True,                     # 自动开启外显子三联体机会比率矫正！
    collapse_to_SBS96=True,
    make_decomposition_plots=True,
    exclude_signature_subgroups=["Artifact_signatures"] # 必要时排除或专门监控测序伪影类
)
```

---

## 六、常见异常与特征拟合踩坑自查表

| 异常输出特征 | 背后隐含错误原因 | 解决与过滤方案 |
|---|---|---|
| **样本暴现 `SBS27 / SBS43 / SBS45–60`** | 这些均系 `COSMIC` 明确标定的 **测序与比对技术伪影特征**（如 `FFPE / 8-oxoG` 或低质链偏倚） | 切勿当成真致癌物！立刻回查上游 VCF 的 `F1R2` 方向偏倚、`PoN` 及交叉污染滤网 |
| **总突变数 `< 40` 的小样被拆出 `7–8` 个零碎病因** | 非负最小二乘（NNLS）无稀疏惩罚过拟合噪音，强行分配 `5%` 假日光或烟草分量 | 调高稀疏度惩罚阈值（`add_penalty`），限定至癌种白名单并规定低于 `10%` 或少于绝对支持计数不报 |
| **只跑了 `SBS-96` 却在临床分型中漏看了 `BRCAness`** | 仅凭较平坦的 `SBS3` 与 `SBS5 / SBS40` 非常容易彼此混叠混淆，余弦相似度纠缠不清 | 必须联合生成并审视 **`ID-83` 通道微同源长缺失 `ID6`** 及 **`DBS-78`** 互证，大幅提升 `HRD/UV` 特异度 |

---

## 关联关键词卡

* [突变特征矩阵COSMIC_96三联体SBS_DBS与ID分类](../关键词库/肿瘤体细胞与精准肿瘤/突变特征矩阵COSMIC_96三联体SBS_DBS与ID分类.md)
* [特征提取与拟合SigProfilerExtractor非负矩阵分解](../关键词库/肿瘤体细胞与精准肿瘤/特征提取与拟合SigProfilerExtractor非负矩阵分解.md)
* [内源外源突变特征APOBEC_dMMR与UV环境印迹](../关键词库/肿瘤体细胞与精准肿瘤/内源外源突变特征APOBEC_dMMR与UV环境印迹.md)
