---
title: "特征提取与拟合：SigProfilerExtractor 非负矩阵分解"
tags: [SigProfilerExtractor, NMF, Refitting, 过拟合]
topic: "21-肿瘤体细胞基因组与精准肿瘤"
updated: "2027-01-01"
---

# 特征提取与拟合：`SigProfilerExtractor` 非负矩阵分解

> **核心定位**：**`SigProfilerExtractor`（Islam et al., *Cell Genomics* 2022）** 用队列级无偏 `NMF` 提炼隐藏突变机制；但在少量突变的临床小样品中若对全套 `COSMIC 60+` 参考特征做盲目线性拟合 **`Refitting`**，极易堆出完全荒谬的虚假致癌归因。

## 正确策略与 `Refitting` 防过度拟合戒律

1. **大队列优选无偏 `de novo NMF`**：有 `50–500` 例 `WGS` 数据时，使用 `SigProfilerExtractor` 把突变矩阵 $V_{96\times G} \approx W_{96\times K} H_{K\times G}$ 按不同秩数重复泊松重抽样检验稳定性与重构误差折中挑选最优 $K$，客观呈现本队真实物理病因组件再匹配已有 `COSMIC` 名录。
2. **小样品直接 `Refitting` 常见问题示范**：一个只含有 `35` 个点突变的 `Panel` 或白血病 `WES`，根本无法跑出唯一收敛 `NMF` 分解。若盲目输入包含 60 多个参考信号全库做无正则 `NNLS` 拟合，算法常靠把不相干的“紫外线 + 烟草 + 黄曲霉素”碎块各塞进去 `5%` 来凑高数学相似度。
3. **合规落地方案**：① 借助 **`SigProfilerAssignment`** 仅纳入该癌种高置信已知先验子集，开启稀疏加惩罚逆修剪；② 把低绝对贡献（`< 5%–10%` 占比或少于必要支持计数）的弱分配强制清零；③ 核查排除已知纯属测序技术伪影的 `COSMIC` 黑名单特征（`SBS27, 43, 45..60`）。

## 关联条目

* **主讲长文**：[03｜体细胞突变特征：COSMIC SBS / DBS / ID 与 SigProfiler 提取](../../21-肿瘤体细胞基因组与精准肿瘤/03-体细胞突变特征COSMIC_SBS_DBS_ID与SigProfiler.md)
* **对称词卡**：[突变特征矩阵COSMIC_96三联体SBS_DBS与ID分类](突变特征矩阵COSMIC_96三联体SBS_DBS与ID分类.md) ｜ [内源外源突变特征APOBEC_dMMR与UV环境印迹](内源外源突变特征APOBEC_dMMR与UV环境印迹.md)
