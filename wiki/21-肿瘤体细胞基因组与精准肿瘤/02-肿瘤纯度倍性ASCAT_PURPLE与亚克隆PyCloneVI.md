---
title: "肿瘤纯度与倍性：ASCAT / PURPLE 与 PyClone-VI 亚克隆重建"
topic: "21-肿瘤体细胞基因组与精准肿瘤"
updated: "2026-12-20"
---

# `02｜肿瘤纯度与倍性`：`ASCAT / PURPLE` 与 `PyClone-VI` 亚克隆重建

> **本篇定位**：直接看肿瘤测序报告里的“原始变异等位基因频率 **`VAF = 0.20`**”就推断“这个突变只存在一小部分癌细胞里（亚克隆）”，是临床与癌症演化生信最普遍的认知谬误！当混入 `60%` 正常健康成纤维与免疫细胞，或者癌细胞发生了全基因组加倍变成四倍体时，哪怕一个全肿瘤 `100%` 癌细胞都携带的主干早期突变，`VAF` 依然低到 `0.20`！必须借助 **`ASCAT / PURPLE`** 解开纯度、倍性与局部拷贝数之谜。

---

## 一、`ASCAT` 与 `PURPLE`：从 `BAF` 与 `LogR` 解耦纯度 `Purity` 与倍性 `Ploidy`（图 21-02-1）

![ASCAT（Van Loo 2010）与PURPLE（Priestley 2019）如何同时利用种系杂合位点B等位频率BAF镜像分离度与覆盖深度LogR平台推演出唯一肿瘤纯度与全基因组倍性](assets/21-02-ascat-purple-purity-ploidy-baf-logr.svg)

1. **双信号观测耦合原理（ASCAT — Van Loo et al., *PNAS* 2010；PURPLE — Priestley et al., 2019）**
   * 单看基因测序绝对覆盖深度 **`LogR`（Log Depth Ratio）** 会彻底丢掉“全基因组整体四倍体翻倍（WGD, Whole Genome Duplication）”或“一边丢失另一边复制的拷贝中性杂合缺失 **`cnLOH (2+0)`**”；
   * 因此，现代肿瘤拷贝数引擎联合引入了患者自身 **正常生殖系杂合 SNP 位点（Heterozygous Germline SNPs）在肿瘤里的 `BAF`（B-Allele Frequency）镜像偏离度**：
     * 正常 `1+1` 二倍体平衡区间里 `BAF = 0.50` 保持一条线；
     * 若发生单侧缺失 `1+0`，当肿瘤纯度 $\rho = 80\%$ 时，杂合 `BAF` 会整齐分裂成对称的两条带；若肿瘤纯度跌到仅有 $\rho = 30\%$，那两条带会被大量正常 `0.50` 间质信号严重拽回挤压靠拢中线！
2. **网格搜索解耦不可辨识歧义与 `PURPLE` 优势**
   * `ASCAT` 与 **`PURPLE`（Purity and Ploidy Estimator，Hartwig / PCAWG 核心利器）** 通过联立 $(n_A, n_B)$ 局部整数拷贝数矩阵与纯度 $\rho \in (0, 1]$、倍性 $\psi \in [1.5, 6]$ 寻找最佳整数解格点；`PURPLE` 进一步结合 **`GRIDSS` 结构变异断点边界精确锁定突变台阶与借助体细胞 VAF 分布峰值消除高倍性解简并歧义**，即使在纯度低至 `15%–20%` 时依旧稳健！

---

## 二、把欺骗人的 `VAF` 还原成 `CCF`（癌症细胞分数）（图 21-02-2）

![相同肿瘤主干突变在不同纯度（30% vs 80%）与拷贝状态（1+0缺失 vs 2+2四倍体）下VAF截然不同，统一经公式转换归回CCF≈1.0主克隆主线](assets/21-02-vaf-to-ccf-copynumber-correction.svg)

* **黄金还原公式（VAF → Multiplicity → CCF）**
  * 假定样本肿瘤纯度为 $\rho$，该基因所在局域的肿瘤总绝对拷贝数为 $CN_T = n_A + n_B$（而周边混入的正常二倍体细胞永远是 $CN_N = 2$），则观测到的突变成比例预期满足：
    $$\mathbb{E}(\text{VAF}) = \frac{\rho \cdot m \cdot \text{CCF}}{\rho \cdot CN_T + (1 - \rho) \cdot 2}$$
    其中 $m \ge 1$ 为这枚突变实际落在几条肿瘤同源染色体拷贝上的 **拷贝多重数（Multiplicity，常见 $1$ 或发生加倍后为 $2$）**！
  * **直觉验证算例**：当纯度 $\rho = 40\%$、肿瘤局部未丢未扩呈常规 `1+1`（$CN_T = 2$）时，即使 `100%` 所有癌细胞主干克隆均携带该突变（$\text{CCF} = 1.0, m = 1$），测出来的裸 `VAF` 也仅等于 $\frac{0.40 \times 1 \times 1.0}{0.40 \times 2 + 0.60 \times 2} = \mathbf{20.0\%}$！再看局部扩增到 $CN_T = 4$ 的情形：若突变发生在扩增之后、仅占 4 条拷贝中的 1 条（$m = 1, \text{CCF} = 1.0$），期望 `VAF` 为 $\frac{0.40 \times 1 \times 1.0}{0.40 \times 4 + 0.60 \times 2} = \frac{0.40}{2.80} \approx \mathbf{14.29\%}$（说明扩增背景下的低裸 `VAF` `14.3%` 依然代表 `100%` 主克隆）；而若 $m = 2$ 即突变发生在扩增前并随扩增复制，期望 `VAF` 则升高至 $\frac{0.80}{2.80} \approx \mathbf{28.57\%}$！

---

## 三、`PyClone-VI` 变分推断亚克隆聚簇与演化顺序定标（图 21-02-3）

![PyClone-VI（Gillis & Roth 2020）通过联合CCF与局部拷贝数概率模型将上万WGS体细胞突变聚类为Clonal主干与Subclonal分支](assets/21-02-pyclone-vi-subclonal-reconstruction.svg)

* **从旧款 MCMC 提速上百倍的变分推断引擎（PyClone-VI — Gillis & Roth, *BMC Bioinformatics* 2020）**
  * 全基因组肿瘤（WGS）往往有几万条突变；初代 `PyClone`（2014）纯靠传统 MCMC 采样动辄跑好几天卡死；**`PyClone-VI`** 引入离散有限混合近似与 **平均场变分推断（Variational Inference）**，兼顾精细贝叶斯多重数拷贝先验边缘化求解与极大队列（如 `PCAWG / TRACERx`）分钟级极速收敛。
* **科研演化定标铁律**：
  1. 若能同步对比 **原发灶 vs 转移灶 / 治疗前 vs 复发后多点取样（Multi-region Sequencing）**，单区域看似假主干克隆（Illusion of Clonal Dominance —— 仅在本采样角落恰好占 100%）会在跨区域联聚下瞬间原形毕露跌为地域私有亚克隆！
  2. 永远别把 **`< 15–20%` 低纯度样本或低深度 `30×` 外显子位点** 硬塞进亚克隆演化树拟合多分支，因为 `VAF` 置信区间太宽会把所有主克隆和亚克隆搅成一团无法分辨！

---

## 四、手算推导示例：如何用 `CCF` 识别 `WGD` 四倍体前后的突变演化时序？

假设一例肺腺癌经过 **`PURPLE`** 联合 `GRIDSS` 解析得出肿瘤纯度 $\rho = 0.60$、局部发生了全基因组加倍（`WGD`）呈等位拷贝数 $n_A = 2, n_B = 2$（即 $CN_T = 4$）。此时我们在深测 `WGS` 上测得同一基因上的两枚热点主克隆点突变（均满足全肿瘤细胞携带 $\text{CCF} = 1.0$）：
* **早发突变 $M_{\text{pre}}$（生于 `WGD` 加倍之前）**：随着染色体复制一起翻倍，占有 4 条里的 2 条拷贝（多重数 $m = 2$）。代入方程得期望频度：
  $$\mathbb{E}(\text{VAF}_{\text{pre}}) = \frac{0.60 \times 2 \times 1.0}{0.60 \times 4 + (1 - 0.60) \times 2} = \frac{1.20}{2.40 + 0.80} = \mathbf{0.375}$$
* **后发突变 $M_{\text{post}}$（生于 `WGD` 加倍之后）**：仅落进 4 条染色单体里的 1 条（多重数 $m = 1$），虽然全细胞普及率依然是 $\text{CCF} = 1.0$，实测裸 `VAF` 却骤降至：
  $$\mathbb{E}(\text{VAF}_{\text{post}}) = \frac{0.60 \times 1 \times 1.0}{3.20} = \mathbf{0.1875}$$
倘若不引入纯度与局部拷数多重数反推直接看裸频度，极易把发生在 `WGD` 后的全主克隆 $M_{\text{post}}$（`0.1875`）当成晚期 `Subclonal` 分支亚克隆；而在真单倍型定相或 `PyClone-VI` 多拷贝边际化概率矩阵下，两者均能精准归入 `CCF = 1.0` 并给出“先发 $M_{\text{pre}} \to \text{WGD} \to$ 后发 $M_{\text{post}}$”的演化时间轴。

---

## 五、实战代码流程：`PURPLE` 纯度倍性拟合与 `PyClone-VI` 亚克隆聚类

```bash
# 1. PURPLE 联合 AMBER(BAF) + COBALT(LogR) + GRIDSS SV 断点输出纯度倍性与体细胞拷贝校正
java -jar purple.jar \
  -reference NORMAL_SM -tumor TUMOR_SM \
  -amber amber_out/ -cobalt cobalt_out/ \
  -gc_profile GC_profile.1000bp.38.cnp \
  -somatic_vcf filtered.somatic.vcf.gz \
  -structural_vcf gridss.somatic.vcf.gz \
  -output_dir purple_out/

# 2. 准备 PyClone-VI 输入 TSV（mutation_id, sample_id, ref_counts, alt_counts, normal_cn, major_cn, minor_cn, tumour_content）
# 并运行均值场变分推断（40 次随机重启防止落入局部极小值，Beta-Binomial 应对过离散）
pyclone-vi fit \
  -i pyclone_input.tsv \
  -o pyclone_fit.h5 \
  -c 20 -d beta-binomial -r 40

# 3. 导出每位点所属聚类编号及后验 CCF 均值与概率置信度
pyclone-vi write-results-file \
  -i pyclone_fit.h5 \
  -o pyclone_clusters.tsv
```

---

## 六、常见异常与故障排查诊断表

| 异常现象 | 底层原因与数学机制 | 排查核查方法 |
|---|---|---|
| **`ASCAT / PURPLE` 报错全基因组最优解落在高倍性 `Ploidy ≈ 4.5+` 且 `Purity` 减半** | 二倍体低纯度与四倍体高纯度在仅看 `BAF+LogR` 时存在整数倍性简并解 | 查看 `PURPLE` 的 `som_fit`：确认常见单拷贝体细胞 `VAF` 峰位是否落在 `2N` 预测位置还是 `4N` 预测位置 |
| **`PyClone-VI` 把几乎所有突变拆出 7–8 个紧密挨着的假亚克隆簇** | 二项分布建模低估了测序扩增与捕获导致的过离散方差（Overdispersion） | 将发射分布从 `-d binomial` 切换至 `-d beta-binomial`，并剔除总测序深度 `< 40×` 的低深位点 |
| **同一位点出现多个看似 `CCF > 1.2` 的异常主克隆簇** | 局部极小区域发生未检出的亚片段串联扩增（`major_cn` 低估）或纯度略被低估 | 复核目标区间相邻拷贝数台阶断点是否遗漏，核查 `VAF` 分母 `CN_T` 赋值的准确度 |

---

## 关联关键词卡

* [肿瘤纯度与倍性ASCAT_PURPLE等位基因特异性拷贝数](../关键词库/肿瘤体细胞与精准肿瘤/肿瘤纯度与倍性ASCAT_PURPLE等位基因特异性拷贝数.md)
* [癌症细胞分数CCF由原始VAF还原克隆主次](../关键词库/肿瘤体细胞与精准肿瘤/癌症细胞分数CCF由原始VAF还原克隆主次.md)
* [肿瘤亚克隆演化聚类PyClone_VI变分推断模型](../关键词库/肿瘤体细胞与精准肿瘤/肿瘤亚克隆演化聚类PyClone_VI变分推断模型.md)
