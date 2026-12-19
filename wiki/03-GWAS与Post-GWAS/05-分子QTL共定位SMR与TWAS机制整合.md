---
title: "05. 分子 QTL、贝叶斯共定位（coloc）与 SMR / TWAS 整合"
topic: "03-GWAS与Post-GWAS"
order: 5
depth: "原理与实战工作流（含完整手算推导）"
prerequisites: ["04. 条件独立分解与贝叶斯精细定位（COJO 与 SuSiE）"]
updated: "2026-12-14"
---

# 05. 分子 QTL、贝叶斯共定位（`coloc`）与 `SMR / TWAS` 整合

> **本篇定位**：约 90% 以上的 GWAS 显著位点落在非编码调控区，直接拿最近基因“猜靶点”的命中率远远不够。本篇介绍如何架起“**遗传变异 $\to$ 分子调控（`eQTL / sQTL`）$\to$ 复杂性状**”之间的证据桥梁：**如何在多细胞混杂与组织差异中解读分子 QTL？如何用 `coloc` 与多信号 `coloc.susie` 分辨“真共享同一变异”还是“两个不同变异靠 LD 挨在一起”？以及 `SMR / HEIDI` 与 `TWAS` 各自究竟检验了什么、离真正的“表达因果介导”还差哪一步？**
> **读完你将能**：① 分清 `eQTL` 与 `sQTL`（总表达不变时剪接比例依然显著关联 `0.2 -> 0.5 -> 0.8`）、表达 `log2` vs `RINT` 尺度差异、交互项 $\eta gT$ 与 Bulk 细胞比例混杂 $y = ce_A + (1-c)e_B$；② 手算经典 `coloc` $H_0\text{–}H_4$ 贝叶斯证据对齐与 **`H4/(H3+H4)=0.9` 而总体 `H4=0.09` 假共享陷阱**，并学会用 `coloc.susie` 处理多信号区；③ 拆解 **`SMR` 比值估计、$\text{HEIDI}$ 异质性检验（`nsnp_HEIDI` 含义）与 `TWAS`（`S-PrediXcan / FUSION`）**的三者统计边界。

---

## 引言：两张图峰顶刚好重合，不代表共享同一个原因！

打开基因组浏览器（如 LocusZoom），看到一个权重关联基因座的 GWAS 最高峰和某肝脏 eQTL 最高峰都指向同一个基因启动子附近——很多人会直接在论文里写“该 GWAS 位点通过调控该基因表达影响性状”。但严格统计学上，**两个关联峰重合存在三种完全不同的剧本**：
1. **LD 连锁撞车（Linkage / Distinct Causal Variants）**：变异 1 控制表型，变异 2 控制基因表达，两者恰好处于高度连锁不平衡，在两套独立样本中各自推高了整段区域的统计量（对应 `coloc H3`）；
2. **水平多效性（Horizontal Pleiotropy / Shared Variant, No Mediation）**：同一个变异独立通过路径 A 调控基因 X 表达、同时通过路径 B 调控邻近基因 Y 或表型本身——基因 X 的表达量其实并不介导表型；
3. **垂直因果介导（Vertical Pleiotropy / Mediation）**：变异改变基因 X 表达，进而引起下游表型变化。

`coloc`、`SMR/HEIDI` 与 `TWAS` 各自从不同角度排除剧本 1（LD 撞车）并量化共享/表达预测关联，但**没有哪个统计学工具能在纯观察汇总数据里无前提地替你完全敲死剧本 2 vs 剧本 3**。

---

## 1. 分子 QTL（`eQTL / sQTL`）的尺度、组织特异与细胞混杂

### 1.1 `eQTL` 效应尺度与总表达不变时的 `sQTL`

在单群体供体（例如同批 `N = 200` 只动物肝脏 RNA-seq + 基因型）中，顺式分子 QTL 检验如下线性模型（详见 [分子 QTL 与组织细胞混杂](../关键词库/GWAS与Post-GWAS/分子QTL与组织细胞混杂.md)）：

$$
y_i = \mu + \beta g_i + C_i \boldsymbol{\gamma} + \varepsilon_i.
$$

* **必须盯紧分子表型尺度**：若基因表达已经取了 $\log_2$，那么基因型 `0 / 1 / 2` 拟合出每份等位 $\beta = 0.4$ 对应表达反变换约 $2^{0.4} \approx \mathbf{1.32}$ 倍；但真实 GTEx 标准流水线通常对基因表达在样本间做完 **TMM 校正后进一步做跨样本逆正态变换（`RINT`；QTLtools 默认原始尺度，加 `--normal` 才启用分位正态化）**——此时的 $\beta$ 是归一化正态分位数差，绝对不能再拿 `2^beta` 当成倍数！
* **为什么总表达没变却照样出强 `sQTL`？** 假设某剪接簇有两条互斥外显子接缝 `J1` 与 `J2`（总读数恒为 `100`）：在基因型 `0 / 1 / 2` 上，`J1 / J2` 读数依次从 `20 / 80`（比例 `0.20`）跃升到 `50 / 50`（`0.50`）和 `80 / 20`（`0.80`）。基因整体转录总量纹丝不动（毫无 `eQTL` 信号），却呈现极强的内含子剪切比例关联（**`sQTL`**）！研究发育与剪接病时绝不能只盯着 `eQTL` 而忽略 `sQTL`。
* **不要混同 `差异表达分析（DEGs）` 与 `eQTL`**：两者回答的是不同的统计问题——差异表达检实验处理组 vs 对照组或表型状态之间的**组间均值差**，而 `eQTL` 检同处理/自然队列内跨供体的**顺式基因型-表达协变**。一个基因在处理后显著上调未必有任何顺式 eQTL，反之亦然，不能把“没有 cis-eQTL”误读为基因在疾病/处理中不起作用。

![eQTL尺度与sQTL恒定总表达跃迁及Bulk细胞组成混杂图](assets/03-05-eqtl-sqtl-and-cell-composition.svg)

### 1.2 组织特异性误判与 Bulk 细胞组成混杂

1. **不能靠“A 组织显著、B 组织不显著”宣布组织特异性**：A 组织样本 800 例而 B 组织只有 80 例时，同一个完全相同的调节效应在 B 组织就可能跨不过 FDR 线！检验真正效应差异须拟合交互模型 $y = \mu + \beta g + \delta T + \eta (g\times T) + \varepsilon$，直接检验交互项 **$\eta \ne 0$**，或联合使用多组织贝叶斯共享模型（`mashr`）。
2. **Bulk 组织表达的细胞组成代理陷阱**：块状组织测序实际测量的是多个细胞类型的加权平均 $y = c\,e_A + (1-c)\,e_B$（$c$ 为细胞类型 A 的比例）。即便某基因在两种细胞各自的表达水平毫无遗传调控，**只要该基因型碰巧调控了组织里细胞 A 所占比例 $c$**，Bulk 平均定量依然会跑出一个显著的伪细胞内 eQTL！

---

## 2. 贝叶斯共定位：`coloc`（$H_0\text{–}H_4$）与多信号 `coloc.susie`

### 2.1 `coloc` 的五种世界与先验竞争机制

经典单信号 **`coloc`**（Giambartolomei et al., 2014）假设一个局部候选区域内每种性状至多有 1 个作用变异，并将该区域的候选分布划分为 5 个互斥假说（详参 [共定位 coloc H0 至 H4 与多信号模型](../关键词库/GWAS与Post-GWAS/共定位coloc_H0至H4与多信号模型.md)）：
* $H_0$：两性状均无关联；$H_1$ / $H_2$：只有性状 1 / 性状 2 有关联；
* **$H_3$**：两性状都关联，但**由两个不同的变异引起**（即使它们之间 LD 很高）；
* **$H_4$**：两性状都关联，且**共享同一个因果变异**（不要求效应同号——增加表达完全可以降低表型风险！）。

**证据对齐直觉与归一化后验**：设两候选位点 A 和 B 的单性状贝叶斯因子对性状 1 为 $(100, 1)$（未归一化近似对比项 $W_3, W_4$ 还得乘 SNP 层面先验 $p_1, p_2, p_{12}$ 并计入 $H_0, H_1, H_2$ 一起归一化！取 `coloc` 默认先验 $p_1 = p_2 = 10^{-4},\; p_{12} = 10^{-5}$）：
* 若性状 2 为 $(100, 1)$（最高峰完全对准 A），则同位点交叉积原和 $\sum_j \mathrm{BF}_{1j}\mathrm{BF}_{2j} = 100\times 100 + 1\times 1 = \mathbf{10,001}$，异位点原和 $\sum_{j\ne k}\mathrm{BF}_{1j}\mathrm{BF}_{2k} = 100\times 1 + 1\times 100 = \mathbf{200}$；乘入上述先验与 $(W_0, W_1, W_2) = (1, 0.0101, 0.0101)$ 归一化后，五项后验为 $(H_0, H_1, H_2, H_3, H_4) = (\mathbf{0.8927},\; 0.0090,\; 0.0090,\; 1.8\times 10^{-6},\; \mathbf{0.0893})$（此时两性状各自单边 BF 尚弱，故大多数概率仍落在 $H_0$，但 $H_4$ 显著压倒 $H_3$）；
* 若性状 2 反过来为 $(1, 100)$（高峰落在 B），同位点与异位点原和瞬间对调为 `200` vs `10,001`，五项后验立即变成 $(H_0, H_1, H_2, H_3, H_4) = (\mathbf{0.9782},\; 0.0099,\; 0.0099,\; 9.8\times 10^{-5},\; \mathbf{0.0020})$！

在实际归一化中，各假说还会乘入 SNP 层面先验概率 $(p_1, p_2, p_{12})$：

$$
W_3 = p_1 p_2 \sum_{j \ne k} \mathrm{BF}_{1j}\mathrm{BF}_{2k}, \qquad W_4 = p_{12} \sum_{j} \mathrm{BF}_{1j}\mathrm{BF}_{2j}.
$$

因此提高先验 $p_{12}$ 或缩小/拉大候选窗口范围 $m$（共有配置有 $m$ 种，异位点配置有 $m(m-1)$ 种）都会改变 $PP.H_4$，规范汇报**必须跑先验敏感性检查（`coloc::sensitivity`）**！

![coloc H0至H4假说分解与多信号掩盖对比图](assets/03-05-coloc-h0-h4-and-susie.svg)

### 2.2 必须回避的 `coloc` 三大翻车坑

1. **拿条件比例 $H_4 / (H_3 + H_4) = 0.90$ 冒充总体共定位！**
   假设输出五项后验为 **$(H_0, H_1, H_2, H_3, H_4) = (0.40, 0.25, 0.25, 0.01, 0.09)$**。若有人只看 $H_4 / (H_3 + H_4) = 0.09 / (0.01 + 0.09) = \mathbf{0.90}$ 就兴奋宣称“共定位概率高达 90%”，这是大错特错！总体里模型分配了 **`0.90` 的概率认为至少一方压根就没有关联（$H_0+H_1+H_2$）**，真正的总体共享概率 $PP.H_4$ 只有可怜的 **`0.09`**。此外 **$1 - PP.H_4$ 也绝不是传统 $P$ 值**！
2. **只拿两项研究交集显著的 SNP 喂给 `coloc`**：经典新手错是只把 GWAS $P<10^{-5}$ 且 eQTL $P<10^{-5}$ 的少数交集位点放进表——恰恰删掉了那些“在一个研究里显著、在另一个研究里刚好不显著”的**用来否定共享、识别 $H_3$ 的核心区分证据**！必须传入完整对齐后全区域所有覆盖位点。
3. **在多独立信号区硬跑单信号经典 `coloc`**：若 GWAS 在该基因座有强信号 A 与较弱信号 B，而基因 eQTL 仅由 B 驱动，经典单信号 `coloc` 会全程盯着最亮眼的 A 不放，从而算出极高的 $PP.H_3$ 把真正的共享信号 B 错判为不共享！解决办法是使用 Wallace（2021）的 **`coloc.susie`**：先各自借助 `SuSiE` 将双性状拆分成独立可信信号分量，再逐对分量交叉共定位（此时与第 04 篇一样，双方分别必须提供兼容样本群体的有符号 LD 矩阵 $R$！）。

---

## 3. `SMR / HEIDI` 与 `TWAS`：统计学工具边界对比

除了逐一比对两区域后验，科研中同样高频出现的另外两大整合框架是 **`SMR / HEIDI`**（Zhu et al., 2016）和 **`TWAS`**（`FUSION / S-PrediXcan`，Gusev et al., 2016；详参 [SMR、HEIDI 与 TWAS 统计边界](../关键词库/GWAS与Post-GWAS/SMR_HEIDI与TWAS统计边界.md)）。

![SMR_HEIDI与TWAS统计路径与多效连锁区分机制](assets/03-05-smr-heidi-vs-twas-causality.svg)

### 3.1 `SMR` 工具比值 + `HEIDI` 异质性检验

**`SMR`（Summary-data-based Mendelian Randomization）**把强顺式 eQTL 当作工具变量，在满足有效工具变量与排除限制（无其他平行调控通路）等条件时估计表达每升高 1 个单位对复杂性状效应的 Wald 比值（例如某等位让表达增加 `0.4`、同时让复杂性状增加 `0.2`，则工具效应比值为 $0.2 / 0.4 = \mathbf{0.5}$，具体数值取决于双方的标准化/表型尺度；若由水平多效驱动，该比值并不能解作纯表达介导因果效应）。

但高 $T_{\text{SMR}}$ 本身并不能区分“共享单一调控变异（因果介导 / 水平多效）”与“两个靠 LD 贴在一起的不同变异（连锁碰撞）”！为此 **`HEIDI`（Heterogeneity in Dependent Instruments）** 检查邻近 `nsnp_HEIDI` 个关联 SNPs 算出来的比值是否相互一致：
* 若这组相关位点各自估出的表型/表达比值高度一致（$p_{\text{HEIDI}}$ 不显著，常见经验留存界如 $\ge 0.01$ 或 $\ge 0.05$），则**数据与单一共享变异模型相容**；
* **两大关键陷阱**：
  1. `nsnp_HEIDI = 4` 是用于检验异质性的邻近相关标记数，**绝不是发现了 4 个独立的工具变量！**
  2. **“未能拒绝 HEIDI 零假设（$p_{\text{HEIDI}} \ge 0.05$）”并不等于已经证明了共享因果！** 当 eQTL 或 GWAS 局部样本量偏小、检验功效不足时，哪怕真有两个不同变异，HEIDI 也因为没力气检出差异而平静输出大于 0.05；另外还要严格区分两类不可直接比较的结果：**完全没达到 `--peqtl-smr` 而根本未进结果表的基因/探针** vs **已算出 `p_SMR` 但因满足连锁条件的邻近 SNP 少于 `--heidi-min-m` 而令 `p_HEIDI` 输出为 `NA` 的行**——二者皆绝不能顺手补写为 `P = 1`！

### 3.2 `TWAS`（转录组全关联分析）与四大方法终极对比表

`TWAS` 先用有配对基因型 + 表达参考面板训练顺式表达预测权重模型 $\hat{E} = \sum_j w_j G_j$（如 Elastic Net / LASSO / BSLMM），再直接拿该权重对 GWAS 汇总 Z-score 进行加权组合，从而检验“**遗传预测的基因表达水平**”是否与性状显著关联：
* **权重覆盖率检查**：如果参考模型训练时用了 20 个权重 SNP，但你的 GWAS 汇总表只匹配上了其中 `80%` 且恰好漏掉了权重最大的那 2 个位点，算出来的 TWAS $Z$-score 会严重失真；
* **LD 连锁与共调控关联陷阱**：同一段高 LD 区间内不仅多个邻近基因的预测表达 $\hat{E}_k$ 会彼此高度共线（一次报出 5 个共显著基因），**单独的 `TWAS` 检验本身也不能像 `coloc / HEIDI` 那样直接排除“表达驱动变异与表型驱动变异靠 LD 连锁撞车”的局面**！因此常需进一步联用 **`FOCUS`** 在多基因间做联合精细定位与可信基因集（Credible Gene Set）优先排序——但也必须严守：**哪怕过了 `FOCUS`（甚至与 `coloc` / `HEIDI` 互证），预测表达关联依然不等同于已证实垂直表达因果介导**（始终可能是同一变异的水平多效性）。

| 整合方法 | 核心问题与数学对象 | 能否过滤 LD 连锁撞车？ | 能否独立区分子路径“表达介导”vs“水平多效”？ |
|---|---|---|---|
| **`coloc`** | 枚举全区变异配置评估 $H_0\text{–}H_4$ | **能**（以 $H_3$ vs $H_4$ 分离） | **不能**（两者均呈现高 $PP.H_4$） |
| **`SMR + HEIDI`** | 最强顺式工具变量比值 + 邻近一致性校验 | **部分能**（依赖 HEIDI 检验功效与样本量） | **不能**（仍受水平多效干扰） |
| **`TWAS` (`FUSION`)** | 多顺式变异加权预测表达 $\hat{E}$ 与性状相关 | **单独不能**（易被 LD 撞车与多基因共调控连坐；需配合 `FOCUS` 做局部基因集优先排序，或联合 `coloc / HEIDI` 过滤） | **不能**（需结合功能实验进一步验证） |

---

## 4. 实战工作流模板：`coloc.susie`（R）与 `SMR / HEIDI`

```r
# --- 模块 A：R coloc 经典单信号与多信号 coloc.susie 示例 ---
library(coloc)
library(data.table)

# 前提：d1 (GWAS) 与 d2 (eQTL) 在目标窗口内已完全对齐同一参考坐标与等位方向！
# 关键 API 坑（coloc >= 5 / 6.0.1）：
# 1. N 必须传单个标量（例如 median(gwas$N)）——若直接把向量 gwas$N 传进去会直接报错！
# 2. 当同时提供了 beta、varbeta 与确切的 sdY 时也可以省略 N；而 sdY=1 仅在表型标准差确实为 1（如经 RINT 标准化）时成立，否则应传入真实 sdY 或留空由标量 N + MAF 估算。
res_abf <- coloc.abf(
  dataset1 = list(snp = gwas$SNP, beta = gwas$BETA, varbeta = gwas$SE^2,
                  MAF = gwas$MAF, N = median(gwas$N), type = "quant", sdY = 1),
  dataset2 = list(snp = eqtl$SNP, beta = eqtl$BETA, varbeta = eqtl$SE^2,
                  MAF = eqtl$MAF, N = median(eqtl$N), type = "quant", sdY = 1)
)
print(res_abf$summary)
# 必跑敏感性检测：检查 PP.H4 是否过度依赖先验 p12！
sensitivity(res_abf, rule = "H4 > 0.8")

# 多信号区切换 coloc.susie：
# 1. N 依然必须为标量；LD 矩阵 R_gwas / R_eqtl 必须带有与 snp 一致的行列名（rownames/colnames = SNP ID）！
# 2. 若某一方未分解出任何可信集合，或两套数据交集 SNP 过少，应标记为“在多信号模型下无法评估”，绝不可直接视为无共定位。
# rownames(R_gwas) <- colnames(R_gwas) <- gwas$SNP
# rownames(R_eqtl) <- colnames(R_eqtl) <- eqtl$SNP
# D1 <- list(snp=gwas$SNP, beta=gwas$BETA, varbeta=gwas$SE^2, N=median(gwas$N), type="quant", sdY=1, LD=R_gwas)
# D2 <- list(snp=eqtl$SNP, beta=eqtl$BETA, varbeta=eqtl$SE^2, N=median(eqtl$N), type="quant", sdY=1, LD=R_eqtl)
# S1 <- runsusie(D1, L = 10); S2 <- runsusie(D2, L = 10)
# res_susie <- coloc.susie(S1, S2)
```

```bash
# --- 模块 B：SMR + HEIDI 规范命令 ---
# 1. 输入要求：
#    -gwas-summary: 8 列 .ma 格式（同第 04 篇 COJO：SNP A1 A2 freq b se p N）
#    -beqtl-summary: SMR 二进制 BESD 文件前缀（含 .besd/.esi/.epi），已与 GWAS 统一参考等位方向
#    -bfile: 与参考人群一致的 LD 面板（用于 HEIDI 估计标记间相关结构）
smr --bfile results/ref_ld_matched \
  --gwas-summary results/gwas_for_cojo.ma \
  --beqtl-summary qtl_data/liver_cis_eqtl \
  --peqtl-smr 5e-8 \
  --heidi-min-m 3 --heidi-max-m 20 \
  --thread-num 8 \
  --out results/smr_liver_trait

# 解读规则：
# 1. 检查 p_SMR 通过多重检验校正（分母为实际纳入检验的探针或基因-组织对总数，如 0.05 / N_tested_probes）；
#    同时区分“未过 --peqtl-smr 而根本未进结果表”与“已算 p_SMR 但因邻近标记不足而 p_HEIDI 为 NA（HEIDI 未评估）”，严禁把 NA 补写为 1；
# 2. p_HEIDI 较小（如 < 0.01 或 < 0.05）拒绝共享假说（提示多基因或连锁假象），p_HEIDI 较大仅代表与共享兼容；
# 3. 多组织研究（如 GTEx 同批供体取自多个相关组织）存在供体共享与表达相关，绝不可把多组织的显著结果简单当成多次独立实验重复！
```

当 `coloc` 与 `SMR` 给出了一份高置信候选项名单后，最后一块实战拼图是如何规范化地完成**全基因组基因注释映射（0-based vs 1-based、TSS vs 基因体、多对多不重数）**、**考虑基因长度/LD 的通路富集（`MAGMA`）**，以及**全基因组层面的 `LDSC` 遗传力/遗传相关与多基因风险评分 `PRS`**——这将在本专题最后一篇《06. 候选靶基因映射、基因集富集、LDSC 与多基因风险评分》完整收官。

---

## 5. 配套关键词与参考文献

### 本篇关联关键词卡片
* **分子整合与共定位（本篇新增）**：[分子 QTL 与组织细胞混杂](../关键词库/GWAS与Post-GWAS/分子QTL与组织细胞混杂.md) · [共定位 coloc H0 至 H4 与多信号模型](../关键词库/GWAS与Post-GWAS/共定位coloc_H0至H4与多信号模型.md) · [SMR、HEIDI 与 TWAS 统计边界](../关键词库/GWAS与Post-GWAS/SMR_HEIDI与TWAS统计边界.md)
* **前序与衔接**：[精细定位 PIP 与可信集合 CS](../关键词库/GWAS与Post-GWAS/精细定位PIP与可信集合CS.md) · [SuSiE 模型与 LD 匹配诊断](../关键词库/GWAS与Post-GWAS/SuSiE模型与LD匹配诊断.md)

### 参考文献
1. **The GTEx Consortium (2020).** *The GTEx Consortium atlas of genetic regulatory effects across human tissues.* Science 369(6509):1318–1330. DOI: [10.1126/science.aaz1776](https://doi.org/10.1126/science.aaz1776)
2. **Giambartolomei C, Vukcevic D, Schadt EE, et al. (2014).** *Bayesian test for colocalisation between pairs of genetic association studies using summary statistics (coloc).* PLOS Genetics 10(5):e1004383. DOI: [10.1371/journal.pgen.1004383](https://doi.org/10.1371/journal.pgen.1004383)
3. **Wallace C (2021).** *A more accurate method for colocalisation analysis allowing for multiple causal variants (coloc.susie).* PLOS Genetics 17(9):e1009440. DOI: [10.1371/journal.pgen.1009440](https://doi.org/10.1371/journal.pgen.1009440)
4. **Zhu Z, Zhang F, Hu H, et al. (2016).** *Integration of summary data from GWAS and eQTL studies predicts complex trait gene targets (SMR & HEIDI).* Nature Genetics 48(5):481–487. DOI: [10.1038/ng.3538](https://doi.org/10.1038/ng.3538)
5. **Gusev A, Ko A, Shi H, et al. (2016).** *Integrative approaches for large-scale transcriptome-wide association studies (TWAS).* Nature Genetics 48(3):245–252. DOI: [10.1038/ng.3506](https://doi.org/10.1038/ng.3506)
6. **官方工具与规范**：[coloc R Package Docs](https://chr1swallace.github.io/coloc/) · [SMR Software Manual](https://yanglab.westlake.edu.cn/software/smr/) · [FUSION TWAS Docs](http://gusevlab.org/projects/fusion/)
