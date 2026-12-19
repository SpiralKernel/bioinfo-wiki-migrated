---
title: "03. GBLUP 与 RR-BLUP 等价性：基因组关系矩阵构建与调校"
topic: "05-基因组预测与数量遗传"
order: 3
depth: "原理与实战工作流（含完整手算推导）"
prerequisites: ["02. 系谱 BLUP、Henderson 混合模型方程与 EBV 准确率", "亲缘关系 IBS、IBD 与 GRM"]
updated: "2026-12-16"
---

# 03. `GBLUP` 与 `RR-BLUP` 等价性：基因组关系矩阵构建与调校

> **本篇定位**：系谱 `PBLUP` 最大的遗憾，是把同一对父母产下的 10 只同胞胚胎看作血缘完全相同的 `0.50` 复印件，哪怕其中一只抽中了所有好基因配子，没测表型前也分不出来。**基因组选择（GS）**拿高密度 SNP 直接读出真实共享到的“孟德尔抽样”片段——而实现这一跨越的两大主流路线（按个体关系建模的 `GBLUP` vs 按标记回归建模的 `RR-BLUP`），其实只是同一线性高斯模型的**对偶双面**。
> **读完你将能**：① 从 VanRaden Method 1 与 Method 2 亲手构建基因组关系矩阵 $\mathbf{G}$，理解为何不同频率中心化基线会让关系值变负；② 从线性代数直接证明 **$\mathbf{GBLUP} \equiv \mathbf{RR\text{-}BLUP}$** 并手算 2 个体 2 标记算例（$\mathbf{G}$ 与标记惩罚 $\lambda_a = s\lambda_G = 0.875$ 精准给出一致育种值 `±20/27 ≈ ±0.7407`）；③ 解决实操中最大的两个工程地雷：**候选个体切勿独立重中心化**与 **非正定（奇异）$\mathbf{G}$ 矩阵混合调校**。

---

## 引言：为什么全同胞的系谱关系是精确 `0.5`，但 `GRM` 里却在 `0.38` 到 `0.64` 间剧烈跳动？

减数分裂交叉互换是随机的。理论上全同胞兄弟姐妹平均共享一半祖先染色体片段（$A_{ij} = 0.50$），但实际有的同胞恰巧继承了同一套主要染色单体，全基因组真实共享高达 `0.62`；而另一对则分别抽到祖辈完全不同的分段，真实共享仅 `0.39`（真实标准差约为 `0.03–0.05`，取决于染色体长度与重组图距）。

* 系谱 $\mathbf{A}$ 只看平均期望，永远分不出刚出壳的两只公雏鸡；
* **基因组关系矩阵（$\mathbf{G}$, VanRaden, 2008）** 用全基因组 SNP 基因型实测出每个个体的真实“实现关系（Realized Relationship）”及真实纯合度偏离，从而让无表型候选公畜在出生当天就能拿到**涵盖孟德尔抽样项的 GEBV**！

---

## 1. VanRaden 基因组关系矩阵 $\mathbf{G}$：Method 1 vs Method 2

设 $n$ 个个体在 $m$ 个 SNP 位点上的效应等位基因剂量矩阵为 $\mathbf{M}$（取值 `0, 1, 2`），$p_j$ 为指定**基准群体（Base Population）**的该等位基因频率（详参 [VanRaden 基因组关系矩阵 GRM](../关键词库/基因组预测与数量遗传/VanRaden基因组关系矩阵GRM.md)）。先减去群体均值 $2p_j$ 得中心化矩阵 $\mathbf{Z}$：

$$
Z_{ij} = M_{ij} - 2p_j.
$$

### 1.1 VanRaden Method 1（总期望杂合度统一缩放，应用最广）

$$
\mathbf{G}_1 = \frac{\mathbf{Z}\mathbf{Z}^\top}{s}, \qquad s = \sum_{j=1}^m 2p_j(1-p_j).
$$

* **直观尺度含义**：在一个处于 HWE 且无关的基准群体里，$\mathrm{E}[Z_{ij}^2] = 2p_j(1-p_j)$，于是对 $\sum_j Z_{ij}^2$ 除以 $s$ 后，无关个体对角期望均值精确等于 **`1.0`**、无亲缘个体非对角期望均值等于 **`0.0`**——在基准和尺度上与经典系谱 $\mathbf{A}$ 对齐（注：某对个体 $\mathbf{G}_{ij} < 0$ 完全正常，仅表示他俩相对所选参考频率偏离呈负相关，并非“负血缘”！）。

### 1.2 VanRaden Method 2（按位点分别标准化，等效假设“每个 SNP 贡献等方差”）

$$
\mathbf{G}_2 = \frac{1}{m}\mathbf{Z}\mathbf{D}\mathbf{Z}^\top, \qquad D_{jj} = \frac{1}{2p_j(1-p_j)}.
$$

* **隐藏代价与风险**：Method 2 先把每个位点除以自身标准差 $\sqrt{2p_j(1-p_j)}$ 再加总。这隐含着“频率极低（$p=0.01$）的稀有位点单个等位效应量比常见位点大好多倍，才使得所有 SNP 解释相等遗传方差”的假定——**如果低频基因型里混入少量测序/分型误差，Method 2 会把噪点方差猛烈放大**！因此在常规动植物 GS 中，**Method 1 才是默认基准**。

![VanRaden Method 1 与 Method 2 等位基因频率权重与低频噪点放大对比](assets/05-03-vanraden-method1-vs-method2.svg)

---

## 2. 代数证明与手算校验：为什么 `GBLUP ≡ RR-BLUP`？

表面看，**`GBLUP`** 像个只有 $n$ 个体随机效应的线性混合模型，而 **`RR-BLUP`**（Ridge Regression BLUP）是把全部 $m$ 个 SNP 效应都当随机效应一起回归（详参 [GBLUP 与 RR-BLUP 代数等价](../关键词库/基因组预测与数量遗传/GBLUP与RR-BLUP代数等价.md)）：

$$
\text{GBLUP: } \mathbf{y} = \mathbf{X}\mathbf{b} + \mathbf{u} + \mathbf{e}, \quad \mathrm{Var}(\mathbf{u}) = \mathbf{G}\sigma_u^2, \quad \mathrm{Var}(\mathbf{e}) = \mathbf{I}\sigma_e^2;
$$
$$
\text{RR-BLUP: } \mathbf{y} = \mathbf{X}\mathbf{b} + \mathbf{Z}\mathbf{a} + \mathbf{e}, \quad \mathrm{Var}(\mathbf{a}) = \mathbf{I}\sigma_a^2, \quad \mathrm{Var}(\mathbf{e}) = \mathbf{I}\sigma_e^2.
$$

**核心等价链条**：令遗传育种值向量精确等于标记效应之和 $\mathbf{u} = \mathbf{Z}\mathbf{a}$，则：

$$
\mathrm{Var}(\mathbf{u}) = \mathrm{Var}(\mathbf{Z}\mathbf{a}) = \mathbf{Z}\mathbf{Z}^\top \sigma_a^2 \stackrel{\text{令其等于 } \mathbf{G}\sigma_u^2}{=} \frac{\mathbf{Z}\mathbf{Z}^\top}{s}\sigma_u^2 \quad \Longleftrightarrow \quad \mathbf{\sigma_a^2 = \frac{\sigma_u^2}{s}}.
$$

即：**`RR-BLUP` 假定所有 SNP 效应独立同方差 $\sigma_a^2 = \sigma_u^2 / s$**，相应的正则惩罚参数满足精确倍率转化关系：

$$
\lambda_G = \frac{\sigma_e^2}{\sigma_u^2}, \qquad \lambda_a = \frac{\sigma_e^2}{\sigma_a^2} = s\,\lambda_G.
$$

用 Woodbury 矩阵恒等式即可证明：**只要使用完全相同的中心化 $p_j$、固定效应 $\mathbf{X}$ 及匹配的 $(\lambda_G, \lambda_a = s\lambda_G)$**：
1. 标记方程解 $\hat{\mathbf{a}} = (\mathbf{Z}_t^\top \mathbf{Z}_t + \lambda_a \mathbf{I})^{-1}\mathbf{Z}_t^\top (\mathbf{y} - \mathbf{X}\hat{\mathbf{b}})$ 对候选个体给出的 $\mathbf{Z}_* \hat{\mathbf{a}}$，与
2. 个体关系方程 $\hat{\mathbf{u}}_* = \mathbf{G}_{*, t}(\mathbf{G}_{t,t} + \lambda_G \mathbf{I})^{-1}(\mathbf{y} - \mathbf{X}\hat{\mathbf{b}})$ 算出来的 $\hat{\mathbf{u}}_*$，**在数学上完全相等（机器双精度数值容差 $< 10^{-12}$ 级一致）**！
3. **计算规模选择律**：当 $m \gg n$（如 2,000 头牛 $\times$ 500,000 测序 SNP）时，跑 $n\times n$ 个体空间的 `GBLUP` 比跑 $m\times m$ 的 `RR-BLUP` 快上百万倍；当 $n \gg m$（如 100,000 群体仅用 3,000 液相低密度芯片），按标记侧 $m\times m$ `RR-BLUP` 求解反而更轻快！

### 2.1 2 个体 × 2 标记手算精确校验：`±20/27 ≈ ±0.7407`

设仅 2 名个体（$M_1 = (0, 0)$，$M_2 = (2, 1)$），基准频率 $p = (0.50,\; 0.25)$，已知截距 $b = 0$，观测表型 $\mathbf{y} = (-1,\; +1)^\top$，方差比 $\lambda_G = 1$：
1. **中心化与尺度 $s$**：$Z_1 = (-1, -0.5),\; Z_2 = (+1, +0.5)$，$s = 2(0.5)(0.5) + 2(0.25)(0.75) = 0.50 + 0.375 = \mathbf{0.875}$（$7/8$）；
2. **`GBLUP` 路径**：$\mathbf{G} = \frac{1}{0.875}\begin{bmatrix} 1.25 & -1.25 \\ -1.25 & 1.25 \end{bmatrix} = \begin{bmatrix} 10/7 & -10/7 \\ -10/7 & 10/7 \end{bmatrix}$；代入 $\hat{\mathbf{u}} = \mathbf{G}(\mathbf{G} + \mathbf{I})^{-1}\mathbf{y}$ 解得：
   $$\hat{\mathbf{u}}_{\text{GBLUP}} = \bigl(\mathbf{-20/27,\; +20/27}\bigr)^\top \approx \mathbf{(\mathbf{-0.740741,\; +0.740741})}^\top;$$
3. **`RR-BLUP` 路径**：令惩罚 $\lambda_a = s\lambda_G = 0.875$，求解 $(\mathbf{Z}^\top\mathbf{Z} + 0.875\mathbf{I})\hat{\mathbf{a}} = \mathbf{Z}^\top\mathbf{y}$ 得标记效应 $\hat{\mathbf{a}} = (16/27,\; 8/27)^\top$；回代 $\mathbf{Z}\hat{\mathbf{a}}$ 得：
   $$\hat{u}_1 = -1\cdot\tfrac{16}{27} - 0.5\cdot\tfrac{8}{27} = \mathbf{-\tfrac{20}{27}}, \qquad \hat{u}_2 = +1\cdot\tfrac{16}{27} + 0.5\cdot\tfrac{8}{27} = \mathbf{+\tfrac{20}{27}}!$$
两者连分母 `27` 都丝毫不差。

![VanRaden GRM 构造与 GBLUP≡RR-BLUP 对偶等价及 20/27 手算验证](assets/05-03-gblup-rrblup-equivalence.svg)

---

## 3. 工程实操三大高频地雷：基准平移、奇异矩阵 $\mathbf{G}$ 与 `rrBLUP` 接口差异

1. **地雷一：把候选检验集自己中心化后再算 $\mathbf{G}_{*, t}$！**
   若拿训练集样本均值 $2p_{\text{train}}$ 中心化训练样本，却反手拿候选群体自身均值 $2p_{\text{cand}}$ 中心化候选基因型——相当于把两条完全不同起跑线的向量拼进同一个矩阵点积，不仅破坏遗传基准、直接失真交叉关系，还会在候选群体均值为选育后代（偏高）时造成致命预测偏差！**铁律：必须仅从训练集或明确指定的参考群提取 $p_j$ 与多态掩码 `keep`，再原封不动平移到候选测试集！**
2. **地雷二：$\mathbf{G}$ 矩阵不可逆（奇异 / 非正定）导致 MME 报错崩溃！**
   只要用样本自身基因型列均值中心化（即列向量满足 $\mathbf{1}_n^\top \mathbf{Z} = \mathbf{0}^\top$ 或 $\mathbf{Z}^\top \mathbf{1}_n = \mathbf{0}$，从而 $\mathbf{G}\mathbf{1}_n = \mathbf{0}$），精确 Gram 矩阵 $\mathbf{G} = \mathbf{Z}\mathbf{Z}^\top / s$ 呈半正定且**至少有 1 个精确零特征值（降秩奇异）**；当存在克隆、近交极高或 $n > m$ 时还会产生大片零特征值与浮点舍入带来的微小负特征值毛刺！标准工业修复是**混合加权满秩矩阵**：
   $$\mathbf{G}^* = (1 - \beta)\mathbf{G} + \beta\mathbf{A}_{22} \quad (\text{常见 } \beta = 0.01\text{–}0.05) \qquad \text{或无系谱时 } \mathbf{G}^* = \mathbf{G} + \epsilon\mathbf{I}\; (\epsilon = 10^{-4}\text{–}10^{-2}).$$
   注意添加微小对角或混合 $\mathbf{A}_{22}$ 等价于微调小残余多基因方差，不同 $\beta$ 下仍须留意 `ssGBLUP` 与方差尺度一致性！
3. **地雷三：不同软件默认编码与 `lambda` 参数含义陷阱**：
   * `rrBLUP::A.mat(X)` 要求矩阵编码为 **`-1 / 0 / 1`**（对应 `0/1/2` 减 1：`M - 1`！），若直接把 `0/1/2` 丢给 `A.mat()` 会把纯合参考 `0` 当杂合中心、错乱算出整张关系矩阵！并且 `A.mat()` 默认按传入矩阵全行均值估计频率并用均值插补缺失（不同于训练限定 $p_j$！）；
   * 在 `mixed.solve(y, Z=Z, method="REML")` 直接解算标记效应时，返回的是 $\hat{\mathbf{a}}$ (`$u`)，其默认缩放尺度与直接传 `K=G` 并不自动相同，切勿只看名字都有 `lambda` 就跨包硬抄超参数数值！

![VanRaden GRM 基准平移漏洞、奇异零特征值与 A.mat 编码陷阱](assets/05-03-grm-centering-and-bend.svg)

---

## 4. 实战工作流模板：从训练集限定 `VanRaden GRM` 到 `rrBLUP` 等价交叉验证

```r
# --- 模块 A：严格按训练子集计算中心与缩放因子 s，秒验 GBLUP ≡ RR-BLUP 等价（无外部依赖） ---
# 假设 M 为 n x m (0/1/2 整数剂量矩阵，无缺失；行名=个体ID)，dat 含 ID 与 trait（候选个体 trait = NA）
stopifnot(identical(rownames(M), as.character(dat$ID)), all(M %in% c(0, 1, 2)))

train_idx <- which(!is.na(dat$trait))
cand_idx  <- which(is.na(dat$trait))

# 1. 仅在训练集上估计等位频率 p_train 与过滤无多态位点（严防候选集基因型/表型泄漏进基准！）
M_tr <- M[train_idx, , drop = FALSE]
p_tr <- colMeans(M_tr) / 2
keep <- (p_tr > 0) & (p_tr < 1) & (apply(M_tr, 2, var) > 0)
stopifnot(any(keep))
p_tr <- p_tr[keep]
s_tr <- sum(2 * p_tr * (1 - p_tr))
stopifnot(s_tr > 0)

# 2. 用训练集中心 2*p_tr 统一中心化全体（训练集 + 候选集），构建原始 VanRaden GRM 与生产平滑矩阵 G_pd
Z_all  <- sweep(M[, keep, drop = FALSE], 2, 2 * p_tr, "-")
Z_tr   <- Z_all[train_idx, , drop = FALSE]
Z_cand <- Z_all[cand_idx, , drop = FALSE]
G_tr   <- tcrossprod(Z_tr) / s_tr
G_ct   <- tcrossprod(Z_cand, Z_tr) / s_tr
G_all  <- tcrossprod(Z_all) / s_tr
G_pd   <- 0.99 * G_all + 0.01 * diag(nrow(G_all)) # 仅用于后续独立求逆的 MME 生产稳定化
dimnames(G_pd) <- list(dat$ID, dat$ID)

# 3. 严格对等验证 GBLUP ≡ RR-BLUP（必须采用完全相同的原始核 Z_tr/G_tr、固定效应与惩罚比 lambda_a = s_tr * lambda_G！）
library(rrBLUP)

y_tr <- dat$trait[train_idx]
# 路径一：标记空间 RR-BLUP 经 REML 估得方差比 lam_G 与标记效应
fit_rr <- mixed.solve(y = y_tr, Z = Z_tr, method = "REML")
lam_G  <- (fit_rr$Ve / fit_rr$Vu) / s_tr          # 注意：mixed.solve(Z=...) 的 Vu 即 sigma_a^2 = sigma_u^2 / s_tr
gebv_rr_cand <- as.numeric(Z_cand %*% fit_rr$u)

# 路径二：个体空间 GBLUP 使用完全未混入 I 的同一原始半正定核 G_tr，及相同固定截距 beta 对应的 G 空间方程
fit_g  <- mixed.solve(y = y_tr, K = G_tr, method = "REML")
# 或按相同正则惩罚 lambda_G 直接校验对偶等式：G_ct %*% (G_tr + lam_G * I)^-1 %*% (y_tr - beta)
gebv_g_direct <- as.numeric(G_ct %*% solve(G_tr + lam_G * diag(length(y_tr)), y_tr - as.numeric(fit_rr$beta)))
stopifnot(isTRUE(all.equal(gebv_g_direct, gebv_rr_cand, tolerance = 1e-10)))

# 注：下游真正部署求逆版 GBLUP（如 kin.blup(..., K = G_pd)）才切入 0.99*G + 0.01*I 保障正定性！
```

```r
# --- 模块 B：2 个体 × 2 标记等价自检（本地无任何包即可验证） ---
Z_toy <- matrix(c(-1, 1, -0.5, 0.5), nrow = 2)
s_toy <- 0.875
G_toy <- tcrossprod(Z_toy) / s_toy
y_toy <- c(-1, 1); lam_G <- 1
u_gblup <- as.numeric(G_toy %*% solve(G_toy + lam_G * diag(2), y_toy))
a_rr    <- solve(crossprod(Z_toy) + (s_toy * lam_G) * diag(2), crossprod(Z_toy, y_toy))
u_rr    <- as.numeric(Z_toy %*% a_rr)
print(cbind(u_gblup = u_gblup, u_rr = u_rr)) # 两列完全相同，精确等于 +-20/27 (±0.7407407)
```

看清 `GBLUP` 后，育种场每天都在面对一个最现实的“半残缺困局”：**祖父、母亲和大量早期公畜只记录了表型、根本没有血样也没打芯片；只有最新这两代年轻公鸡和精英母鸡花钱做了高通量测序或芯片——如果直接把所有未分型祖先扔掉只跑 `GBLUP`，不仅白白丢掉大半历史表型信息，更会因为“只拿挑出来测序的精英算关系”产生严重的选择偏倚！** 如何把系谱 $\mathbf{A}$ 和基因组 $\mathbf{G}$ 无缝焊接成同一张统一关系网 $\mathbf{H}$？这就是下一篇 [04. 单步法 ssGBLUP：未测序个体与系谱–基因组 $\mathbf{H}$ 融合](04-单步法ssGBLUP与H矩阵融合.md) 要解决的工业核心算法。

---

## 5. 配套关键词与参考文献

### 本篇关联关键词卡片
* **GBLUP 与关系矩阵（本篇新增）**：[VanRaden 基因组关系矩阵 GRM](../关键词库/基因组预测与数量遗传/VanRaden基因组关系矩阵GRM.md) · [GBLUP 与 RR-BLUP 代数等价](../关键词库/基因组预测与数量遗传/GBLUP与RR-BLUP代数等价.md) · [基因组关系矩阵正定性与基准调校](../关键词库/基因组预测与数量遗传/基因组关系矩阵正定性与基准调校.md)
* **前序与衔接**：[混合模型方程 MME 与 BLUP 收缩](../关键词库/基因组预测与数量遗传/混合模型方程MME与BLUP收缩.md) · [亲缘关系 IBS、IBD 与 GRM](../关键词库/群体遗传与选择/亲缘关系IBS_IBD与GRM.md)

### 参考文献
1. **VanRaden PM (2008).** *Efficient methods to compute genomic predictions.* Journal of Dairy Science 91(11):4414–4423. DOI: [10.3168/jds.2007-0980](https://doi.org/10.3168/jds.2007-0980)
2. **Habier D, Fernando RL, Dekkers JCM (2007).** *The impact of genetic relationship information on genome-assisted breeding values.* Genetics 177(4):2389–2397. DOI: [10.1534/genetics.107.081190](https://doi.org/10.1534/genetics.107.081190)
3. **Endelman JB (2011).** *Ridge regression and other kernels for genomic selection with R package rrBLUP.* The Plant Genome 4(3):250–255. DOI: [10.3835/plantgenome2011.08.0024](https://doi.org/10.3835/plantgenome2011.08.0024)
4. **官方工具与规范**：[rrBLUP CRAN Manual (`kin.blup` / `A.mat`)](https://cran.r-project.org/web/packages/rrBLUP/rrBLUP.pdf)
