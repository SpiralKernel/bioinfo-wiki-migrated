---
title: "02. 系谱 BLUP、Henderson 混合模型方程与 EBV 准确率"
topic: "05-基因组预测与数量遗传"
order: 2
depth: "原理与实战工作流（含完整手算推导）"
prerequisites: ["01. 数量遗传基石：育种值分解、方差组分与遗传力"]
updated: "2026-12-16"
---

# 02. 系谱 `BLUP`、Henderson 混合模型方程与 `EBV` 准确率

> **本篇定位**：没有测基因芯片以前，人类依靠“系谱关系矩阵 $\mathbf{A}$ + 表型记录”创造了持续半个多世纪的畜禽育种奇迹——这一切的心脏就是 Charles Roy Henderson 推导的**混合模型方程（MME）**与惊人的**稀疏 $\mathbf{A}^{-1}$ 直接构建法则**。本篇帮你打通从系谱递推近交、MME 同步求解 `BLUE/BLUP`，到用预测误差方差 `PEV` 精准评估可靠度 `REL` 的完整链条。
> **读完你将能**：① 手算 4 个体回交系谱（`1,2 -> 3`, `1×3 -> 4`）的关系矩阵 $\mathbf{A}$ 与子代近交 $F_4 = 0.25$（对角 $A_{44}=1.25$），用 Henderson 规则秒写出稀疏 $\mathbf{A}^{-1}$；② 完整解算 4 个体 MME 实例（$h^2=0.25, \lambda=3$），亲眼验证无表型近交后代 `4` 如何自动继承双亲均值 `EBV = +0.425`；③ 掌握含近交校正项 $(1+F_i)$ 的准确度与可靠度式 $\mathrm{REL}_i = 1 - \frac{\mathrm{PEV}_i}{(1+F_i)\sigma_a^2}$（`0.035`），避开遗漏 $(1+F_i)$ 算出负数可靠度及“跨遗传基准乱比绝对 EBV”陷阱。

---

## 引言：一头产奶量为 0 的种公牛、一只不下蛋的公鸡，怎么算出产奶/产蛋育种值？

在实际育种里，**最核心的高选择强度选育对象（公牛、公猪、公鸡）往往本人根本不表达产奶、产仔或产蛋性状**！如果仅靠简单统计回归，公鸡在这个性状列上全是缺失 `NA`，压根无从估起；而如果粗暴“把母亲和姐姐的表型直接拿来算平均数”，又彻底忽略了不同农场年份的饲养水平差异（固定效应）、个体间远近不同的近交与亲缘共享，以及记录少时本应做出的向零收缩！

Henderson（1950/1976）通过把系谱加性协方差 $\mathbf{A}\sigma_a^2$ 塞进线性混合模型方程里，一次性优雅地同时完成了三件事：**同步剥离固定环境效应（`BLUE`）、借助任意亲缘网络双向传播信息（`BLUP`），并在计算中绕开了百万级大矩阵直接求逆！**

---

## 1. 系谱加性关系矩阵 $\mathbf{A}$、近交系数与 Henderson 稀疏 $\mathbf{A}^{-1}$

### 1.1 表格法递推 $\mathbf{A}$ 阵与 4 个体回交算例

将系谱按**长辈永远排在晚辈前面**重编号。设个体 $i$ 的父亲为 $s$、母亲为 $d$（详参 [系谱关系矩阵 A 与近交系数](../关键词库/基因组预测与数量遗传/系谱关系矩阵A与近交系数.md)）：

$$
A_{ij} = \frac{A_{sj} + A_{dj}}{2} \quad (j < i), \qquad
A_{ii} = 1 + F_i = 1 + \frac{A_{sd}}{2},
$$

其中个体 $i$ 的**近交系数 $F_i$** 精确等于其父母之间的共祖/亲缘系数（Coancestry, $f_{sd} = \frac{1}{2}A_{sd}$）。

看一个极简却包含近交与回交的 4 个体小家谱：**`1` 与 `2` 为无亲缘基础个体 $\to$ 生子代 `3` $\to$ 父亲 `1` 与女儿 `3` 回交生 `4`**（即 `s=1, d=3`）：
* 个体 `1, 2`：$A_{11}=A_{22}=1,\; A_{12}=0$；
* 个体 `3`（`1×2`）：$A_{31} = \frac{1}{2}(1+0) = 0.5$，$A_{32} = 0.5$，由于父母无亲缘故 $A_{33} = 1 + \frac{1}{2}(0) = \mathbf{1.0}$（$F_3 = 0$）；
* 个体 `4`（`1×3`）：
  * $A_{41} = \frac{1}{2}(A_{11} + A_{31}) = \frac{1}{2}(1 + 0.5) = \mathbf{0.75}$；
  * $A_{42} = \frac{1}{2}(A_{12} + A_{32}) = \frac{1}{2}(0 + 0.5) = \mathbf{0.25}$；
  * $A_{43} = \frac{1}{2}(A_{13} + A_{33}) = \frac{1}{2}(0.5 + 1.0) = \mathbf{0.75}$；
  * 对角线 **$A_{44} = 1 + \frac{1}{2}A_{13} = 1 + \frac{1}{2}(0.5) = \mathbf{1.25}$（故 $F_4 = \mathbf{0.25}$！）**。

### 1.2 为什么百万头猪的系谱不用直接对 $\mathbf{A}$ 求逆？

若系谱有 $100\text{ 万}$ 只个体，$\mathbf{A}$ 是稠密矩阵，存储就需要 `8 TB` 内存、求逆根本不可能！Henderson（1976）发现 $\mathbf{A}$ 可分解为下三角递推式 $\mathbf{A} = \mathbf{T}\mathbf{D}\mathbf{T}^\top$，从而逆矩阵变成 $\mathbf{A}^{-1} = (\mathbf{T}^{-1})^\top \mathbf{D}^{-1} \mathbf{T}^{-1}$——这里 $\mathbf{T}^{-1}$ 每行最多只有 3 个非零元（自己 `+1`，父 `-0.5`，母 `-0.5`），而 $\mathbf{D}$ 对角元正好对应每个个体除去双亲遗传均值后的**孟德尔抽样方差比例 $d_i$**：

$$
d_i =
\begin{cases}
1, & \text{双亲均未知}, \\
\frac{3}{4} - \frac{1}{4}F_p, & \text{仅知单亲 } p, \\
\frac{1}{2} - \frac{1}{4}(F_s + F_d), & \text{双亲 } s, d \text{ 均已知}.
\end{cases}
$$

**只需逐个个体遍历系谱一遍，按下面 6 项增量直接累加进稀疏 $\mathbf{A}^{-1}$ 即可完成全局逆矩阵构建**（令 $w_i = 1/d_i$）：
* `A^{-1}[i, i] += w_i`；
* `A^{-1}[i, s] -= 0.5 * w_i`（对称累加到 `[s, i]`），母本 `d` 同理；
* `A^{-1}[s, s] += 0.25 * w_i`，`A^{-1}[d, d] += 0.25 * w_i`，`A^{-1}[s, d] += 0.25 * w_i`（对称累加到 `[d, s]`）。

验证我们上面的 4 个体回交系谱（`1,2` 无亲 $w=1$；`3` 与 `4` 双亲已知且 $F_1=F_2=F_3=0 \implies d_3=d_4=0.5 \implies w_3=w_4=2$）：逐人做局部增补后即可直接拼出精确逆矩阵 $\mathbf{A}^{-1}$（虽然拥有成百上千后代的种公畜自身所在行非零元仍较多，但每个个体仅局部更新至多 6 项、全局整体高度稀疏，百万系谱也秒级构建完成！）：

$$
\mathbf{A}^{-1} =
\begin{bmatrix}
2.0 & 0.5 & -0.5 & -1.0 \\
0.5 & 1.5 & -1.0 & 0 \\
-0.5 & -1.0 & 2.5 & -1.0 \\
-1.0 & 0 & -1.0 & 2.0
\end{bmatrix}.
$$

![4个体回交系谱递推近交系数 F_4 与孟德尔抽样方差比例 d_i/w_i 分解](assets/05-02-pedigree-inbreeding-vs-mendelian.svg)

---

## 2. Henderson 混合模型方程（`MME`）与 4 个体完整求解

对于标准单性状加性动物模型 $\mathbf{y} = \mathbf{X}\mathbf{b} + \mathbf{Z}\mathbf{u} + \mathbf{e}$（$\mathrm{Var}(\mathbf{u})=\mathbf{A}\sigma_a^2,\; \mathrm{Var}(\mathbf{e})=\mathbf{I}\sigma_e^2$，令方差比 $\lambda = \sigma_e^2 / \sigma_a^2 = (1 - h^2)/h^2$；详参 [混合模型方程 MME 与 BLUP 收缩](../关键词库/基因组预测与数量遗传/混合模型方程MME与BLUP收缩.md)），同时极大化联合广义最小二乘与随机效应先验密度的 Henderson 混合模型方程为：

$$
\begin{bmatrix}
\mathbf{X}^\top \mathbf{X} & \mathbf{X}^\top \mathbf{Z} \\
\mathbf{Z}^\top \mathbf{X} & \mathbf{Z}^\top \mathbf{Z} + \lambda \mathbf{A}^{-1}
\end{bmatrix}
\begin{bmatrix}
\hat{\mathbf{b}} \\ \hat{\mathbf{u}}
\end{bmatrix}
=
\begin{bmatrix}
\mathbf{X}^\top \mathbf{y} \\ \mathbf{Z}^\top \mathbf{y}
\end{bmatrix}.
$$

**亲手跑通回交 4 个体 MME**：沿用上面的 4 个体回交家谱（设 $h^2 = 0.25$，取 $\sigma_a^2 = 1,\; \sigma_e^2 = 3 \implies \lambda = \mathbf{3}$），仅固定一个总均值 $\mu$；只有 `1, 2, 3` 测得了表型 **$y_1 = 10,\; y_2 = 12,\; y_3 = 22$**，而回交子代 **`4` 完全没有测表型（例如未测定公鸡或待选胚胎）**：

1. **左边主系数阵 $\mathbf{LHS}$**（将上面 $\mathbf{A}^{-1}$ 乘以 $\lambda=3$ 再把 `Z^T Z = diag(1, 1, 1, 0)` 加进后三位对角线）：固定均值与三名有记录个体的信息联动求解后，直接得到：
   * 固定效应均值 `BLUE`：**$\hat{\mu} = \mathbf{14.30}$**（注意不是 $(10+12+22)/3 = 14.67$！因为个体 `3` 携带了较高育种值，MME 自动扣除了亲属关联偏移再定总体均值！）；
   * 全部四只个体的 `BLUP` 育种值：
     $$\hat{\mathbf{u}} = \bigl(\mathbf{-0.250,\; +0.250,\; +1.100,\; +0.425}\bigr)^\top.$$
2. **检验无表型个体 `4` 为什么拿到了 `+0.425`？** 查看第 5 行方程（个体 `4` 既无自身表型又无后代记录，故对应行 $\mathbf{Z}^\top\mathbf{Z}$ 与 $\mathbf{Z}^\top\mathbf{y}$ 全为 0 且无后代更新）：$-3\hat{u}_1 - 3\hat{u}_3 + 6\hat{u}_4 = 0 \implies \hat{u}_4 = \frac{1}{2}(\hat{u}_1 + \hat{u}_3) = \frac{1}{2}(-0.25 + 1.10) = \mathbf{+0.425}$！当未测定个体尚无自身和后代信息时，PBLUP 严格给出父母平均育种值（Parent Average, PA）；
3. **顺便看一眼深藏的约束事实**：在只含未知固定总均值 $\mu$ 且祖先均无记录差异的简单情形下（如若单独只取 `1, 2 -> 3` 且 `3` 无表型），必满足 $\mathbf{1}^\top \mathbf{A}^{-1}\hat{\mathbf{u}} = 0$，即所有基础创始者之和 $\hat{u}_1 + \hat{u}_2 = 0$——**所有加性育种值永远是以模型指定的基础群体（Founders = 0）为相对零基准！**

![4个体回交系谱 A/A^-1 与 MME 信息传递算例及 BLUP 收缩图](assets/05-02-pedigree-a-inverse-and-mme.svg)

---

## 3. `PEV`、可靠度 `REL`（含近交项 $1+F_i$）与三大评价误区

拿到育种值预测 $\hat{u}_i$ 后，必须接着问一句：**同样预测为 `EBV = +1.0` 的两只种鸡，一个是“拥有 200 个女儿测产的高可靠度老种公”，另一个是“仅靠父母平均的雏鸡”，怎么区分它们的风险把握？**

将上面整个 $\mathbf{LHS}$ 矩阵求逆（大型数据下可用稀疏高斯消元或蒙特卡洛/近似方法取对角逆元）：设右下角遗传块对应的逆矩阵对角元为 $C^{22}_{ii}$，则第 $i$ 个体的**预测误差方差（PEV）**与**模型可靠度（Reliability, $\mathrm{REL}$）**和**准确度（$r_i$）**精确定义为（详参 [育种值可靠度 REL 与 PEV](../关键词库/基因组预测与数量遗传/育种值可靠度REL与PEV.md)）：

$$
\mathrm{PEV}_i = \mathrm{Var}(u_i - \hat{u}_i) = C^{22}_{ii}\sigma_e^2, \qquad
\mathrm{REL}_i = r_i^2 = 1 - \frac{\mathrm{PEV}_i}{A_{ii}\sigma_a^2} = 1 - \frac{\mathrm{PEV}_i}{(1 + F_i)\sigma_a^2}.
$$

| 个体 | 表型观测 | 对角 $A_{ii} = 1+F_i$ | $\mathrm{PEV}_i$ | **可靠度 $\mathrm{REL}_i$** | 准确度 $r_i = \sqrt{\mathrm{REL}_i}$ | 如果忘乘 $A_{ii}$ 的灾难后果 |
|---|---:|---:|---:|---:|---:|---|
| **`1`（母本父）** | `10` | `1.00` | `0.8750` | **`0.1250`** | `0.3536` | — |
| **`2`（创始母）** | `12` | `1.00` | `0.8750` | **`0.1250`** | `0.3536` | — |
| **`3`（杂交女）** | `22` | `1.00` | `0.9500` | **`0.0500`** | `0.2236` | 在未知固定截距下的可估对比精度略低于同时借了女儿后代信息的父 `1` 与可比基准 `2` |
| **`4`（回交子代）** | **无记录** | **`1.25`** ($F_4=0.25$) | **`1.2063`** | **`0.0350`** | **`0.1871`** | **若分母错漏 `1.25` 直接算 $1 - 1.2063 = -0.2063$ 竟出负数！** |

**生产报告中必须避开的三大坑点**：
1. **模型可靠度 $\mathrm{REL}$ $\ne$ 测试集皮尔逊相关 $\operatorname{cor}(y, \hat{y})$**：$\mathrm{REL}$ 是在假定混合模型与已知方差参数完全正确下的理论误差降幅（尚未计入方差估值误差与系谱记错）；交叉验证报告时须先剥离固定效应得校正表型 $y_{\text{adj}}$ 再计算 $\operatorname{cor}(y_{\text{adj}}, \hat{u}) / h$ 换算近似准确度，且以验证集残差与预测值近似独立为前提！
2. **性限性状与非零公畜 EBV**：雄性个体即使自己永不产蛋，依然通过母亲、全同胞姐妹与女儿的表型在 $\mathbf{Z}^\top\mathbf{y}$ 与 $\mathbf{A}^{-1}$ 中获得非零育种值及高可靠度（通过多路径育种进展公式 $R = \frac{i_m r_m + i_f r_f}{L_m + L_f}\sigma_A$ 主导群体选育进度！）；
3. **绝对禁止直接拿两批次独立评估跑出来的原始 EBV 跨代/跨场硬比数值**：只要核心群参考世代更替或补充了新表型记录，相对基准整体都会平移。

![MME 模型可靠度 REL、近交项 1+Fi 校正及性限性状信息流](assets/05-02-mme-reliability-pev-and-sexlimited.svg)

---

## 4. 实战工作流模板：`A` 矩阵构建、`BLUPF90+` 系谱参数与 `PEV` 提取

```r
# --- 模块 A：R 语言直接检验 4 个体回交系谱 A / A^-1 / Henderson MME 与 REL 校验（秒运行复现上表） ---
# 依赖包仅基础 R（不依靠外部商业软件也可秒验矩阵代数！）
ped <- data.frame(id = 1:4, sire = c(0, 0, 1, 1), dam = c(0, 0, 2, 3)) # 1,2 创始 -> 3=1x2 -> 4=1x3

make_A_and_inv <- function(ped) {
  n <- nrow(ped)
  A <- matrix(0, n, n); Ainv <- matrix(0, n, n)
  F_vec <- numeric(n)
  for (i in seq_len(n)) {
    s <- ped$sire[i]; d <- ped$dam[i]
    for (j in seq_len(i - 1)) {
      val <- 0.5 * ((if (s > 0) A[s, j] else 0) + (if (d > 0) A[d, j] else 0))
      A[i, j] <- A[j, i] <- val
    }
    F_vec[i] <- if (s > 0 && d > 0) 0.5 * A[s, d] else 0
    A[i, i] <- 1 + F_vec[i]
    # Henderson sparse Ainv 累加规则
    di <- if (s > 0 && d > 0) 0.5 - 0.25 * (F_vec[s] + F_vec[d]) else if (s > 0 || d > 0) 0.75 - 0.25 * F_vec[max(s, d)] else 1
    wi <- 1 / di
    Ainv[i, i] <- Ainv[i, i] + wi
    if (s > 0) { Ainv[i, s] <- Ainv[i, s] - 0.5 * wi; Ainv[s, i] <- Ainv[s, i] - 0.5 * wi; Ainv[s, s] <- Ainv[s, s] + 0.25 * wi }
    if (d > 0) { Ainv[i, d] <- Ainv[i, d] - 0.5 * wi; Ainv[d, i] <- Ainv[d, i] - 0.5 * wi; Ainv[d, d] <- Ainv[d, d] + 0.25 * wi }
    if (s > 0 && d > 0) { Ainv[s, d] <- Ainv[s, d] + 0.25 * wi; Ainv[d, s] <- Ainv[d, s] + 0.25 * wi }
  }
  list(A = A, Ainv = Ainv, F = F_vec)
}

res <- make_A_and_inv(ped)
# 构建 MME (sigma_a2=1, sigma_e2=3 => lambda=3, 观测 y1=10, y2=12, y3=22, 4 无表型)
X <- matrix(1, 3, 1); Z <- diag(1, 4)[1:3, ]; y <- c(10, 12, 22); lam <- 3
LHS <- rbind(cbind(crossprod(X), crossprod(X, Z)),
             cbind(crossprod(Z, X), crossprod(Z) + lam * res$Ainv))
RHS <- c(crossprod(X, y), crossprod(Z, y))
C <- solve(LHS)
sol <- C %*% RHS
PEV <- diag(C)[-1] * 3
REL <- 1 - PEV / ((1 + res$F) * 1)
print(round(cbind(EBV = sol[-1], PEV = PEV, REL = REL, Acc = sqrt(REL)), 4))
```

```bash
# --- 模块 B：大群体生产级系谱评估规范（RENUMF90 + BLUPF90+ 流程要点） ---
# 1. 千万不可手工给表型和系谱单独重编号再拼接！全部交给 renumf90 按“关键字与参数分两行”格式统一重编码：
#    示例 renum_ped.par 关键片段：
#    DATAFILE
#    phenotype.txt
#    TRAITS
#    3
#    FIELDS_PASSED TO OUTPUT
#    1
#    WEIGHT(S)
#    
#    RESIDUAL_VARIANCE
#    3.0
#    EFFECT
#    2 cross alpha
#    EFFECT
#    1 cross alpha
#    RANDOM
#    animal
#    FILE
#    pedigree.txt
#    FILE_POS
#    1 2 3 0 0
#    INBREEDING
#    pedigree
#    (CO)VARIANCES
#    1.0
#    OPTION sol se
renumf90 renum_ped.par

# 2. 核查生成的 renf90.par、renf90.inb 与 renadd01.ped 映射后，用 blupf90+ 运行：
#    注意：当前 blupf90+ 默认按 BLUP 给定方差求解（即 OPTION method BLUP）；如需先做方差组分估计须加 OPTION method VCE！
blupf90+ renf90.par

# 3. 从 solutions 提取加性效应解答（solution）与标准误（se -> PEV = se^2），
#    并以 renaddXX.ped 第 10 列（原始 ID）对齐连接 renf90.inb 中的近交系数 F_i，计算 REL = 1 - se^2 / ((1 + F_i) * sigma_a2)！
```

传统系谱 BLUP 有一个天然的天花板：**在双亲非近交且彼此无亲缘的常规群体中，同一对父母生下来的 10 个全同胞兄弟姐妹在自己还没有测表型或后代以前，系谱期望关系一律为 `0.5`，导致全同胞的 EBV 全都卡在同一个父母平均 PA 上、无法分辨谁抽中了更优秀的孟德尔重组抽样配子！** 怎么用全基因组高密度 SNP 直接看到每个个体的真实基因型共享、彻底解开同胞孟德尔抽样黑箱？这就是下一篇 [03. GBLUP 与 RR-BLUP 等价性：基因组关系矩阵构建与调校](03-GBLUP与RR-BLUP等价性及GRM构建.md) 的核心突破。

---

## 5. 配套关键词与参考文献

### 本篇关联关键词卡片
* **系谱评估与方程（本篇新增）**：[系谱关系矩阵 A 与近交系数](../关键词库/基因组预测与数量遗传/系谱关系矩阵A与近交系数.md) · [混合模型方程 MME 与 BLUP 收缩](../关键词库/基因组预测与数量遗传/混合模型方程MME与BLUP收缩.md) · [育种值可靠度 REL 与 PEV](../关键词库/基因组预测与数量遗传/育种值可靠度REL与PEV.md)
* **前序与衔接**：[育种值与方差分解](../关键词库/基因组预测与数量遗传/育种值与方差分解.md) · [亲缘关系 IBS、IBD 与 GRM](../关键词库/群体遗传与选择/亲缘关系IBS_IBD与GRM.md) · [连续纯合片段 ROH 与 FROH](../关键词库/群体遗传与选择/连续纯合片段ROH与FROH.md)

### 参考文献
1. **Henderson CR (1975).** *Best linear unbiased estimation and prediction under a selection model.* Biometrics 31(2):423–447. DOI: [10.2307/2529430](https://doi.org/10.2307/2529430)
2. **Henderson CR (1976).** *A simple method for computing the inverse of a numerator relationship matrix used in prediction of breeding values.* Biometrics 32(1):69–83. DOI: [10.2307/2529339](https://doi.org/10.2307/2529339)
3. **Mrode RA (2014).** *Linear Models for the Prediction of Animal Breeding Values* (3rd ed.). CABI Publishing.
4. **Misztal I, Tsuruta S, Lourenco D, et al.** *Manual for BLUPF90 Family of Programs.* University of Georgia. [BLUPF90+ Documentation](https://nce.ads.uga.edu/wiki/doku.php?id=readme.blupf90plus)
