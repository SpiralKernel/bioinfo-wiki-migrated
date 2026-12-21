---
title: "06. 多性状评估、G×E 交互、育种验证与最优贡献选择（OCS）"
topic: "05-基因组预测与数量遗传"
order: 6
depth: "原理与实战工作流（含完整手算推导）"
prerequisites: ["02. 系谱 BLUP、Henderson 混合模型方程与 EBV 准确率", "03. GBLUP 与 RR-BLUP 等价性：基因组关系矩阵构建与调校"]
updated: "2026-12-16"
---

# 06. 多性状评估、`G×E` 交互、育种验证与最优贡献选择（`OCS`）

> **本篇定位**：本篇为专题五与全书“育种–基因组预测线”的最终收官篇，打通从单性状数学分值走向商业育种场真实决策的最后四大闭环：**① 多性状模型与选择指数如何借易测性状救难测性状；② 基因型与环境互作 `G×E` 反应规范及纯系–杂交相关 $r_{pc}$；③ 彻底杜绝跨家系/世代/完整 EBV 泄漏的科学验证准则与现代育种金标准 `LR` 校验法；④ 最优贡献选择（`OCS`）如何在遗传进展 $\Delta G$ 与近交增量 $\Delta F$ 间寻找帕累托最优解**。
> **读完你将能**：① 手算 $V_{G1}=4, V_{G2}=9, C_G=3$（$r_G = 0.50$）在负环境协方差 `-2` 下如何产出近乎零表型相关 $r_P \approx 0.088$，掌握多性状指数 $\mathbf{b}=\mathbf{P}^{-1}\mathbf{G}\mathbf{a}$；② 用反应规范（$10-2e$ vs $8-0.5e$ 在 $e=4/3$ 交叉反转）与杂种优势算例（$7/85 \approx 8.24\%$）拆解 `G×E`；③ 亲眼对比 25 个家系 300 个体案例下“随机留出（`0.3712`）vs 整家系留出（`0.0439`）”的悬崖式方差与隐蔽泄漏，掌握 **`LR`（Legarra–Reverter）** 偏差 $\Delta$ 与斜率 $b_{w,p}$ 指标；④ 理解 `OCS` 目标 $\max \mathbf{c}^\top \hat{\mathbf{A}}$ 约束下 $\mathbf{c}^\top \mathbf{K}\mathbf{c} \le C$ 与短/长期近交控制分工。

---

## 引言：把 `GEBV` 排个序直接“前十名全配对”，为什么三代之后育种场就崩溃了？

只看单次表型或单一性状排名的最常见灾难，是在实际育种场里上演的三幕戏：
1. **第一幕（相关拮抗崩溃）**：只按产奶量或日增重选留，没有把繁殖、腿病或饲料效率放进多性状协方差与经济指数里，结果几代后乳牛繁殖率暴跌、肉鸡腿畸形激增；
2. **第二幕（随机交叉验证幻觉）**：在实验室里拿着所有 300 只家系动物用 `5-fold 随机留出` 算出漂亮的 `r = 0.58`，自信交付产线去预测明年的完全独立新家系，实际预测相关跌破 `0.27` 甚至逼近零；
3. **第三幕（只留顶级全同胞近交大爆发）**：高准确度的 `GBLUP` 一眼挑中了某一对明星父母的 8 个全同胞全当核心种猪，3 代之后群体有效大小 $N_e$ 萎缩到不足 20、近交衰退彻底抵消了辛苦赚来的全部遗传进展！

---

## 1. 多性状育种：遗传相关 $r_G$、选择指数与信息借用

### 1.1 遗传相关 vs 表型相关算例：$r_G = 0.50$ 为什么表型看着毫无关系（$r_P = 0.088$）？

回顾并深化我们在专题三与本专题第 01 篇建立的分解式：设 $Y_1 = A_1 + E_1$、$Y_2 = A_2 + E_2$，其遗传与剩余协方差分解给出（详参 [多性状育种与选择指数](../关键词库/基因组预测与数量遗传/多性状育种与选择指数.md)）：

$$
r_G = \frac{C_G}{\sqrt{V_{G1} V_{G2}}}, \qquad
r_P = r_G\sqrt{h_1^2 h_2^2} + r_E\sqrt{(1 - h_1^2)(1 - h_2^2)}.
$$

看一个经典逆直觉实例：设性状 1 与性状 2 的加性遗传方差分别为 $V_{G1} = 4,\; V_{G2} = 9$，遗传协方差 $C_G = 3$ $\implies$ **遗传相关高达 $r_G = 3 / \sqrt{36} = \mathbf{0.50}$**；同时假设两性状的残差方差为 `6` 与 `4`（故 $V_{P1} = 10, V_{P2} = 13$），但环境营养竞争导致残差协方差为 **$-2$** $\implies$ 表型协方差只剩 $C_P = 3 + (-2) = 1$，于是观测表型相关跌为：

$$
r_P = \frac{1}{\sqrt{10 \times 13}} \approx \mathbf{0.088}.
$$

**核心育种意义**：只盯着表型相关性表格（`r_P = 0.088`）会错误以为两性状不相干；相反一旦建入**双性状混合模型**（遗传协方差块 $\boldsymbol{\Sigma}_A \otimes \mathbf{K}$ 联合残差 $\boldsymbol{\Sigma}_E \otimes \mathbf{I}$），只要性状 1 测得少（如昂贵的屠宰肉质或饲料转化率）而性状 2 易测且全群普及（如活体超声或采食行为），高遗传力的易测性状就能跨越 $\sigma_{A12}$ 为难测性状狂拉预测准确度，同时也避免了“先选走易测个体造成难测性状缺失偏倚”！

### 1.2 综合育种目标 $H$ 与线性选择指数 $I$

设多性状真实育种值向量为 $\mathbf{A}$、经济边际权重向量为 $\mathbf{a}$（注：性状单位换算如克变千克时，$\mathbf{a}$ 必须同步缩放！），综合育种目标与最优化线性选择指数定义为：

$$
H = \mathbf{a}^\top \mathbf{A}, \qquad
I = \mathbf{b}^\top \mathbf{x}, \qquad
\mathbf{b} = \mathbf{P}^{-1}\mathbf{G}\mathbf{a}, \qquad
\Delta\mathbf{A} = \frac{i}{\sigma_I}\mathbf{G}^\top\mathbf{b},
$$

其中 $\mathbf{P} = \mathrm{Var}(\mathbf{x})$、$\mathbf{G} = \mathrm{Cov}(\mathbf{x}, \mathbf{A})$；即使某个健康或繁殖性状在经济权重里的直接赋值不高（或未直测），它依然会通过相关性 $\mathbf{G}^\top \mathbf{b}$ 产生**相关选择响应**——如果与主产性状存在强负遗传相关，盲目单性状大强度选育会顺手拖垮整群健康度（须结合约束指数或期望增益限制负响应！）。此外估算 $\hat{r}_G$ 时若某一方方差接近零，无约束点估计偶可微超 $\pm 1$，约束模型触底 $\pm 1$ 边界时不应用机械 `±1.96 SE` 画对称置信区间。

---

## 2. 纯系–杂交相关 $r_{pc}$ 与 `G×E` 反应规范交互

1. **纯系核心场排名 $\ne$ 杂交商品代实际排名**：在猪、肉鸡、蛋鸡和玉米“纯系选育 $\to$ 杂交利用”体系中，纯系核心群的加性排名与商品杂交后代排名之间的遗传相关常记为 $r_{pc}$。由于显性/上位组合效应、跨品系等位频率及 LD 差异、加之核心场优厚生物安全环境 vs 商业场应激环境的巨大落差，**$r_{pc}$ 通常远低于 1（常见 `0.5–0.8`）**！利用杂交后代表型（Combined Crossbred-Purebred Selection）及杂种优势中亲值公式（例：亲本 `80, 90` 均中亲 `85`，杂交 `92` $\implies$ 绝对中亲杂种优势 $92-85=7$ 即 `8.24%`，超好亲本优势为 `2`）才能桥接两类群体（详参 [G×E 反应规范与杂种优势](../关键词库/基因组预测与数量遗传/GxE反应规范与杂种优势.md)）。
2. **线性反应规范（Reaction Norm）揭秘 `G×E` 尺度变化 vs 排名大反转**：
   把个体 $i$ 在中心化环境梯度 $e$ 上的遗传值表达为连续线性响应 $g_i(e) = a_{0i} + a_{1i}e$：
   * 设基因型 `A`: $10 - 2e$（高产敏感型），基因型 `B`: $8 - 0.5e$（耐逆稳健型）；
   * 在舒适基准环境 $e = 0$ 时，`A (10) > B (8)`；到逆境梯度 $e = 4/3$ 处两条曲线精确相交（`7.33`），再往热应激或恶劣环境 $e = 2$ 走时变成 **`A (6) < B (7)`**——**不仅方差变大变小，基因型排名彻底交叉翻转（Crossover Interaction）！**
   * 由截距–斜率协方差可写出跨环境遗传协方差公式 $\mathrm{Cov}[g(e), g(e')] = G_{00} + (e+e')G_{01} + ee' G_{11}$，而跨环境遗传相关 $r_G(e, e')$ 还要除以两环境遗传标准差之积 $\sqrt{\mathrm{Var}(g(e))\mathrm{Var}(g(e'))}$，并非总随环境距离 $|e-e'|$ 单调下降（注：确保不同环境间有跨场亲缘共享家系连接，否则基因型与场效应混杂不可分！）。

![遗传相关 0.50 vs 表型相关 0.088 抵消与 G×E 反应规范交叉图](assets/05-06-multitrait-rg-and-gxe-norm.svg)

---

## 3. 防泄漏交叉验证标准与现代育种金标准 `LR` 法

### 3.1 为什么随机 5 折交叉验证在育种场里严重“虚报军功”？

以我们在旧版教学实测（全群共 `25 个家系 × 每家系 12 只 = 300 个体`，其中 **`240` 只（`20` 个家系）进入 5 折交叉验证池**，每折训练 `192` 只、测试 `48` 只，另 `60` 只（`5` 个家系）作为无表型盲测候选）验证过的一组精确对照为例（详参 [GS 防泄漏验证与 OCS 配种优化](../关键词库/基因组预测与数量遗传/GS防泄漏验证与OCS配种优化.md)）：

| 验证设计（240 只验证池 5 折） | 测试折共享训练家系数 | 测试集表型预测相关 $\mathrm{cor}(y, \hat{y})$ | 模拟育种值准确度 $\mathrm{cor}(u, \hat{u})$ | 真实表型 MSE | 对应真实业务问题 |
|---|---:|---:|---:|---:|---|
| **随机 5 折个体划分**（每折 192 训 / 48 测） | **`17–19` 个家系共享** | **`0.3712`** | **`0.5848`** | `2.0083` | 预测**已知训练家系内部**的其余全同胞兄弟姐妹 |
| **整家系留出 5 折划分**（每折留出 4 个家系） | **`0` 个家系共享** | **`0.0439`** | **`0.2715`** | `2.3866` | 预测**从未见过的陌生新家系**群体 |

**严防五类最隐蔽的数据泄漏与错误评价**：
1. 先用全样本（含测试集！）跑完 GWAS 挑显著位点，拿去交叉验证；
2. 拿同一动物的多次记录分别切进训练集和测试集；
3. **在单次交叉验证中拿早已吸收测试个体自身或子代表型的完整 `EBV / DRP` 直接充当测试表型标签**：导致“测试标签泄漏未来信息”（注意：`LR` 法用后期完整数据的 `EBV_w` 做参照则不同，前提是前期 `p` 拟合、调参与特征构建绝对不碰任何未来记录且两者共享同一遗传基准）；
4. 在每一折里用全样本均值做中心化、缺失填充或特征过滤（第 03 篇已证严禁）；
5. 不同折的遗传基准可能微移，**直接把各折折外预测 `GEBV` 粗暴拼成一列算统一全局相关性或统一全局排序**（应报告**每折内相关汇总**，且生产评估优先按**出生日期/世代做前瞻性 Forward Validation**）。

### 3.2 现代育种金标准验证法：`LR`（Linear Regression）法（Legarra & Reverter, 2018）

真实生产数据根本没有预先校正无误的“真实育种值 $u$”可供核对，如果只拿验证动物表型相关性除以 $h$，往往极易受到固定效应估算偏差干扰。**`LR` 法**无需任何假表型或去回归，仅比较目标验证世代个体在**“隐去验证批及之后代所有表型的局部数据集 $p$”**下算出的 $\hat{\mathbf{u}}_p$，与**“待验证群体及后代表型全部入库后的完整数据集 $w$”**下算出的 $\hat{\mathbf{u}}_w$：
* **偏倚（Bias）**：$\Delta_{p, w} = \overline{\hat{u}_p} - \overline{\hat{u}_w}$（理想为 `0`）；
* **膨胀斜率（Dispersion / Slope）**：$b_{w, p} = \frac{\mathrm{Cov}(\hat{\mathbf{u}}_w, \hat{\mathbf{u}}_p)}{\mathrm{Var}(\hat{\mathbf{u}}_p)}$（模型条件下期望严格等于 **`1.0`**；例如若 $b_{w, p} < 0.85$（经验警示阈值之一）常提示基因组预测过度离散膨胀，须回第 04 篇查 `Tau/Omega` 与选育偏倚！）；
* **相对准确度与提升增益**：$\rho_{p, w} = \mathrm{cor}(\hat{\mathbf{u}}_w, \hat{\mathbf{u}}_p)$ 估计 $\mathrm{acc}_p / \mathrm{acc}_w$，直观量化“只凭早期基因组预测到底能抓到后期全数据验证准确度的几成”！

![随机留出 vs 整家系留出预测断崖与 LR 法偏倚及膨胀斜率诊断](assets/05-06-validation-lr-and-bias.svg)

---

## 4. 育种决策闭环：最优贡献选择（`OCS`）与配种优化

有了可靠、经 `LR` 校准的高质量多性状 `GEBV`（记作候选向量 $\hat{\mathbf{A}}$），最后一步是决定**“每只种畜到底留下多少后代（贡献向量 $\mathbf{c}$）”以及“谁配谁”**（Meuwissen, 1997）：

### 4.1 长期群体近交控制：`OCS` 优化公式

$$
\max_{\mathbf{c}}\; \mathbf{c}^\top \hat{\mathbf{A}}, \qquad \text{约束条件：}\; \sum_{i \in \text{male}} c_i = \frac{1}{2},\;\; \sum_{j \in \text{female}} c_j = \frac{1}{2},\;\; c_k \ge 0,\;\; \mathbf{c}^\top \mathbf{K}\mathbf{c} \le C,
$$

其中 $\mathbf{K}$ 为候选共祖/亲缘（coancestry）矩阵，$C$ 为允许的群体共同祖先均值（group coancestry）上限（用来抑制长期近交增长率 $\Delta F$）。**核心洞见**：即使公鸡 `X` 的 `EBV` 略低于公鸡 `Y`，只要 `X` 出身于稀缺低共祖家系、而 `Y` 家里已有一堆表兄弟在核心群占着位置，`OCS` 优化器会自动削减 `Y` 家族权重、把配种名额匀给 `X`——用极其微小的单代进度代价，换来**持久高遗传方差与数倍更低的长期近交增量 $\Delta F$**！

### 4.2 区分“长期贡献分配 $\mathbf{c}$”与“短期具体配对矩阵 $m_{ij}$”

一旦定下每头公母留多少名额 $\mathbf{c}$，接下来再通过最小化后代近交 $\bar{F}_{\text{offspring}} = \sum_{ij} m_{ij}\phi_{ij}$ 安排谁配谁（尽量回避半同胞/姑侄近配），并把已知的单基因隐性有害等位携带状态（如避免两杂合携带者 `Aa × Aa` 产出 `1/4` 隐性致死纯合后代）作为硬淘汰条件加入配对规划。记住：**“选对父母不互配”只能救当代 $\bar{F}_1$ 一代（近交马上在下一代反弹），真正守住群体多年可持续发展命脉的是 `OCS` 对祖先贡献分布 $\mathbf{c}$ 的约束！**

![多性状选择指数相关响应与 OCS 遗传进展 ΔG vs 近交增量 ΔF 帕累托前沿](assets/05-06-selection-index-and-ocs-frontier.svg)

---

## 5. 实战工作流模板：`sommer` 双性状 `G×E`、LR 法验证诊断与 `OCS` 优化骨架

```r
# --- 模块 A：双性状 vs 多环境 G×E / 反应规范 GBLUP (sommer) 与 LR 法 (Legarra-Reverter) 验证 ---
library(sommer)

Ginv <- solve(G_pd); dimnames(Ginv) <- dimnames(G_pd); attr(Ginv, "inverse") <- TRUE

# 1a. 双性状混合模型（sommer >= 4.5 mmes 接口）：先 stackTraits 生成长表，再通过 trait 交互配随机/残差结构
#     若仍使用较老 sommer::mmer(cbind(trait1, trait2) ~ ..., vsr(...)) 请对照对应版本手册！
dat_long <- stackTraits(dat_pheno, traits = c("trait1", "trait2")) # 含 value, trait, hys, animal, record 列
fit_bivar <- mmes(
  fixed  = value ~ trait * hys,                             # 各性状独立估计场年季基线
  random = ~ vsm(usm(trait), ism(animal), Gu = Ginv),       # usm(trait) 估计全 2x2 遗传协方差阵 Sigma_A
  rcov   = ~ vsm(usm(trait), ism(record)),                  # 同记录两性状之间的残差协方差阵 Sigma_E
  data   = dat_long
)
cov_bivar <- covmatrix_mmes(fit_bivar, term = 1)            # term=1 指定提取第 1 个随机项的遗传协方差阵 Sigma_A（据此算 r_G，配合 vpredict 求标准误）

# 1b. 多环境 G×E 模型（显式包含环境 env；与双性状不同，跨环境残差常按环境设异方差 dsm(env)）
fit_gxe <- mmes(
  fixed  = yield ~ env + hys,                               # 各环境与场年季固定效应基线
  random = ~ vsm(usm(env), ism(animal), Gu = Ginv),         # 离散环境非结构化 G×E：估计跨环境遗传协方差阵与 r_G(e, e')
  rcov   = ~ vsm(dsm(env), ism(units)),                     # 允许不同环境拥有独立残差方差
  data   = dat_env                                          # 含 yield, env(因子), hys, animal 列
)
cov_gxe <- covmatrix_mmes(fit_gxe, term = 1)
# 若环境为连续梯度 env_grad（中心化，对应第 2 节反应规范 g_i(e) = a_{0i} + a_{1i}e），
# 可将随机项替换为随机回归反应规范：random = ~ vsm(usm(leg(env_grad, 1)), ism(animal), Gu = Ginv)

# 2. LR 法校验框架（比较仅用局部早期的 u_partial vs 包含后续全部记录的 u_whole，锁定验证群 val_ids）：
check_LR <- function(u_partial, u_whole, val_ids) {
  up <- u_partial[val_ids]; uw <- u_whole[val_ids]
  bias       <- mean(up) - mean(uw)              # 理想值: 0
  dispersion <- cov(uw, up) / var(up)            # 斜率 b_{w,p}，理想值: 1.0 (< 0.85 提示膨胀)
  rho_pw     <- cor(uw, up)                      # 准确度比例 acc_p / acc_w
  c(bias = bias, dispersion_slope = dispersion, rho_pw = rho_pw)
}
```

```r
# --- 模块 B：最简可复现的 OCS 二次规划概念原型（基于 R quadprog 包验证 ΔG vs ΔF 权衡） ---
library(quadprog)

# 假设 n 个候选种畜中有 n_m 头公畜、n_f 头母畜，ebv 为 GEBV 向量，K 为对称正定亲缘矩阵 (coancestry = A/2 or G/2)
# 现代生产实际软件推荐直接使用 OptiSel (R) 或 alphaMate / EVA。
# 此处以惩罚形式 max( c^T * ebv - lambda * c^T * K * c ) 演示经典二次规划等价形式；
# 注意：若要精确兑现指定上限 c^T K c <= C，须对 penalty_lambda 做二分检索并回查约束（或用 QCQP / OptiSel）；
# 截断选择单亲允许极高贡献（例如极限 0.5），而实际模板可通过 max_contrib（如 0.25）限制个体最大占比：
solve_ocs <- function(ebv, K_pd, is_male, penalty_lambda = 5.0, max_contrib = 0.25) {
  n <- length(ebv)
  Dmat <- 2 * penalty_lambda * K_pd
  dvec <- ebv
  # 约束：公畜之和 = 0.5, 母畜之和 = 0.5, 且 0 <= c_i <= max_contrib
  A_sex <- cbind(as.numeric(is_male), as.numeric(!is_male))
  Amat <- cbind(A_sex, diag(n), -diag(n))
  bvec <- c(0.5, 0.5, rep(0, n), rep(-max_contrib, n))
  sol <- solve.QP(Dmat = Dmat, dvec = dvec, Amat = Amat, bvec = bvec, meq = 2)
  c_opt <- pmax(0, sol$solution)
  list(c = c_opt, expected_gain = sum(c_opt * ebv), group_coancestry = as.numeric(t(c_opt) %*% K_pd %*% c_opt))
}
```

---

## 专题五全篇收官地图：数量遗传与基因组预测全景决策表

| 建模阶段 | 核心模型 / 代表工具 | **最致命的踩坑警告** |
|---|---|---|
| **方差与重复力拆解** | `sommer / ASReml / REML` | 勿把永久环境 $pe_i$ 或非加性混进育种值；**固定效应不同禁止比 REML 似然值** |
| **系谱 BLUP 与准确率** | `Henderson MME / BLUPF90+` | 算模型可靠度 $\mathrm{REL}$ 分母必须带 **$(1+F_i)$**；跨基准不可直接对比绝对 EBV |
| **基因组与等价转换** | `VanRaden GRM / rrBLUP` | `A.mat()` 要 `-1/0/1` 编码；**严禁独立中心化候选测试集**；降秩 $\mathbf{G}$ 须混合/弯曲 |
| **单步全群联合评估** | `ssGBLUP` ($\mathbf{H}^{-1}$) / `APY` | $\mathbf{A}_{22}^{-1} \ne (\mathbf{A}^{-1})_{22}$；**必须做 `Vitezica` 对齐与 `α/β/τ/ω` 校准**防膨胀 |
| **主效与非加性模型** | `BayesA/B/Cπ/R` / 多核 `RKHS` | **`BGLR probIn` 与 `π` 意义相反**；高 LD 下稀疏纳入概率 $\ne$ 因果定位；留种只取加性核 |
| **多性状、验证与配种** | 双性状 / 反应规范 / `LR` / `OCS` | $r_P$ 弱不代表无 $r_G$；**防全群 GWAS 与跨家系验证泄漏**；`OCS` 需并重 $\Delta G$ 与 $\Delta F$ |

---

## 6. 配套关键词与参考文献

### 本篇关联关键词卡片
* **多性状与育种决策（本篇新增）**：[多性状育种与选择指数](../关键词库/基因组预测与数量遗传/多性状育种与选择指数.md) · [G×E 反应规范与杂种优势](../关键词库/基因组预测与数量遗传/GxE反应规范与杂种优势.md) · [GS 防泄漏验证与 OCS 配种优化](../关键词库/基因组预测与数量遗传/GS防泄漏验证与OCS配种优化.md)
* **前序与衔接**：[育种值可靠度 REL 与 PEV](../关键词库/基因组预测与数量遗传/育种值可靠度REL与PEV.md) · [单步法 ssGBLUP 与 H 逆矩阵](../关键词库/基因组预测与数量遗传/单步法ssGBLUP与H逆矩阵.md) · [多基因风险评分 PRS 与跨祖源衰减](../关键词库/GWAS与Post-GWAS/多基因风险评分PRS与跨祖源衰减.md)

### 参考文献
1. **Hazel LN (1943).** *The genetic basis for constructing selection indexes.* Genetics 28(6):476–490. DOI: [10.1093/genetics/28.6.476](https://doi.org/10.1093/genetics/28.6.476)
2. **Legarra A, Reverter A (2018).** *Semi-parametric estimates of population accuracy and bias of predictions of breeding values and future phenotypes using the LR method.* Genetics Selection Evolution 50:53. DOI: [10.1186/s12711-018-0426-6](https://doi.org/10.1186/s12711-018-0426-6)
3. **Meuwissen THE (1997).** *Maximizing the response of selection with a predefined rate of inbreeding.* Journal of Animal Science 75(4):934–940. DOI: [10.2527/1997.754934x](https://doi.org/10.2527/1997.754934x)
4. **Wientjes YCJ, Bijma P, Veerkamp RF, Calus MPL (2016).** *An equation to predict the accuracy of genomic values by combining data from multiple traits, populations, or environments.* Genetics 202(2):799–823. DOI: [10.1534/genetics.115.183269](https://doi.org/10.1534/genetics.115.183269)
5. **官方工具与规范**：[OptiSel R Package (OCS)](https://cran.r-project.org/web/packages/OptiSel/) · [sommer Multi-trait Vignettes](https://cran.r-project.org/web/packages/sommer/)
