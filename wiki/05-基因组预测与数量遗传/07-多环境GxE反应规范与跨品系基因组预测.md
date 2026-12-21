---
title: "07. 多环境 G×E、反应规范与跨品系基因组预测"
topic: "05-基因组预测与数量遗传"
order: 7
depth: "原理与实战工作流（含完整手算推导）"
prerequisites: ["03. GBLUP 与 RR-BLUP 等价性：基因组关系矩阵构建与调校", "06. 多性状评估、G×E 交互、育种验证与最优贡献选择（OCS）"]
updated: "2026-12-21"
---

# 07. 多环境 `G×E`、反应规范与跨品系基因组预测

> **本篇定位**：第 06 篇把多性状、验证方法与最优贡献选配（`OCS`）统合在同一框架内，但真正让动植物育种场和跨队列基因组预测反复折戟的最大拦路虎，往往不是模型算法不够深，而是**“环境变了”和“群体/品系变了”**——核心纯系种猪/种鸡在恒温无病核心场里排名第一，放进商业高温高密商品场却掉到倒数；或者在 `10` 个省份 `20` 个试验点跑多环境 `G×E` 混合模型时，直接套非结构化协方差阵瞬间参数爆炸无法收敛！本篇专门打穿 **高维多环境因子分析（`FA_k`）、环境组学反应规范（Enviromics / Reaction Norm）、跨品系/跨世代预测衰减机理** 与 **`CV1 / CV2 / CV0 / CV00` 四类防泄漏验证设计**。
>
> **读完你将能**：① 区分尺度型 `G×E` 与重排型（Crossover）`G×E`，掌握遗传相关 $r_{g(E_1,E_2)} < 0.80$ 的育种分层警戒线；② 用参数量手算看懂为什么 $p = 15$ 个试验环境时非结构化模型（`120` 参数）会崩盘，而**因子分析模型 `FA_2`（`45` 参数）** 能优雅降维并给出品种“稳产性 vs 广适性”负荷图；③ 掌握结合气象/温湿指数 `THI` 的**反应规范（Legendre 正交多项式）与环境核矩阵 `W`（Enviromics）**建模；④ 精准区分 `CV1 / CV2 / CV0 / CV00` 四类跨环境验证协议，理解跨品系预测准确度骤降的 LD 相位反转本质。

---

## 1. 多环境 `G×E` 协方差演进：从 `CS`、`US` 到因子分析模型（`FA_k`）

### 1.1 尺度型 vs 重排型 `G×E` 与 Robertson `0.80` 警戒线

两个环境 $E_1$（如高营养核心场）与 $E_2$（如高温粗放商品场）中的基因型表现差异，按对选种排序的破坏力截然分为两类：
* **尺度型 `G×E`（Scale Interaction）**：优良基因型在两地依然排名第一，只是两地表现拉开的绝对差距变大或变小（方差异质，$\sigma_{g1}^2 \ne \sigma_{g2}^2$，但遗传相关 $r_{g(1,2)} \approx 1.0$），不影响谁当种畜/主推品种；
* **重排型 `G×E`（Crossover / Rank-change Interaction）**：遗传相关 $r_{g(1,2)}$ 显著下降，导致在 $E_1$ 排名顶尖的基因型在 $E_2$ 表现平庸甚至垫底。**Robertson（1959）经典经验红线**：一旦两类目标环境间的遗传相关 **$r_{g(E_1, E_2)} < 0.80$**，将它们混作单一性状统一选育会造成显著遗传进展损失，应拆分为多性状/区域特异选育或显式引入环境协方差结构！

### 1.2 为什么 `15` 个试验点必须用因子分析（`FA_k`）？参数量手算对比

把同一性状在 $p$ 个环境下的表现看作 $p$ 个相关随机向量 $\mathbf{u} \sim \mathcal{N}(\mathbf{0}, \boldsymbol{\Sigma}_E \otimes \mathbf{G})$，关键在于怎么参数化 $p \times p$ 的环境间遗传协方差阵 $\boldsymbol{\Sigma}_E$：

| 协方差结构 | 矩阵形式 $\boldsymbol{\Sigma}_E$ | 需估遗传协方差参数数 | $p = 15$ 个环境时的参数量 | 工程评估与适用边界 |
|---|---|---|---:|---|
| **复合对称（`CS`）** | $\sigma_g^2 \mathbf{J}_p + \sigma_{ge}^2 \mathbf{I}_p$ | $2$ | `2` | 强行假定所有环境方差相等、两两遗传相关完全一致，极度失真 |
| **非结构化（`US`）** | 任意对称正定阵 | $\frac{p(p+1)}{2}$ | **`120`** | $p \le 4$ 时最优；一旦 $p \ge 8\text{–}10$，REML 信息阵奇异、几乎必然不收敛或严重过拟合 |
| **因子分析（`FA_k`）**（Smith 等, *Biometrics* 2001） | $\boldsymbol{\Lambda}\boldsymbol{\Lambda}^\top + \boldsymbol{\Psi}$<br>($\boldsymbol{\Lambda}$ 为 $p \times k$ 载荷阵，$\boldsymbol{\Psi}$ 为对角特异方差) | $pk + p - \frac{k(k-1)}{2}$ | $k=1$: `30`<br>$k=2$: **`44`** | **现代作物多点区试与跨场畜禽评估旗舰方案**：用 1–3 个潜环境因子解释绝大部分跨环境协方差，同时保留各环境独立特异方差 $\psi_j$！ |

* **生物学解读直观性**：对 `FA_k` 旋转后的载荷阵 $\boldsymbol{\Lambda}^*$ 检查可见——若第一因子载荷在所有环境均为正，则该因子得分代表基因型的**整体高产水平（Overall Performance, OP）**；第二因子载荷在高温场为正、凉爽场为负，则对应基因型的**环境敏感度/稳产性（Stability）**！

---

## 2. 连续反应规范（`Reaction Norm`）与环境组学（`Enviromics`）

当环境不是离散的 3 个试验站，而是连续变化的温度–湿度指数（`THI`）、降雨量、土壤盐碱度或全套气象–管理协变量矩阵 $\mathbf{W}$（$q$ 个环境 × $m$ 项标准化环境因子）时，有两种高阶拓展：

1. **一阶/高阶 Legendre 反应规范（Reaction Norm）**：将个体 $i$ 在标准化环境梯度 $x_e \in [-1, 1]$ 下的育种值展开为随机截距 $a_{i0}$（平均表现）加随机斜率 $a_{i1}$（环境敏感度）：
   $$u_{ie} = a_{i0}\,\phi_0(x_e) + a_{i1}\,\phi_1(x_e), \qquad \operatorname{Var}\begin{pmatrix} \mathbf{a}_0 \\ \mathbf{a}_1 \end{pmatrix} = \begin{pmatrix} \sigma_{a0}^2 & \sigma_{a0,a1} \\ \sigma_{a0,a1} & \sigma_{a1}^2 \end{pmatrix} \otimes \mathbf{G}$$
   * 若 $\sigma_{a0,a1} < 0$（高产基因型对热应激下降斜率更陡），直接揭示“高产与抗逆拮抗”，必须在选择指数中对斜率施加稳定化权重！
2. **环境组学与核交互模型（Enviromics; Jarquín 等, *TAG* 2014）**：利用各环境实测气象/土壤特征构建环境关系矩阵 $\boldsymbol{\Omega} = \frac{1}{m}\mathbf{W}\mathbf{W}^\top$，再用 **Hadamard 逐元素乘积** 构造基因型 × 环境交互核矩阵：
   $$\mathbf{K}_{G \times E} = (\mathbf{Z}_g \mathbf{G} \mathbf{Z}_g^\top) \odot (\mathbf{Z}_e \boldsymbol{\Omega} \mathbf{Z}_e^\top)$$
   * **杀手锏**：即使面对**从未测过任何表型的全新目标气候环境（Unobserved Environment）**，只要拿到该地点的气象协变量算出它在 $\boldsymbol{\Omega}$ 中与历史试验点的相似度，模型照样能外推给出该地的定向品种推荐！

---

## 3. 跨品系、跨世代预测为何暴跌？与 `CV1 / CV2 / CV0 / CV00` 验证矩阵

### 3.1 跨品系/跨品种预测衰减的三大底层机理

拿荷斯坦奶牛或大白猪的 50K 芯片训练 `GBLUP`，直接去预测泽西牛或杜洛克猪的遗传值，预测准确度常常从品系内的 `r = 0.65` 暴跌至接近 `0.00–0.10`！核心原因包括：
1. **LD 相位一致性（Persistence of LD Phase）随物理距离快速翻转**：两品系分化数百代后，中密度芯片上相距 `50–100 kb` 的标签 SNP 与真实因果 QTL 之间的连锁方向（正相关 vs 负相关）可能完全倒转，A 品系里估出正效应的标记在 B 品系里反而是负效应！
2. **品系私有突变与显性/上位背景差异**：基因型效应是群体等位频率的函数（平均效应 $\alpha = a + d(q-p)$，见[专题五第 01 篇](01-数量遗传基石育种值与方差组分.md)），哪怕真实加性/显性生物学参数 $(a, d)$ 在两品系完全一样，只要背景频率 $p$ 不同，线性加性取代效应 $\alpha$ 也会漂移。
3. **破局策略**：从 50K 中密度升级为**全基因组重测序/高密填补（聚焦跨品系共享的保守功能区或精细定位先验位点，如 `BayesRC / Multi-trait GBLUP` 按品系设相关遗传方差而非硬合并单一 $\mathbf{G}$ 阵）**，才能逐步缩小跨品系鸿沟。

### 3.2 多环境预测防泄漏四象限验证设计（Burgueño 等 2012；Jarquín 等 2017）

> [!CAUTION]
> **切忌把 `CV2` 成绩当成新品种推广能力！**
> 多环境数据存在“基因型（Line）”与“环境（Environment）”两个维度，必须按真实部署目标严选对应交叉验证协议：
>
> | 验证协议 | 测试集基因型是否见过？ | 测试集环境是否见过？ | 对应真实业务场景 | 典型准确度水平 |
> |---|---|---|---|---|
> | **`CV2`**（稀疏不完全区试补全） | **是**（在其它点测过） | **是**（其它品种测过） | 补齐未在所有试验点种齐的品种表现 | 最高（靠环境间 $r_g$ 强烈借力） |
> | **`CV1`**（已知环境推新品种） | **否**（全新未测品系） | **是**（历史试验站） | 选拔未上田的新育种家系投放到现有产区 | 中等（依赖与训练集基因组亲缘） |
> | **`CV0`**（已知品种推新环境/新年份） | **是**（历史已有品种） | **否**（全新年份/新产区） | 拿前 3 年数据预测今年全新气候下的老品种表现 | 中低（需环境协变量 $\boldsymbol{\Omega}$ 支撑） |
> | **`CV00`**（新品种 + 新环境双外推） | **否**（全新未测品系） | **否**（全新年份/新产区） | **最严苛真实商业推广**（新品系投向明年未知气候） | 最低（唯一能真实考验 `Enviromics` 泛化的试金石！） |

---

## 4. 实战工作流模板：`sommer` `FA_k` 因子分析、环境核交互与 `CV1/CV0` 防泄漏评估

```r
# --- 模块 A：sommer 拟合多环境因子分析（FA_2）与连续环境梯度反应规范模型 ---
library(sommer)

# 假设 dat 含列：yield（表型）、env（因子，10 个试验点）、gid（基因型 ID）、
#                thi_std（标准化至 [-1, 1] 的环境温湿梯度）
# Ginv 为已校验正定的基因组关系逆矩阵（attr(Ginv, "inverse") <- TRUE）

# 1. 多环境因子分析模型（rrc 降秩因子结构，nPC = 2 对应 FA_2 近似，显著压缩参数量！）
#    注意：环境数较多（如 >= 6）时用 rrc() 替代 usm(env) 防止参数爆炸不收敛
fit_fa2 <- mmes(
  fixed  = yield ~ env,
  random = ~ vsm(usm(rrc(env, H = H_env_init, nPC = 2)), ism(gid), Gu = Ginv) +
             vsm(dsm(env), ism(gid), Gu = Ginv),   # 公共因子载荷 + 各环境特异残余遗传方差
  rcov   = ~ vsm(dsm(env), ism(units)),            # 各环境异质残差方差
  data   = dat
)

# 2. 连续环境梯度一阶 Legendre 反应规范模型（估计个体平均水平 a0 与环境敏感斜率 a1 及其遗传相关）
fit_rn <- mmes(
  fixed  = yield ~ env + poly(thi_std, 1),
  random = ~ vsm(usm(leg(thi_std, 1)), ism(gid), Gu = Ginv),
  rcov   = ~ vsm(dsm(env), ism(units)),
  data   = dat
)
# 提取 2x2 随机回归遗传协方差阵 [Var(a0), Cov(a0,a1); Cov(a0,a1), Var(a1)]（必填 term = 1！）
cov_rn <- covmatrix_mmes(fit_rn, term = 1)
print(cov_rn$correlation)
```

```r
# --- 模块 B：严格区分 CV1（新基因型留出）与 CV0（新环境/年份留出）的无泄漏验证骨架 ---
# 绝不可对行索引做随机抽样（那会把同一基因型同时分进训练和测试，变成虚高的 CV2！）

# 1. CV1：按唯一基因型 ID 分 5 折（确保测试集基因型在任何环境中都完全遮蔽为 NA）
set.seed(2026)
unique_gids <- unique(dat$gid)
fold_gid <- sample(rep(1:5, length.out = length(unique_gids)))
names(fold_gid) <- unique_gids

cv1_cor <- sapply(1:5, function(k) {
  test_mask <- fold_gid[as.character(dat$gid)] == k
  dat_train <- dat
  dat_train$yield[test_mask] <- NA   # 仅保留基因型关系矩阵 G，完全遮蔽测试品系全部环境表型！
  # 在 dat_train 上拟合模型并提取 dat_train[test_mask, ] 的预测值 pred_k ...
  # 按环境分别计算 cor(pred_k, dat$yield[test_mask]) 再取均值（防止跨环境均值差拉高总体相关！）
  NA_real_
})

# 2. CV0：按年份或整站环境留出（Leave-One-Environment-Out）
#    关键：若要预测未知环境中的基因型重排，模型必须包含环境协变量核 K_{GxE} = (Zg G Zg') * (Ze W Ze')
env_levels <- unique(dat$env)
# 对每个目标环境 e_target，将 dat$yield[dat$env == e_target] 全部置 NA 后基于历史环境与 W 核预测
```

---

## 5. 多环境 `G×E` 与跨品系预测常见排障自查表

| 异常现象 | 底层原因剖析 | 排查与修正方案 |
|---|---|---|
| **跨环境汇报整体预测相关高达 `r = 0.85`，但单个农场内部品种排名几乎乱套** | 把不同环境的表型拼在一起算**全局皮尔逊相关**，结果环境之间的巨大均值差异（如高产年 vs 干旱年）主导了相关系数 | **永远在每个环境/年份内部单独计算预测相关**，再跨环境取均值与标准误，绝不跨异质环境混算单一总 $r$ |
| **多环境 `US` 模型迭代百轮不收敛、方差组分卡在边界或报奇异矩阵** | 环境数 $p$ 过多（$p(p+1)/2$ 参数爆炸）且部分环境间缺失共同连接基因型（连通性断层） | 先核查各环境间共享参考基因型（Check Lines）连通矩阵；将 `usm(env)` 降秩为因子分析 **`FA_1 / FA_2`** 或连续反应规范模型 |
| **合并两个品系训练联合 `GBLUP` 后，小品系的准确度反而比单独训练还低** | 用大品系主导的等位频率统一中心化构建单一 $\mathbf{G}$ 阵，忽略两品系 LD 相位反转与方差异质，大品系噪音淹没小品系 | 改用**多性状多品系模型**（把两品系视作两个相关遗传性状估计品系间 $r_g$），或基于各品系各自频率构建分块缩放 $\mathbf{G}$ 阵与功能位点加权 |
| **`CV0` 新环境预测加了 50 项原始气象变量后反而比只用均值主效更差** | 未筛噪声环境协变量导致环境核矩阵 $\boldsymbol{\Omega}$ 被无关变量淹没，严重过拟合历史少量环境点 | 对环境特征按生育期/关键生理窗口先做领域聚合与变量选择（或用偏最小二乘/核岭回归压缩维度），再在 `CV0 / CV00` 上客观检验是否带来正增益 |

---

## 参考文献与前置衔接

1. Smith A, Cullis B, Thompson R (2001). Analyzing variety by environment data using multiplicative mixed models and adjustments for spatial field trend. *Biometrics*, 57(4):1138–1147.
2. Jarquín D, Crossa J, Lacaze X, et al. (2014). A reaction norm model for genomic selection using high-dimensional genomic and environmental data. *Theoretical and Applied Genetics*, 127(3):595–607.
3. Burgueño J, de los Campos G, Weigel K, Crossa J (2012). Genomic prediction of breeding values when modeling genotype × environment interaction using pedigree and dense molecular markers. *Crop Science*, 52(2):707–719.
4. De Roos APW, Hayes BJ, Spelman RJ, Goddard ME (2008). Linkage disequilibrium and persistence of phase in Holstein–Friesian, Jersey and Angus cattle. *Genetics*, 179(3):1503–1512.

* **前置与延伸关联**：[03. GBLUP 与 RR-BLUP 等价性：基因组关系矩阵构建与调校](03-GBLUP与RR-BLUP等价性及GRM构建.md) ｜ [06. 多性状评估、G×E 交互、育种验证与最优贡献选择（OCS）](06-多性状育种GxE防泄漏验证与OCS.md) ｜ [G×E 反应规范与杂种优势](../关键词库/基因组预测与数量遗传/GxE反应规范与杂种优势.md) ｜ [GS 防泄漏验证与 OCS 配种优化](../关键词库/基因组预测与数量遗传/GS防泄漏验证与OCS配种优化.md)
