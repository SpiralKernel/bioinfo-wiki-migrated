---
title: "公鸡限性ssGBLUP评估RFI与OCS控近交"
topic: "13-蛋鸡遗传育种与生信实战"
subtopic: "03-四系杂交与商业基因组育种"
updated: "2026-12-19"
---

# 公鸡限性 `ssGBLUP` 早期评估、剩余采食量 `RFI` 与 `OCS` 保种控近交

> **本篇定位**：如果在猪牛中基因组选择主要提升产仔或泌乳准确度，那么在**蛋鸡育种里，`ssGBLUP` 带来的是整套育种繁育节律的“维度跨越”——因为种公鸡自己一颗蛋都不下！** 本篇拆解基因组选择如何彻底击穿公鸡限性性状（Sex-limited Traits）与长周期等待带来的世代间隔壁垒，并串联产蛋效率之王 **`RFI`（剩余采食量）**、大系谱 **`APY`** 算法与核心纯系 **`OCS` 近交防崩盘控制**。
>
> **前序衔接**：`ssGBLUP` $\mathbf{H}^{-1}$ 公式推导与 `APY` 算法见[专题五第 04 篇](../../05-基因组预测与数量遗传/04-单步法ssGBLUP与H矩阵融合.md)；`OCS` 原理见[专题五第 06 篇](../../05-基因组预测与数量遗传/06-多性状育种GxE防泄漏验证与OCS.md)。

---

## 一、破解蛋鸡第一痛点：公鸡“零产蛋”限性性状与世代间隔腰斩

传统系谱 `PBLUP` 下，一只 `0` 周龄刚出壳的幼龄公鸡在产蛋性状上的信息来源，严格受限于它**亲姐妹、半同胞姐妹和姑妈们的平均值**。因此同一家系的所有同父同母全同胞公鸡（哪怕体内随机孟德尔抽样基因天差地别！）拿到的传统 `EBV` **完全一模一样**，根本无法选出真正的基因黑马；而且要等姊妹长到 `40–70` 周龄下完蛋才能看清数据，世代间隔被死死拖在 **`12–14` 个月**以上（图 13-08-1）：

![公鸡零产蛋限性瓶颈下传统系谱BLUP vs 幼龄公鸡ssGBLUP早期选留及世代间隔压缩](../assets/13-08-rooster-sex-limited-ssgblup.svg)

1. **出壳即抽血：`ssGBLUP` 精准区分全同胞公鸡的孟德尔抽样差异**：
   * 只需为幼龄候选公鸡采一滴血或取一根羽髓做 `55K` 芯片/`1×` 测序填补，单步法 **`ssGBLUP`（融合几代百万只已测表型母鸡的巨型系谱 $\mathbf{A}$ 阵与数万核心群基因型 $\mathbf{G}$ 阵）** 立刻依据公鸡各自继承父母染色体的真实共享片段，**在同一窝十只亲兄弟公鸡之间拉开清晰的高低 `GEBV` 排序**！
   * 实证统计：在幼龄公鸡尚未成熟（尚未见到同代姊妹产蛋记录前），基因组预测相较传统仅靠亲本系谱均值的可靠度（准确率）通常提升 **`35%–70%` 以上**。
2. **配合人工授精缩短世代间隔 $L$**：
   * 根据育种进展核心方程 $\Delta G = \frac{i \cdot r \cdot \sigma_A}{L}$，年轻公鸡在 **`20–24` 周龄刚产精液即可凭早期 `GEBV` 立即配种繁育下一代**（而不必等到 `60–72` 周龄高产蛋评估结果出炉），将父系乃至核心纯系平均世代间隔 $L$ 压缩近半，配合前期准确度 $r$ 翻番，年度综合遗传进展呈现乘数级跃升！
   * **生信注意事项（`HIBLUP / BLUPF90`）**：蛋鸡系谱规模常横跨多代达数十万只而仅对入选核心小公鸡与高产母鸡做基因型测序，选择偏差极强——务必坚持用单步法 **`ssGBLUP`（切忌只对基因型个体跑纯 `GBLUP` 引发选择偏倚！）**；若基因型样本超过 `2.5–3` 万只，$\mathbf{G}^{-1}$ 直接求逆耗时，务必启用核心群体 **`APY`（Algorithm for Proven and Young）** 稀疏近似求逆。

---

## 二、降本增效核心引擎：`RFI`（剩余采食量）与闭锁纯系 `OCS` 近交刹车

饲料费用常年吞噬现代规模化蛋鸡场 **`60%–70%`** 的总运营成本。过去粗暴选育“绝对少吃料（`FI`）或料蛋比（`FCR`）”常常导致母鸡体格越选越小、蛋重跟着坍塌。现代评估全面转向统计独立性的 **剩余采食量 `RFI`（Residual Feed Intake）**，同时在封闭小群中强制加装 **`OCS` 安全阀**（图 13-08-2）：

![蛋鸡剩余采食量RFI独立统计剥离与OCS最优贡献选择压低ΔF上限](../assets/13-08-rfi-feed-efficiency-and-ocs.svg)

1. **`RFI` 的精准回归剥离逻辑**：
   将每只鸡测定周（如高峰 `32–36` 周与后期 `68–72` 周，因后期体维持与内脏代谢大不同！）的实测每日总采食量 $\text{FI}$ 对代谢体重（$\text{BW}^{0.75}$）、体增重（$\Delta \text{BW}$）和每日总产蛋质量（$\text{EM} = \text{产蛋率} \times \text{平均蛋重}$）做表型或遗传表型回归：
   $$\text{RFI}_i = \text{FI}_i - \left(\hat{\beta}_0 + \hat{\beta}_1 \text{BW}_i^{0.75} + \hat{\beta}_2 \Delta \text{BW}_i + \hat{\beta}_3 \text{EM}_i\right)$$
   - **`RFI < 0`（负值）为高效优胜鸡**：说明它产出同样斤两的鸡蛋且维持同样体重，实际却**少吃掉几克至十几克宝贵饲料**，而且在表型和加性尺度上与蛋重、体重几乎正交独立，避免了“为了省料选出一群下小蛋的弱小鸡”！
   - **实战陷阱**：切忌使用原始测定两周的混群槽称重做估算（必须个体单笼防刨料漏斗称重），且一定要将**测定期间体重变化 $\Delta\text{BW}$** 纳入模型——否则正在疯狂“瘦身靠啃自己胸肌能量下蛋”的母鸡会被伪装成高转化超低 `RFI` 假冠军！
2. **闭锁蛋鸡纯系 `OCS` 近交防崩盘铁律**：
   * 蛋鸡一个公鸡可通过人工授精轻易配 `15–30` 只母鸡，**单代繁殖倍数极大、有效群体规模 $N_e$ 本来就极小（常仅 `40–100`）**。
   * 如果盲目拿着 `ssGBLUP` 按排名无限制挑前 `5` 名同一家系的优秀公鸡大面积扩繁，基因组选择虽把家庭内共祖分辨得清清楚楚，却仍在强选拔压下让全群**单代近交增量 $\Delta F$ 飙破 `1%–2%` 红线**，几年内即爆发严重受精率跳水与孵化畸形！
   * 必须用 **最优贡献选择（Optimal Contribution Selection, `OCS`）**：设定纯系最高允许近交增量约束（如商业纯系严格锁死在 `0.5%` / 代以内，即保持 $N_e \ge 100$），求解最大化总选择指数 $\mathbf{c}^T \hat{\mathbf{u}}$ 并受制于 $\frac{1}{2}\mathbf{c}^T \mathbf{G} \mathbf{c} \le C_{\text{target}}$ 的每只种鸡最佳配种份数 $\mathbf{c}$！*(注：核心群用 **`G`** 阵而不仅用系谱 `A` 阵做 `OCS` 控制，才能真正拦截同一家系实际同胞共享染色体片段更高的隐性近交)*

---

## 三、实战 R 代码：`OptiSel` 基于真实 `G` 矩阵控制 $\Delta F \le 0.5\%$ 最优配种贡献与 `LR` 交叉验证

```r
# 1. R OptiSel：联立 ssGBLUP 综合选择指数与基因组亲缘矩阵 G 限制单代近交增量 <= 0.5%
library(optiSel)

# pheno 含 Indiv, Sex ("male"/"female"), Index (综合 GEBV 指数), 可选隐性致死载体标签
cand <- candes(phen = pheno, G = G_matrix, quiet = FALSE)
con <- list(
  ub.G = cand$mean$G + 0.005 * (1 - cand$mean$G), # 控制 delta F <= 0.5%！
  ub   = setNames(c(rep(0.05, sum(pheno$Sex=="male")), rep(0.01, sum(pheno$Sex=="female"))), pheno$Indiv)
)
fit_ocs <- opticont("max.Index", cand, con)
```

> **LR 验证准确度公式（Legarra & Reverter, 2018）**：$\hat{acc}_{LR} = \sqrt{\frac{\operatorname{cov}(\hat{u}_w, \hat{u}_p)}{(1+\bar{F}-2\bar{f})\hat{\sigma}_a^2}}$，其中 $\hat{u}_w$、$\hat{u}_p$ 分别为全表型与遮蔽后代表型下的育种值，$\hat{\sigma}_a^2$ 为目标性状加性遗传方差估计值，$1+\bar{F}-2\bar{f}$ 为验证群体亲缘矩阵对角线均值减去全矩阵均值的缩放系数。

```python
# 2. Legarra-Reverter (LR) 验证法检验 ssGBLUP 对无表型幼龄公鸡预测真实收益（非简单 R^2！）
import numpy as np

def lr_validation(ebv_whole, ebv_partial, sigma_a2, mean_kinship_diag_minus_mean):
    """
    ebv_whole: 含后代全表型评估的育种值 (u_w)
    ebv_partial: 遮蔽年轻公鸡后代/女儿表型后的早期育种值 (u_p)
    sigma_a2: 加性遗传方差估计值 (sigma_a^2)
    mean_kinship_diag_minus_mean: 验证群体亲缘缩放系数 (1 + F_bar - 2 * f_bar)
    """
    bias = np.mean(ebv_partial) - np.mean(ebv_whole)
    slope = np.cov(ebv_whole, ebv_partial)[0, 1] / np.var(ebv_partial) # 理想无夸大扩散斜率 ~ 1.0
    lr_acc = np.sqrt(np.cov(ebv_whole, ebv_partial)[0, 1] / (sigma_a2 * mean_kinship_diag_minus_mean))
    return dict(bias=round(bias, 4), dispersion_slope=round(slope, 3), lr_accuracy=round(lr_acc, 3))
```

---

## 关联关键词卡

* [公鸡限性产蛋性状ssGBLUP与世代间隔](../../关键词库/蛋鸡遗传育种/公鸡限性产蛋性状ssGBLUP与世代间隔.md)
* [蛋鸡剩余采食量RFI与OCS近交控制](../../关键词库/蛋鸡遗传育种/蛋鸡剩余采食量RFI与OCS近交控制.md)
