---
title: "04. 群体分化、亲缘关系与近交衰退：$F_{ST}$、$d_{XY}$、IBD 与 ROH"
topic: "02-群体遗传与选择信号"
order: 4
depth: "原理与实战工作流（含完整手算推导）"
prerequisites: ["01. 群体遗传基石：等位频率、HWE、漂变与多样性度量", "03. 群体结构、祖源推断与低深度似然模型"]
updated: "2026-12-14"
---

# 04. 群体分化、亲缘关系与近交衰退：$F_{ST}$、$d_{XY}$、IBD 与 ROH

> **本篇定位**：上一篇解决了“个体之间谁跟谁聚类”的结构可视化，本篇则进一步给出四大精准度量尺度：**群体之间分化有多深（$F_{ST}$）？究竟是局部正选择还是群体内多样性太低导致的假性高分化（$F_{ST}$ vs $d_{XY}$）？样本之间存在几级亲属关系（`IBS / IBD / GRM`）？以及长期近交在基因组上留下了多少连续纯合跑道（`ROH / F_ROH`）？**
> **读完你将能**：① 从杂合度对比和 Hudson / Weir–Cockerham 无偏估计量理解 $F_{ST}$，彻底搞清**为何不能把负 $F_{ST}$ 强行归零**，以及为什么滑窗必须用 **Ratio of sums** 而非 Mean of ratios；② 学会用 $(F_{ST}, d_{XY}, \pi)$ 四象限鉴别真实分歧孤岛与背景选择假象；③ 区分状态相同 `IBS`、同祖同源 `IBD`、亲缘系数 `kinship` 与中心化 `GRM` 负值来源；④ 用遗传距离反推 `ROH` 祖先代数，正确合并重叠区间并用可评估常染色体作分母计算 $F_{\text{ROH}}$。

---

## 引言：把“看着像两群”变成可微分的距离与亲缘

实际研究中，下面这几组几乎每天都在报错的问题，全都指向本篇的四个指标边界：
* 用 `VCFtools` 跑完 10 kb 滑窗 $F_{ST}$，发现一大堆窗口写着负数 `-0.02`，一气之下把负数全替换成 `0`，或者挑了每单点 $F_{ST}$ 直接求平均（`MEAN_FST`）去画曼哈顿图——结果被审稿人一眼揪出系统性偏差；
* 看到染色体某个着丝粒或低重组区 $F_{ST}$ 陡然拔高成孤峰，立刻宣称找到了“生态适应/生殖隔离基因岛”，却忘了顺手算一眼绝对分化 $d_{XY}$ 和群体内 $\pi$——其实那个区域根本没有基因流阻断，纯粹是群体内 $\pi$ 塌陷制造的分母效应！
* 算基因组近交系数 $F_{\text{ROH}}$ 时把重叠的 ROH 片段直接相加，或把整条性染色体/组装空白区 `N` 也塞进总长分母，算出一堆自相矛盾的近交比例。

---

## 1. 群体分化指数 $F_{ST}$：从概念比例到有限样本与窗口陷阱

### 1.1 Wright 与 Nei 的直觉：总变异中“群体间分走了多少”

从单倍型杂合度分解入手最为直观：设两个群体等重，等位频率分别为 $p_1 = 0.25, p_2 = 0.75$（详参 [群体分化指数 FST 与 dXY](../关键词库/群体遗传与选择/群体分化指数FST与dXY.md)）。
* 群体 1 内部预期杂合度 $2(0.25)(0.75) = 0.375$；群体 2 内部同样是 $0.375$；两群内部平均杂合度 $H_S = \mathbf{0.375}$；
* 合并两群后平均频率 $\bar{p} = 0.50$，总杂合度 $H_T = 2(0.50)(0.50) = \mathbf{0.50}$；
* **Wright / Nei 定义**：$F_{ST} = \frac{H_T - H_S}{H_T} = \frac{0.50 - 0.375}{0.50} = \mathbf{0.25}$——说明总体遗传方差中约有 25% 源于群体之间的差异，其余 75% 仍存在于群体内部！

> **同一个绝对频率差，在不同的基线频率下得出不同的 $F_{ST}$！**
> 当群间绝对频率差同为 $|\Delta p| = 0.20$ 时：
> * `p1 = 0.10 vs p2 = 0.30` $\implies H_S = 0.30, H_T = 0.32 \implies F_{ST} = \mathbf{0.0625}$；
> * `p1 = 0.40 vs p2 = 0.60` $\implies H_S = 0.48, H_T = 0.50 \implies F_{ST} = \mathbf{0.0400}$。
> **原因在于 $F_{ST}$ 分母本身包含杂合度尺度**：相同 $\Delta p$ 落在近边际频率区间时比落在 0.5 附近显得分化更大，这也是为什么多态性本就极低的区域或保守功能区哪怕差一点点频率也能冲出高 $F_{ST}$。

### 1.2 Hudson vs Weir–Cockerham：有限样本修正与“绝对不能把负数截零”

真实样本永远有限，若直接代样本频率而不扣除“群体内有限抽样误差”，当两个群完全没分化时样本抽样本身也会给你造出正的 $F_{ST}$！两大主流无偏估计量都做了抽样方差扣减：

* **Bhatia / Hudson 估计量（强烈推荐用于双群体跨基因座汇总与不等样本量）**：

$$
\hat{F}_{ST}^{\text{Hudson}} = \frac{(p_1 - p_2)^2 - \frac{p_1(1-p_1)}{n_1 - 1} - \frac{p_2(1-p_2)}{n_2 - 1}}{p_1(1-p_2) + p_2(1-p_1)}.
$$

其中 $n_1, n_2$ 为各自观测到的单倍型拷贝数。代入刚才 $p_1 = 0.25, p_2 = 0.75$，若每群只有 **4 只二倍体（$n_1 = n_2 = 8$ 拷贝）**：

$$
\hat{F}_{ST}^{\text{Hudson}} = \frac{0.25 - \frac{0.1875}{7} - \frac{0.1875}{7}}{0.25 \times 0.25 + 0.75 \times 0.75} = \frac{0.196429}{0.625} \approx \mathbf{0.3143}.
$$

* **Weir & Cockerham (1984) 估计量**：按方差组分分析框架构造（即 `VCFtools --weir-fst-pop` 默认算法，也是 `pixy` 的默认 `--fst_type wc`）。注意在样本量严重失衡（如 50 只 vs 5 只）且不同分支分化强度不同等条件下，WC 与 **Hudson 估计量**的目标加权不同（Bhatia et al., 2013 推荐双群体对比优先使用对两群等权对等加权的 Hudson 估计量）。同时注意，两者的有限样本扣减均针对“分子/分母各自的无偏性”，并不意味最终比值本身严格无偏。

> **为什么算出来会出现负数？为什么严禁全基因组或滑窗前先把负值归零？**
> 在无偏公式里，分子先减去了组内抽样误差项。当真实 $F_{ST}$ 极接近 0（无分化）且抽样碰巧抽得两群非常像时，$(p_1-p_2)^2$ 完全可能小于扣减项，**单点或单窗得到负的 $\hat{F}_{ST}$ 恰恰说明“数学抽样噪声围绕 0 上下波动”**！
> 如果你在算全基因组平均分化或求和之前，把所有负数强行截断成 `0`（而保留所有正抽样波动），最终平均值必然出现系统性**向上正偏**！只有在最后汇报生物解释的摘要值（或绘制可视化的 Manhattan 纵轴边界）时才说明无分化接近 0，**参与累加运算的原始估计值绝不可截零**。

### 1.3 窗口汇总铁律：`Ratio of Sums` 绝不能用 `Mean of Ratios`

在一个 10 kb 窗口内包含大量 SNP，如何把单点分子与分母合并成窗口级 $\hat{F}_{ST}$？有两种算法，结果差异极大：
* **正确（Ratio of sums，先分别累加所有位点的分子 $N_i$ 与分母 $D_i$，最后做一次除法）**：$\hat{F}_{ST}^{\text{window}} = \frac{\sum_i N_i}{\sum_i D_i}$；
* **错误（Mean of ratios，先对每位点算单点 $N_i/D_i$ 再直接平均）**：$\frac{1}{m}\sum_i \frac{N_i}{D_i}$。

![FST估计量频率尺度偏差与窗口Ratio of Sums原理图](assets/02-04-fst-estimators-and-window-bias.svg)

**真实双等位手算对比**：以刚才两群体各 $n_1 = n_2 = 8$ 拷贝为例，设某 2-SNP 窗口包含以下两个位点：
* 位点 1（高分化，$p_1=0.25, p_2=0.75$）：Hudson 分子 $N_1 = 0.1964$、分母 $D_1 = 0.6250 \implies$ 单点 $F_{ST} = +0.3143$；
* 位点 2（同频抽样负波动，$p_1=0.125, p_2=0.125$）：Hudson 分子 $N_2 = -0.03125$、分母 $D_2 = 0.21875 \implies$ 单点 $F_{ST} = -0.1429$。
若按 **Ratio of sums** 正确合并：$\frac{0.196429 - 0.03125}{0.6250 + 0.21875} = \frac{0.16518}{0.84375} \approx \mathbf{0.1958}$；而错误取两单点比值平均（**Mean of ratios**）则会直接受小分母负波动拖拽，算出 $(0.3143 - 0.1429)/2 = \mathbf{0.0857}$！如果再错把负值截成 0 后取平均，又会反过来膨胀到 `0.1571`！这就是为什么在 `pixy` 中跨非重叠窗口聚合必须累加 `hudson_fst_num` 与 `hudson_fst_den` 后再相除，而老版 `VCFtools` 必须区分输出表格中的 `WEIGHTED_FST`（Ratio of sums，应当使用）与 `MEAN_FST`（Mean of ratios，慎用）！

---

## 2. 拆穿“高 $F_{ST}$ 基因岛”假象：$F_{ST}$ vs $d_{XY}$ 联合诊断

即使你算对了 Hudson $F_{ST}$ 和 Ratio of sums，只要遇到高 $F_{ST}$ 孤岛，在宣称“这是抗性选择或生殖隔离核心位点”之前，**必须紧接着配对计算绝对序列分歧度 $d_{XY}$**：

$$
d_{XY} = \frac{1}{n_X n_Y} \sum_{i \in X}\sum_{j \in Y} d_{ij} \qquad \text{（跨两群任抽一条序列，每位点平均有多少不同；同样必须在 All-sites VCF 下由 } \texttt{pixy} \text{ 计算）}.
$$

两者的根本差异在于：**$F_{ST}$ 是相对分化指标，分母实质除以了总多样性（对群体内 $\pi$ 的骤降极端敏感）；而 $d_{XY}$ 是绝对碱基差异，完全不受两群体当前各自内部有多纯合（$\pi$ 有多低）的稀释，它只取决于群体分离时间 $T_{\text{div}}$、迁移率以及祖先群体多样性 $\pi_{\text{anc}}$**。

![FST与dXY联合判读四种演化情境对比图](assets/02-04-fst-dxy-pi-four-scenarios.svg)

结合 $\pi_X, \pi_Y$、$F_{ST}$ 和 $d_{XY}$ 可以整理出与基因组局部孤峰**相容的四种常见候选剧本**（注意现今 $d_{XY}$ 也会受群体频率动态变化、局部突变率异质性及测序可比性影响，各表征为**相容机制线索**而非排他唯一证明）：

| 相容演化情境 | $\pi_X, \pi_Y$（群内） | 相对 $F_{ST}$ | 绝对 $d_{XY}$ | 生物学解释边界（为什么容易踩坑） |
|---|---|---|---|---|
| **1. 短期分歧后局部正选择（搭便车）** | 受到选择的那群骤降 | **显著升高** | **基本持平或略升** | 优势单倍型近期刚刚扫荡升高，还没来得及在序列上积累很多新突变，但组内多样性下降抬高了 $F_{ST}$ |
| **2. 持续基因流下的生殖隔离岛** | 双双降低 | **极高峰值** | **同步显著升高** | 隔离屏障长期阻断了基因交流，该区比全基因组背景更早停滞混血、独立累积突变，与“成种岛”模型相容 |
| **3. 低重组区 / 强背景选择（BGS）伪岛** | **双双塌陷** | **凭空冒出假高峰** | **通常正常或偏低（有时低于背景）** | 关键陷阱！有害突变清理导致高密度连锁中性位点共同丢失，使祖先和当代 $\pi$ 偏低、常伴正常或偏低 $d_{XY}$，极易造出假高 $F_{ST}$！ |
| **4. 适应性基因渗入（Adaptive Introgression）** | 受渗入群局部升高 | 渗入供体间骤降 | 对非供体升高、对供体**显著谷底** | 大段高异质性外源单倍型跨种或跨群迁入，形成清晰的低 $d_{XY}$ 槽谷 |

> **一句话实战口诀**：看到高 $F_{ST}$ 区域先看一眼同一窗口的 `dXY` 和 `pi`——如果 `pi` 已经跌成谷底、同时 `dXY` 也跟着明显偏低，那多半只是着丝粒或高基因密度区的**背景选择 / 低重组假象**，切忌闭眼当成正选择高峰写进摘要！

---

## 3. 亲缘关系：`IBS`、`IBD` 与基因组关系矩阵（`GRM`）

当视角从“群体之间”切回到“**样本两两之间**”，我们常用三种彼此相关却又尺度完全不同的关系指标（详见 [亲缘关系 IBS、IBD 与 GRM](../关键词库/群体遗传与选择/亲缘关系IBS_IBD与GRM.md)）：

1. **`IBS`（Identity by State，状态相同） vs `IBD`（Identity by Descent，同祖同源）**：
   * 两个陌生人在高频 SNP 位点上都测出 `A`，这叫 **IBS**（状态凑巧一致），不代表近亲；
   * 只有当这两条 `A` 拷贝能够沿着明确的家系或近期共同祖先追溯到**同一份原始物理拷贝**（表现为跨过数百 kb～数 Mb 毫无断裂的连续共享片段）时，才叫 **IBD**。
2. **亲缘系数 $\phi_{ij}$ 与加性关系矩阵 $A$**：
   * $\phi_{ij}$（Kinship）指分别从个体 $i$、$j$ 随机抽取一份等位拷贝恰好 **IBD** 的概率；理想无近交谱系加性关系满足 $A_{ij} = 2\phi_{ij}$、对角线 $A_{ii} = 1 + F_i$；
   * **结构细节盲区**：无近交下，**亲子（Parent–Offspring）**与**全同胞（Full Siblings）**的期望加性关系同为 `0.5`（$\phi=0.25$），但亲子在几乎所有常染色体位点上**恒定共享 1 条（IBD1=100%）**；全同胞则在全基因组呈马赛克分布——四分之一区域共享 2 条（IBD2）、一半共享 1 条（IBD1）、四分之一完全不共享（IBD0）。在 `plink2 --make-king` 的输出中，`IBS0` 表示两位点出现相反纯合的观测比例（它是 `IBD0` 的高信息代理而非字面上的 `IBD0` 本身），实际分离清晰度也受信息量与分型误差影响。
3. **`VanRaden GRM` 中的“负亲缘值”与算法实现差异**：
   用二倍体中心化矩阵 $M_{ij} = m_{ij} - 2p_j$ 构造经典 VanRaden 第一型基因组关系矩阵：

   $$
   G = \frac{M M^\top}{\sum_j 2p_j(1-p_j)}.
   $$

   由于每个位点都减去了群体均值 $2p_j$，若某两只个体相对群体平均中心偏向相反方向（一个多携 `ALT`、一个多携 `REF`），点积均值就会得出 **`G_{ij} < 0`**！这只是相对于当前参考群体基线的相对协方差，**绝不能当作概率理解或误判“存在负血缘”**。实操中请注意 `plink2 --make-grm-list` 默认按每个位点独立方差标准化（等同 Yang/GCTA 风格 $ZZ^\top/m$，非全位点杂合度统一求和分母）；而当样本存在强烈混合群体结构时，应优先使用**不依赖全群频率前提的 `KING-robust` 估计量**（Manichaikul et al., 2010）筛除近亲。

---

## 4. 连续纯合片段（`ROH`）与近交系数 $F_{\text{ROH}}$

如果一个个体在一段长达数百万碱基的染色体区间上，几乎没有任何杂合位点（连续出现大段 `0/0` 或 `1/1`），这段区域通常就是父母双方各自携带同一祖先碎片碰在一起形成纯合的**连续纯合片段（Runs of Homozygosity, ROH）**（详见 [连续纯合片段 ROH 与 FROH](../关键词库/群体遗传与选择/连续纯合片段ROH与FROH.md)）。

![IBD共享模式及ROH共祖长度与重叠区间合并图](assets/02-04-ibd-grm-and-roh-coalescence.svg)

### 4.1 为什么 ROH 长度能给近交“定年代”？

因为每一代减数分裂都会通过重组随机切断祖先留下的连续单倍型块。若个体父母的共同祖先位于距今 $g$ 代前，理论期望每段 ROH 的遗传长度约为：

$$
\mathrm{E}[L_{\text{ROH}}] \approx \frac{100}{2g}\;\text{cM}.
$$

* **长片段 ROH（如在 `1 cM/Mb` 近似下 `> 8–10 Mb`）**：大致对应近 $5\text{–}6.25$ 代（表兄妹、叔侄或近亲配对），反映**近期严重近交**——最容易把隐藏隐性致病/有害纯合突变直接暴露出来（注意不同物种 cM/Mb 不同，须换回物种遗传图距）；
* **短片段 ROH（例如 `0.5–2 Mb`）**：对应几十至上百代前，反映**古老群体的历史瓶颈或有效群体大小偏小**。

### 4.2 计算 $F_{\text{ROH}}$ 的三大数学与区间坑

个体全基因组 ROH 近交系数定义为 $F_{\text{ROH}} = \frac{\sum L_{\text{ROH}}}{L_{\text{autosome}}}$，手算与写脚本极易在三个地方翻车：
1. **区间重叠重复累加坑**：有时不同算法输出或融合多轮参数后出现重叠片段——设 1 号染色体一段 `10 Mb` 可评估区域上给出 `[1, 4)`、`[3, 5)`、`[8, 9)` 三条记录。直接相加长度得出 `3 + 2 + 1 = 6 Mb`，**这是错的**！在按个体与染色体统一坐标、先与同一可调用掩膜取交集后再合并重叠区间的规范流程下，真实并集为 `[1, 5) ∪ [8, 9) = 4 + 1 = 5 Mb`，真正 $F_{\text{ROH}} = 5 / 10 = \mathbf{0.50}$；
2. **分母错误引入性染色体、组装 `N` 缺口与极低覆盖盲区**：$F_{\text{ROH}}$ 分母必须是**实际可调用、高质量检测常染色体总长度**（而非粗糙的基因组 fasta 总字节数），并且必须把半合子性染色体排除在外（如哺乳动物的雄性 XY 体系，以及**家鸡等鸟类的雌性 ZW 非同源区**，绝不能混入 ROH 检测！）；
3. **测序错误/分型伪杂合撕碎真 ROH**：实际重测序总有少量测序错误，哪怕真实的 10 Mb ROH 里也可能夹着一两个伪杂合。因此滑动窗口工具（如 `plink --homozyg`）允许设置极小的杂合容忍度（如 `--homozyg-window-het 1`），但也不能放得太松以致把本来不纯合的区域硬连成伪长段；或者改用基于基因型似然隐马尔可夫模型（HMM）且不受 LD 剪枝扭曲的 **`bcftools roh`**。

---

## 5. 实战工作流模板：`pixy`（$F_{ST}/d_{XY}$）、`plink2`（KING/GRM）与 `bcftools roh`

```bash
# 1. 使用第 01 篇保留了不变位点的 All-sites VCF，一次性无偏计算 10 kb 窗口 Hudson FST 与 dXY
#    注意：pixy 默认 --fst_type wc；为了得到 Hudson 估计量及跨窗汇总/PBS 所需的分子分母组件，须显式加 --fst_type hudson --fst_components！
pixy --stats pi fst dxy \
  --vcf cohort.allsites.clean.vcf.gz \
  --populations populations.txt \
  --fst_type hudson --fst_components \
  --window_size 10000 \
  --n_cores 8 \
  --output_folder results/pixy_div
# 注意：跨非重叠多窗口汇总时应分别加总 hudson_fst_num 与 hudson_fst_den 后相除（不要用 avg_hudson_fst 直接求平均，更不要把负值截零）；
# π 与 dXY 的聚合分母则是各窗口非缺失有效配对数（count_comparisons）！

# 2. 亲缘与 GRM 计算（非人模式常染色体需配合真实组装声明 --chr-set，例 --chr-set 38）
plink2 --bfile results/cohort.for_structure \
  --make-king-table \
  --out results/cohort_king
# 经验阈值判别：>0.354 同卵/重复样本；[0.177, 0.354] 一级亲属（结合极低 IBS0 代理辅助拆分亲子与全同胞）；
# [0.0884, 0.177) 二级亲属；[0.0442, 0.0884) 三级亲属

# 构造标准化 GRM（plink2 --make-grm-list 默认逐位点方差标准化，供混合模型 GWAS LMM 使用，通常不做太狠的 LD 剪枝）
plink2 --vcf cohort.variants.clean.vcf.gz \
  --autosome --maf 0.01 --geno 0.1 \
  --make-grm-list \
  --out results/cohort_grm

# 3. 使用 bcftools roh（隐马尔可夫似然法）与 plink 经典滑窗法做 ROH 互验
# 3a. bcftools roh：用 -R autosomes.bed 明确指定常染色体白名单（不要用不严谨的 CHR~"X|Y|Z|W|MT" 表达式！）；
#     重要区分：使用 PL 基因型似然路线时，【绝对不要加 -G30】（-G30 会明确忽略 PL 而只用硬 GT！）；且须事先经 +fill-tags 提供群体准确 AF（--AF-dflt 仅在无 AF 时兜底）
bcftools roh -R autosomes.bed -O r \
  cohort.variants.clean.vcf.gz > results/cohort.bcftools_roh.txt
# 对每个体与常染色体先取与可调用掩膜交集、筛选高区间质量分数（该列是 HMM 区间 Phred 质量，非单基因型 GQ）及长度阈值，再合并重叠区间后除以可评估常染色体总长

# 3b. plink --homozyg 传统滑窗法（同样严禁先 LD 剪枝，非人物种按需加 --chr-set，并注意检查 SNP 密度）
plink --bfile results/cohort.qc_autosome \
  --homozyg --homozyg-snp 50 --homozyg-kb 1000 \
  --homozyg-density 50 --homozyg-gap 1000 \
  --homozyg-window-snp 50 --homozyg-window-het 1 --homozyg-window-missing 5 \
  --out results/cohort_plink_roh
```

至此，我们已经能够精准量化“哪两个群分化有多大、两个体近不近亲”。下一步自然而然走向演化生物学最激动人心的问题：**在全基因组成千上万个中性的漂变背景窗口里，究竟哪些局部区段经历了真实的正向自然选择或人工驯化选择？** 我们将在第 05 篇与第 06 篇展开全谱系选择扫描。

---

## 6. 配套关键词与参考文献

### 本篇关联关键词卡片
* **群体遗传基础（本篇新增）**：[群体分化指数 FST 与 dXY](../关键词库/群体遗传与选择/群体分化指数FST与dXY.md) · [亲缘关系 IBS、IBD 与 GRM](../关键词库/群体遗传与选择/亲缘关系IBS_IBD与GRM.md) · [连续纯合片段 ROH 与 FROH](../关键词库/群体遗传与选择/连续纯合片段ROH与FROH.md)
* **前序与衔接**：[核苷酸多样性 $\pi$ 与 Watterson $\theta_W$](../关键词库/群体遗传与选择/核苷酸多样性pi与Watterson_theta.md) · [主成分分析 PCA 与参考投影](../关键词库/群体遗传与选择/主成分分析PCA与参考投影.md)

### 参考文献
1. **Bhatia G, Patterson N, Sankararaman S, Price AL (2013).** *Estimating and interpreting FST: the impact of rare variants.* Genome Research 23(9):1514–1521. DOI: [10.1101/gr.154831.113](https://doi.org/10.1101/gr.154831.113)
2. **Cruickshank TE & Hahn MW (2014).** *Reanalysis suggests that genomic islands of speciation are due to reduced diversity, not reduced gene flow.* Molecular Ecology 23(13):3133–3157. DOI: [10.1111/mec.12796](https://doi.org/10.1111/mec.12796)
3. **Manichaikul A, Mychaleckyj JC, Rich SS, Daly K, Sale M, Chen WM (2010).** *Robust relationship inference in genome-wide association studies.* Bioinformatics 26(22):2867–2873. DOI: [10.1093/bioinformatics/btq559](https://doi.org/10.1093/bioinformatics/btq559)
4. **Ceballos FC, Joshi PK, Clark DW, Ramsay M, Wilson JF (2018).** *Runs of homozygosity: windows into population history and trait architecture.* Nature Reviews Genetics 19(4):220–234. DOI: [10.1038/nrg.2017.109](https://doi.org/10.1038/nrg.2017.109)
5. **Korunes KL & Samuk K (2021).** *pixy: Unbiased estimation of nucleotide diversity and divergence in the presence of missing data.* Molecular Ecology Resources 21(4):1359–1368.
6. **官方工具与规范**：[pixy FST & dXY Output](https://pixy.readthedocs.io/en/latest/output.html) · [PLINK 2 Distance & KING](https://www.cog-genomics.org/plink/2.0/distance) · [bcftools roh Manual](https://samtools.github.io/bcftools/bcftools.html#roh)
