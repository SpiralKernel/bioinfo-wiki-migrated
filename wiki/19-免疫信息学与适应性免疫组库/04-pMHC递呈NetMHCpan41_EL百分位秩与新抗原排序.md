---
title: "pMHC 递呈预测：NetMHCpan-4.1 EL %Rank 与新抗原排序"
topic: "19-免疫信息学与适应性免疫组库"
updated: "2026-12-20"
---

# `04｜pMHC` 递呈预测：`NetMHCpan-4.1` `EL %Rank` 与新抗原排序

> **本篇定位**：知道肿瘤里切出了一段突变 `9-mer / 10-mer` 氨基酸肽段，并不意味着免疫系统的 `CD8+` 杀伤 T 细胞就真能在肿瘤细胞表面“看得见它”！那条肽段必须先扛得住细胞内蛋白酶体切割、`TAP` 转运入内质网、稳稳嵌进病人自有的 `HLA` 沟槽并成功呈递出细胞膜！本篇打通现代递呈金标 **`NetMHCpan-4.1`** 的核心进化：**为什么必须淘汰旧时代的“绝对 `IC50 < 500 nM`”、改投靠“质谱天然洗脱配体（`EL`）百分位秩（`EL %Rank`）”**。

---

## 一、`NetMHCpan-4.1`（Reynisson 等, *NAR* 2020）：从 `BA` 体外亲和力到 `EL` 质谱自然洗脱配体

2020 年 **Morten Nielsen 团队（Reynisson 等, *Nucleic Acids Research* 2020）** 将 **`NetMHCpan-4.1`**（Class I 8–14 mer）与 **`NetMHCIIpan-4.0`**（Class II 15 mer）带入质谱组学驱动的全新精度时代（图 19-04-1）：

![NetMHCpan 4.1核心革命：融合体外结合亲和力BA与质谱实测天然洗脱配体EL经NNAlign_MA反卷积打破单一IC50盲区](assets/19-04-netmhcpan41-ba-vs-el-architecture.svg)

1. **老派 `BA`（Binding Affinity，体外亲和力）的盲区**：
   * 过去算法纯靠人工拿化学合成纯多肽去跟纯化 `MHC` 在试管里滴定测结合常数 $K_d / \text{IC}_{50}$；但这彻底无视了活体细胞内的真实上游筛选瓶颈——许多体外看似结合力很强的肽段，在细胞里根本过不了 **蛋白酶体（Proteasome）切割与 `TAP` 泵转运入腔门槛**，或者极易被内质网修剪酶切毁，压根从未上过细胞表面！
2. **`EL`（Mass Spectrometry Eluted Ligands）+ `NNAlign_MA` 反卷积飞跃**：
   * 借助高灵敏免疫肽组质谱直接把活细胞膜上的 `pMHC` 复合体拽下来洗脱测出真正被端到膜外“呈给 T 细胞看”的天然内源配体序列！
   * 虽然细胞同时表达 `6` 个不同 `HLA Class I` 等位基因使洗脱液呈多等位混合（Multi-Allelic, MA），`NNAlign_MA` 通过自迭代基序反卷积把混样洗脱肽精确分配归回各自真正的亲本 `HLA` 锚口袋——使 **`NetMHCpan-4.1` 的 `EL` 得分直接隐式学全了“蛋白酶体酶切 + TAP 运输 + MHC 结合稳定 + 膜表面展示”整套活体呈递概率**！

---

## 二、为什么必须看 **`Percentile Rank（%Rank）`**，绝不可死卡单一 `IC50 < 500 nM`？

哪怕同样输入到打分软件里，为什么经验丰富的免疫生信工程师死守 **`EL %Rank`** 而绝不用原始打分分数或老套的 `IC50` 绝对浓度死线？（图 19-04-2）：

![为什么Percentile Rank比绝对IC50更公平：不同HLA等位天然分数基线分布截然不同且标准阈值定义为强结合0.5%弱结合2.0%](assets/19-04-percentile-rank-vs-ic50-bias.svg)

1. **不同 `HLA` 等位基因的原始结合尺标完全不平等！**
   * 某些热门等位基因如 `HLA-A*02:01` 本身物理沟槽极具宽容粘性，随机抓一把垃圾人源肽去测都能有大片落在 `< 200 nM`；相反如 `HLA-B*27:05` 或某些稀有亚型极其挑剔，哪怕真实在临床上猛烈触发杀伤反应的顶级天然抗原肽也往往测出来是 `800–1,200 nM`！
   * 如果一刀切死 `IC50 < 500 nM`，所有结果表都会被少数“宽容泛粘性 `HLA`”的假阳性挤满，把真正激活 `B` 位点呈递的稀有真抗原全部漏杀！
2. **`%Rank` 归一化标尺与全球通用金线**：
   * 针对病人特定的每一个 `HLA` 等位基因，`NetMHCpan-4.1` 先拿着数十万条自然随机参考肽算好它的独属分布背景池，输出目标突变肽在该特定等位池里排在前百分之几的 **`Percentile Rank`**（数字越低越强！）：
   * **强呈递结合（`Strong Binder`）**：**`EL %Rank ≤ 0.5%`**（有时极其严格试验取 **`≤ 0.5%`**）。
   * **弱/中呈递结合（`Weak Binder`）**：**`0.5% < EL %Rank ≤ 2.0%`**。
   * 超过 **`2.0%`** 的突变肽段通常极少能稳定呈现在活细胞表面供 `CD8+` T 细胞捕获识别。

---

## 三、新抗原排序核心修正：`DAI` 差亲和指数（`Mutant vs Wild-type`）避开中枢耐受

就算某段含突变肽 `EL %Rank = 0.2%` 极度稳固地呈递在肿瘤表面——它就一定能叫醒 T 细胞去砍肿瘤吗？**不一定！如果与它一模一样、仅差 1 颗氨基酸的“未突变野生型正常肽（Wild-type）”原本也在健康人体所有细胞膜上以 `0.25%` 的同样超强力度长期递呈展示着呢？**（图 19-04-3）：

![新抗原差亲和指数DAI与锚定位置替换vsTCR朝向位点替换：决定是否逃脱胸腺中枢耐受筛选](assets/19-04-dai-mutant-vs-wildtype-anchors.svg)

1. **胸腺中枢耐受（Central Tolerance）黑洞**：
   * 当该野生型正常多肽一直在大摇大摆呈现于胸腺上皮，且突变发生的氨基酸位置恰巧藏在紧紧扎进 `HLA` 沟槽底部的第 2 位（`P2`）或末端（`P9`）“**锚定残基（Anchor Position）**”，反倒面向 T 细胞受体 `TCR` 露在外面的中间 `P4–P8` 氨基酸完全和正常野生型分毫不差时——
   * 只要野生型本来就已经粘得挺紧（`WT %Rank` 也很小），能干掉这个构象的 `T` 细胞早就已经在发育期胸腺阴性选择中全数被自杀清除掉了！
2. **两大破局优选指标**：
   * **锚定位点新获亲和（High `DAI`, Differential Agretopicity Index）**：计算 $\text{DAI} = \text{Score}_{\text{WT}} - \text{Score}_{\text{MT}}$（或比值 $\text{Rank}_{\text{WT}} / \text{Rank}_{\text{MT}}$）：偏好突变前 `WT` 根本挂不上 `HLA`（如 `WT %Rank > 10%`），因突发点突变制造了全新锚点才令 `MT %Rank` 陡降至 `< 0.5%`！由于 `WT` 从未亮过相，免疫库毫无中枢耐受！
   * **朝向表面非锚定突变**：即使 `WT` 也能呈递，但若突变恰好落在正中央外凸朝向 `TCR` 接触区（如 `P4–P7`），极易诱发超高特异性精准识别而避开正常组织误伤（搭配 `Prime / deepHLApan / MixMHCpred` 综合评分排序）。

---

## 四、数学直观：为什么 `EL %Rank` 能消除等位基因间“尺标失衡”以及 `DAI` 如何反映新获结合力？

设某个 `9-mer` 候选题肽 $p$ 在特定 `HLA-A*02:01` 模型上的原始亲和力或洗脱预测原始输出分值为 $s_A(p)$。因为每个 HLA 凹槽口袋疏水性分布截然不同，同一绝对数值在另一挑剔等位基因 $B$ 处代表完全不同的物理意义。`NetMHCpan-4.1` 通过预设海量自然随机人体多肽测试集为每个等位 $a$ 分别构建背景经验累积分布 $F_a$，从而将其投影归一回统一的可比百分位秩：
$$\text{\%Rank}_a(p) = 100 \times \left(1 - F_a(s_a(p))\right)$$
如此一来，无论宽容的 `A*02:01` 还是严苛的 `B*27:05`，落入全人体自然肽 **`Top 0.5%`** 均代表同等级别强有力上膜呈递竞争胜出者！在此基础上计算突变体（`MT`）与同位置正常未突变对照肽（`WT`）的差亲和力指数 $\text{DAI} = \log_{10}(\text{IC}_{50}^{\text{WT}} / \text{IC}_{50}^{\text{MT}})$ 或 **$\text{\%Rank}_{\text{WT}} / \text{\%Rank}_{\text{MT}}$**：当 `WT %Rank = 18.0%`（原本毫无呈递、未经胸腺阴性清除）而 `MT %Rank = 0.15%` 时，比值高达 `120` 倍，代表全新制造出一枚突破中枢耐受的黄金靶点。

---

## 五、实战 CLI 代码：`NetMHCpan-4.1` + `NetMHCIIpan-4.0` 批预测与 `EL %Rank` 提取

```bash
# 1. 运行 NetMHCpan-4.1（输入包含 MT 与 WT 成对切片肽段的多肽 FASTA，默认输出包含 BA 与 EL %Rank）
netMHCpan \
  -p candidate_peptides_8_11mer.pep \
  -a HLA-A02:01,HLA-B07:02,HLA-C07:02 \
  -l 8,9,10,11 \
  -BA -xls -xlsfile netmhcpan_classI_res.xls

# 2. 同步补充 MHC Class II 预测（激发 CD4+ 辅助 T 细胞长期协同应答，主扫 15-mer 核心肽）
netMHCIIpan \
  -f candidate_peptides_25mer.fasta \
  -a DRB1_0101,DRB1_1501 \
  -length 15 \
  -BA -xls -xlsfile netmhcpan_classII_res.xls
```

```python
import pandas as pd

# 3. 按 EL %Rank <= 2.0%（强 <= 0.5%）联合野生型 WT %Rank 算 DAI 快速排优先级
df = pd.read_csv("paired_mt_wt_predictions.tsv", sep="\t")
df["DAI_ratio"] = df["WT_EL_Rank"] / df["MT_EL_Rank"].clip(lower=1e-4)
candidates = df[(df["MT_EL_Rank"] <= 2.0) & ((df["DAI_ratio"] >= 5.0) | (df["Mutation_Pos"].isin([4, 5, 6, 7])))]
print(candidates.sort_values(["MT_EL_Rank", "DAI_ratio"], ascending=[True, False]).head(20))
```

---

## 六、pMHC 递呈预测常见异常与误区诊断表

| 报错或异常筛选状况 | 底层原因 | 改进方案 |
|---|---|---|
| **候选中 `HLA-A*02:01` 的靶点数量占去全榜单 `85%`** | 代码沿用了旧款死阈值 `IC50 < 500 nM` 而非各等位公平的 `%Rank` 尺标 | 立刻废除绝对 `IC50` 硬线，全部切换至 **`EL %Rank ≤ 0.5%` / `≤ 2.0%`** 并确保已加载全部 `6` 条病人真实基因型 |
| **体外合成多肽亲和力极强，但肿瘤免疫肽组 MS 完全抓不到** | 过不了活体内部蛋白酶体切割位点或 `TAP` 泵运输瓶颈（老纯 `BA` 模型缺陷） | 切回 `NetMHCpan-4.1` 默认开启的 **`EL` 洗脱模型** 得分，或交叉叠加 `NetMHCstabpan` 检查膜半衰期 (`t1/2 > 1–2h`) |
| **未传入病人对应的正常 `WT` 配对肽，全部强新抗原打进小鼠引发自身反应/无效** | 未排查该 `MT` 肽其实在锚定部位之外与高频呈递 `WT` 完全一致（中枢耐受已清光相应 `T` 细胞） | 必须构建 `MT` 与 `WT` 滑动切片对照表联合过滤 **`DAI`** 及突变化位置是否背离锚基 `P2/P9` 面向 `TCR` |

---

## 关联关键词卡

* [抗原递呈NetMHCpan洗脱配体EL与亲和力BA](../关键词库/免疫信息学与免疫组库/抗原递呈NetMHCpan洗脱配体EL与亲和力BA.md)
* [MHC结合百分位秩PercentileRank强弱阈值](../关键词库/免疫信息学与免疫组库/MHC结合百分位秩PercentileRank强弱阈值.md)
* [新抗原差亲和指数DAI与MHC蛋白酶体加工](../关键词库/免疫信息学与免疫组库/新抗原差亲和指数DAI与MHC蛋白酶体加工.md)