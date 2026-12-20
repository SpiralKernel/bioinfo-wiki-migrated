# 03｜RNA 语言模型、剪接调控与结构预测：`SpliceAI` 与 `RiNALMo`

> **本篇定位**：RNA 既能像 DNA 一样携带一维剪接与翻译密码，又会像蛋白质一样自发折叠成复杂二级与三维发夹/假结结构。本篇剖析序列大模型向 RNA 领域迁移时的两大核心主线：**以 `SpliceAI / Pangolin` 为代表的大感受野隐匿剪接位点突变解析**，以及 **以 `RNA-FM / RiNALMo` 为代表的自监督 RNA 语言模型如何应对“仅 4 种碱基、信息熵极低”引发的伪共变难题**。
>
> **前置衔接**：外显子差异剪接定量（`rMATS` PSI）与等位特异剪接详见[专题七第 02 篇](../07-转录调控网络剪接与因果推断/02-可变剪接定量rMATS与等位特异表达ASE.md)；蛋白与 RNA 同源语言共变思想对比可参看[专题八第 03 篇](../08-蛋白质结构预测与功能设计/03-蛋白语言模型ESM与百万级结构检索Foldseek.md)。

---

## 一、万碱基级剪接解码：`SpliceAI` 与组织特异模型 `Pangolin`

经典遗传学曾只盯紧内含子交界的典型 `GT-AG` 二核苷酸剪接位点，然而临床遗传病中大量深藏在内含子中间或外显子内部的隐匿剪接突变（Cryptic splicing）离真实边界往往隔着数百上千个碱基！

`SpliceAI`（Jaganathan 等, *Cell*, 2019）与后继模型 `Pangolin`（Zeng & Li, *Genome Biol*, 2022）通过多层空洞残差卷积（Dilated ResNet）高效扫掠极宽侧翼基因上下文，直接从裸露前体 mRNA（pre-mRNA）序列读取剪接决定权（图 11-03-1）：

![SpliceAI 10000nt大感受野上下文预测与Pangolin组织特异剪接对比](assets/11-03-spliceai-10kb-context-and-pangolin.svg)

| 维度 | `SpliceAI`（Illumina, *Cell* 2019） | `Pangolin`（Zeng & Li, *Genome Biol* 2022） |
|---|---|---|
| **有效上下文感受野** | **上下游各 `±5,000 nt`，合计 `10,000 nt` 侧翼视野**（提供 `80 nt / 400 nt / 2,000 nt / 10,000 nt` 四档增量模型集成） | 同样利用 **`10,000 nt`** 大上下文并纳入哺乳动物跨物种进化基因组联合预训练 |
| **输出语义差异** | 输出通用剪接供体/受体概率改变值（$\Delta\text{Score} \in [0, 1]$：Donor Gain/Loss、Acceptor Gain/Loss） | 不止于通用二分类！同时输出**心脏、肝脏、大脑、睾丸 `4` 种主要组织的特异剪接使用率变化** |
| **工程避坑要点** | 注意模型不认识基因组参考转录本自身剪接抑制因子时空变化；**深内含子高 $\Delta\text{Score}$ 位点常见低剪接比例需结合临床致病门槛**（如常规 $\ge 0.2$ 高召回 / $\ge 0.5$ 高精度 / $\ge 0.8$ 强致病经验分层） | 对脑或心肌特异外显子疾病优先评估 `Pangolin` 对应组织分枝得分，但罕见外周血不可直接得出的脑特异亚型仍需验证 |

---

## 二、为什么 RNA 语言模型比蛋白 `ESM` 更难训练？信息熵与共变陷阱

当科学家模仿蛋白质 `ESM` 拿海量非编码 RNA 序列（来自 `RNAcentral` 等数千万条未注释序列）跑掩码语言模型（MLM）构建 **`RNA-FM`**（Chen 等, 2022）与当今代表作 **`RiNALMo`**（Penić 等, *Nat Commun*, 2025, 参数达 `650M` 量级）时，面临着一个深刻的物理数学瓶颈（图 11-03-2）：

![RNA 4字母低信息熵2bits与20种氨基酸4.32bits差异引发伪配对与RiNALMo跨家族泛化](assets/11-03-rna-language-models-entropy-and-rinalmo.svg)

1. **字母表熵塌缩（`2.00 bits` vs `4.32 bits`）与高随机配对率**：
   * 蛋白质由 `20` 种标准氨基酸组成，理论最大香农信息熵为 $\log_2(20) \approx \mathbf{4.32\text{ bits}}$；而任意两个氨基酸之间偶然互补结合的概率相对有限。
   * RNA 仅仅由 **`4`** 种核糖核苷酸（`A / U / G / C`）构成，信息熵暴跌一半以上至 $\log_2(4) = \mathbf{2.00\text{ bits}}$！更要命的是算上 `G–U` 摆动配对后，`4 × 4 = 16` 种碱基二元组里居然有 `6` 种（`AU, UA, GC, CG, GU, UG`，占比 **`37.5%`**！）天然就能凑成碱基氢键配对！这意味着随机乱排的 RNA 序列也会自发形成海量短发夹“背景配对”，**真实演化共变信号极易被同源家族记忆和高背景杂波淹没**。
2. **`RiNALMo`（2025）如何破局跨未见家族二级结构泛化**：
   早期许多端到端折叠网络只记住了已知 tRNA、rRNA 等训练集家族的固定折纸拓扑；一旦测试遇到全新发现的未知非编码 RNA 家族（Inter-family 切分），准确率即刻断崖式暴跌。`RiNALMo` 通过超大规模高质量多数据库去重预训练（覆盖千万级序列与多尺度旋转位置编码）提取出不依赖于家族背诵的普适物理碱基配对约束，显著拉高了跨未见 RNA 家族二级结构预测的精确率。

---

## 三、*In silico* 序列预测模型 vs `rMATS` 等实测转录组定量的边界划清

哪怕最顶尖的 `SpliceAI`、`Borzoi` 或 `RiNALMo` 在给定裸序列上给出极高的破坏或折叠评分，在实际生命体细胞内依然面对**三大仅靠序列看不到的变量**（图 11-03-3）：

![序列模型预测潜能 vs 细胞内表达与RBP实测rMATS边界对照](assets/11-03-in-silico-splicing-vs-experimental-rmats.svg)

1. **宿主基因在目标组织到底表达不表达？**
   序列层面算出来的剪接供体增益高分，如果该基因在该病人发病组织里由于启动子高度甲基化根本没有转录活性，那么突变带来的所谓“剪接改变”在体内影响几乎为零；
2. **反式剪接因子（RBP / SR 蛋白 / hnRNP）浓度剧变**：
   同一段 DNA 序列，在胚胎期高表达 `PTBP1` 和在成年神经元里高表达 `NOVA / RBFOX` 时，剪接选择完全两样。纯序列静态模型本身没有把患者细胞内动态表达的所有调控因子谱喂作上下文条件；
3. **无义介导的 mRNA 降解（NMD）清除假象**：
   如果突变真的制造出含提前终止密码子（PTC）的错误剪接体，很多转录本在体内刚一转录就被 NMD 机制瞬间消灭降解。导致拿患者真实 RNA-seq 跑 `rMATS`（见[专题七第 02 篇](../07-转录调控网络剪接与因果推断/02-可变剪接定量rMATS与等位特异表达ASE.md)）时几乎看不见该异常接头 read——此时应联合 **`SpliceAI` 序列警报 + 基因总表达量下降 / `WASP` 等位不平衡（ASE）** 或者使用 NMD 抑制剂（放线菌酮）做湿实验验证！

---

## 五、数理原理（字母熵差 `2.0 vs 4.32 bits`）与 `SpliceAI / Pangolin` CLI 实战

相比 20 种氨基酸具有理论最大单字母香农熵 $\log_2(20) \approx 4.32\text{ bits}$，4 种核糖核苷酸的单字熵仅 $\log_2(4) = \mathbf{2.00\text{ bits}}$，且 `6` 种常见配对（`A-U, U-A, G-C, C-G, G-U, U-G`）在 `4×4 = 16` 组合里占 **`37.5%`** 几率导致随机串极其容易碰撞出伪共变茎环，这是纯单家族统计配分比对远不如蛋白质直接（`RiNALMo` 靠海量跨家族非编码序列预训练破局）的信息论根源。

```bash
# 1. SpliceAI（基于 ±5,000 nt 即 10 kb 侧翼上下文预测深内含子隐匿剪接突变，-D 设为 500 捕获远端变化）
spliceai -I somatic_or_rare.vcf -O spliceai_annotated.vcf \
  -R GRCh38.fa -A grch38 -D 500

# 2. Pangolin（输出脑、心、肝、睾丸四组织特异性剪接获得/丢失 ΔScore）
pangolin -d 500 -c 1 -s 0 spliceai_annotated.vcf GRCh38.fa gencode.v44.db pangolin_out
```

| 剪接模型与实测矛盾 | 底层机制分析 | 排查方案 |
|---|---|---|
| **`SpliceAI ΔScore = 0.85` 高危报警，患者血液 `RNA-seq rMATS` 竟零异常接头** | ① 靶基因不在血液组织表达（`TPM ≈ 0`）；或 ② 产生 `PTC` 遭 `NMD` 迅速毁灭 | 检查目标受累组织表达及 `WASP ASE` 等位比例失衡；或对血液基因改查基因总体下调 |
| **短读长测序在深内含子 `> 1 kb` 报出候选却无从下手** | 旧剪接打分工具仅看拼接边界 `±20 bp` 完全盲视深内含子伪外显子激活 | 务必使用覆盖 `±5,000 nt` 感受野的 `SpliceAI / Pangolin` 配 `-D 500+` 参数 |

---

## 延伸阅读与参考文献

* **本篇新增关键词卡片**：
  * [剪接预测网络 SpliceAI 万碱基窗与 Pangolin 组织特异](../关键词库/生物大模型/剪接预测网络SpliceAI万碱基窗与Pangolin组织特异.md)
  * [RNA 语言模型 RiNALMo 与低字母熵共变瓶颈](../关键词库/生物大模型/RNA语言模型RiNALMo与低字母熵共变瓶颈.md)
  * [RNA 结构调控预测与湿实验 rMATS 边界对比](../关键词库/生物大模型/RNA结构调控预测与湿实验rMATS边界对比.md)
* **核心文献**：
  1. **Jaganathan K, Kyriazopoulou Panagiotopoulou S, McRae JF, et al. (2019).** *Predicting splicing from primary sequence with deep learning (SpliceAI).* Cell 176:535–548.
  2. **Zeng T, Li YI (2022).** *Predicting RNA splicing from DNA sequence using Pangolin.* Genome Biology 23:103.
  3. **Penić RJ, Vlašić T, Huber RG, Wan Y, Šikić M (2025).** *RiNALMo: general-purpose RNA language models can generalize well on structure prediction tasks.* Nature Communications 16:5671.
  4. **Chen J, Hu Z, Sun S, et al. (2022).** *Interpretable RNA Foundation Model from Unannotated Data for Highly Accurate RNA Structure and Function Predictions (RNA-FM).* arXiv:2204.00300.
