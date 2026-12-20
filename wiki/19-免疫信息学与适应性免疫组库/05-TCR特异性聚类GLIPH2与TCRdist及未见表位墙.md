---
title: "TCR 特异性聚类 GLIPH2 与 TCRdist 及未见表位墙"
topic: "19-免疫信息学与适应性免疫组库"
updated: "2026-12-20"
---

# `05｜TCR` 特异性聚类 `GLIPH2` 与 `TCRdist` 及未见表位墙

> **本篇定位**：两个截然不同的病人感染同一株病毒或对抗同一款肿瘤新抗原时，他们的 T 细胞受体 `CDR3` 氨基酸序列往往并非一模一样“精准撞字（Public Exact Clone）”，却常在直接抓取抗原的核心口袋里露出极为相似的短小结构局部模体（Convergent Motif）！本篇解析如何靠 **`GLIPH2`** 与 **`TCRdist`** 从上百万条 `TCR` 里聚类挖掘共同识别同一表位的特异集群，并彻底戳破现代 **`AI TCR-pMHC` 深度学习模型面临的“未见新表位外推崩盘壁垒”**。

---

## 一、`GLIPH2`（Huang 等, *Nat Biotechnol* 2020）：把聚簇扩展到百万级临床 `TCRβ`

2017 年 Mark Davis 团队提出 `GLIPH`（Grouping of Lymphocyte Interactions by Paratope Hotspots）验证了“序列不完全一致但共享局部或全局相似的 TCR 大多盯着同一个表位”；2020 年 Huang 等发布全新 **`GLIPH2`**（*Nature Biotechnology* 2020），将算力吞吐推升至 **数百万条人类/小鼠 `TCRβ` 级尺度**（图 19-05-1）：

![GLIPH2百万级TCR特异性聚类引擎：并行挖掘局部3-4 aa高富集短模体与全局相似结合HLA限制检验](assets/19-05-gliph2-local-global-clustering.svg)

1. **双路并进聚类算法架构**：
   * **局部模体聚簇（`Local Convergence / Motifs`）**：抽出所有等长或邻近区间的 `CDR3β` 核心区，穷举扫描长度为 **`2–4`（最常 `3–4 aa`）连续短模体（`k-mers`）**；最关键的是与庞大幼稚未受刺激参考库（Naive Repertoire Background）进行 Fisher 精确检验对比——**只把那些远超背景随机偶发概率的过度富集（Over-represented）热模体簇连进特异性集群**！
   * **全局相似聚簇（`Global Similarity`）**：同长度且仅相差 `1–2` 个理化性质相近置换（且常伴相同 `V` 基因用法）的长片段聚类成集群。
2. **联动宿主 `HLA` 统计共现归因（推断受哪条 `HLA` 限制！）**：
   * 如果聚类出来的某簇 30 条高度相像 `TCR`，竟 `90%` 都来自队列里携带 `HLA-DRB1*15:01` 的肺结核或自免患者——`GLIPH2` 无需提前知道抗原到底长啥样，直接利用群组 `HLA` 富集得分把这簇细胞受哪条特异性 `HLA` 呈递给推算锁定出来！

---

## 二、`TCRdist / tcrdist3`（Dash 等 2017 / Mayer-Blackwell 2021）：跨越 `CDR1/2/3` 全界面的几何度量

与 `GLIPH2` 擅长从海量单链中靠 `k-mer` 模体极速撒网不同，**`TCRdist`（及其现代高速 Python 升级版 `tcrdist3`）** 更注重完整的免疫接触面结构精细距度量（图 19-05-2）：

![TCRdist与tcrdist3结构距度量原理：同时考量接触MHC的CDR1/2环与加权3倍直击多肽的CDR3环生成元克隆型](assets/19-05-tcrdist-cdr123-metaclonotype.svg)

1. **全界协同权重距离算法（Weighted BLOSUM Distance）**：
   * 除了高度多变的 **`CDR3` 环（赋予 `3×` 更高权重，因它直接伸进沟槽死盯变异多肽表位）**，`TCRdist` 同时把决定与 `MHC` 螺旋骨架侧壁接触停靠姿态的 **`CDR1`、`CDR2` 及 `CDR2.5` 环**全部纳入考量，通过错位惩罚的氨基酸替换相似矩（`BLOSUM62` 变体）算出任意两条单链或配对 `α+β` 之间的连续精准结构距离分。
2. **定义跨个体可复用的“元克隆型（`Meta-clonotypes`）”**：
   * 以背景假阳性率（例如 `< 10^-5` 偶遇率）为半径划出紧密聚拢高保真邻域簇并生成自适应正则锚点，用于在独立患者新队列上灵敏检测是否存在同类特异性 T 细胞扩增！

---

## 三、深度预警：`TCR–pMHC` 大模型跨新表位泛化死墙（Unseen Epitope Barrier）

近几年海量论文宣称“用 Transformer 或图神经网络直接拿氨基酸序列预测任意全新 `TCR` 会不会结合任意未知肿瘤新抗原肽 `pMHC`，测试集 `AUC` 高达 `0.95`！”——**几乎所有公开独立基准均在无情打脸（Grazioli 等 *Brief Bioinform* 2022; Weber 等）**（图 19-05-3）：

![TCR-pMHC机器学习的“随机分裂数据泄漏AUC 0.95假象”vs严格按未见表位Split后性能骤跌至~0.55随机线](assets/19-05-tcr-pmhc-unseen-epitope-wall.svg)

1. **真凶：训练集 vs 测试集划分错配导致“极少量已知病毒表位记忆泄漏”！**
   * 全球数据库（`VDJdb / McPAS / IEDB`）里超过 90% 的已知正样本都紧紧堆在寥寥几十个极其热门的病毒经典多肽上（如 `GILGFVFTL` 流感 M1、`NLVPMVATV` CMV 等）。
   * 若草率拿全部正负样本 **按随机行划分（Random Split）80/20**，同一条热门表位及其高度相似亲属同时出现在训练集与测试集——大模型压根没学会任何物理化学“锁与钥匙识别原理”，它只是死记硬背住了“长成某模体的 TCR 多半就对应这熟人肽段”，轻易刷出虚高 `AUC 0.95`！
2. **一旦严格执行 **`Unseen-Epitope Hard Split`**（测试集全是训练从未见过的全新癌症表位）**：
   * 所有纯序列模型得分集体断崖式坠落到 **`AUC ~ 0.50–0.62` 接近掷硬币基线**！
   * **科研实战防坑线**：现阶段面对真正从未写进数据库的全新肿瘤突变表位，**切勿拿任何通用黑盒 AI `TCR-pMHC` 序列打分直接替代实验验证**；当前最扎实可靠的方法仍是通过高特异单细胞抗原多聚体捕获（`dCODE Dextramer / Tetramer`）、共培养激活流式或对已验证公共表位运行 **`GLIPH2 / TCRdist3`** 近邻追踪！

---

## 四、数学直观：为什么 `TCRdist` 赋 `CDR3` 三倍权重且 `tcrdist3` 要求背景假阳性 `< 10⁻⁵`？

两株能锚定同一呈递复合物 `pMHC` 的 `TCR` 在立体空间各环职责高度分化：`CDR1`、`CDR2` 与 `CDR2.5`（直接决定于所取种系 `V` 基因）主要斜靠在相对固定的 `HLA` $\alpha_1/\alpha_2$ 侧壁螺旋停泊停靠，而高度随机重排的 `CDR3` 环伸向中央极度多变的表位凸起表面。`TCRdist` 将任意两条序列 $t_1, t_2$ 的综合空间几何结构距定义为对齐置换矩阵罚分之和：
$$d(t_1, t_2) = d_{\text{BLOSUM}}(\text{CDR1}) + d_{\text{BLOSUM}}(\text{CDR2}) + d_{\text{BLOSUM}}(\text{CDR2.5}) + \mathbf{3} \times d_{\text{BLOSUM}}(\text{CDR3})$$
因为单条样本往往塞进上万至数十万个毫无关系的背景旁观克隆，若在聚拢“元克隆型（`Meta-clonotypes`）”时半径划得过宽，随机碰撞概率上升至 `1%` 就足以涌入上千条假匹配噪音！`tcrdist3` 为每一簇质心构建由 V(D)J 生成模型模拟出百万量级合成背景参考库，精准收缩各半径直把背景偶遇概率控制在 **`< 10⁻⁵`（十万分之一假阳）** 以内！

---

## 五、实战代码流程：`GLIPH2` 百万级聚簇与 `Python tcrdist3` 元克隆型校准

```bash
# 1. GLIPH2：对大队列 TCRβ CDR3b + V/J + 病人 HLA 共现矩阵执行超高速汇聚聚簇
cat << 'EOF' > gliph2_params.txt
out_prefix=cohort_gliph2
cdr3_file=cohort_trb_input.txt
hla_file=cohort_patient_hla.txt
refer_file=human_v2.0/ref_CD48_v2.0.txt
v_usage_freq_file=human_v2.0/ref_V_CD48_v2.0.txt
cdr3_length_freq_file=human_v2.0/ref_L_CD48_v2.0.txt
local_min_pvalue=0.001
p_depth=1000
global_convergence_cutoff=1
EOF
./irtools.centos -c gliph2_params.txt
```

```python
# 2. Python tcrdist3：计算配对 α+β 结构距并在合成背景校准 FPR < 1e-5 发现 Meta-clonotypes
import pandas as pd
from tcrdist.repertoire import TCRrep
from tcrdist.background import get_stratified_gene_usage_frequency, make_olga_background

df = pd.read_csv("paired_ab_antigen_specific.csv") # 含 cdr3_a_aa, v_a_gene, j_a_gene, cdr3_b_aa, v_b_gene, j_b_gene
tr = TCRrep(cell_df=df, organism="human", chains=["alpha", "beta"], compute_distances=True)
# 构建 V/J 等权分层背景库计算每个中心质点在 < 1e-5 背景误报率下的安全元克隆正则半径！
bg_df = make_olga_background(organism="human", chain="beta", n_samples=500000)
```

---

## 六、TCR 特异性聚簇与 AI 外推预测排障表

| 异常表现 | 底层机制解释 | 核查与处理方案 |
|---|---|---|
| **某个 `AI TCR-pMHC` 模型随机切分 `AUC = 0.94`，实际验证新抗原阳性率接近零** | 典型 **`Random Split` 表位记忆泄漏**：数据库 90% 样品集中在少数熟脸病毒，新肿瘤多肽全在 `Unseen` 领域 | 复核训练切分标准；若必须按序列预测未知新表位，切回实验多聚体分选，绝不拿序列 AI 打分作唯一入组门槛 |
| **`GLIPH2` 聚出了一个极大聚类簇，却发现跟任何临床表型或 HLA 全不关联** | 未指定匹配宿主物种与链（CD4/CD8）的高精确幼稚参考背景库，导致高频公共普通结构模体虚高显著 | 核查 `refer_file` 是否对准同物种同 T 细胞亚群；优先筛查伴有 `Clonal Expansion > 1` 且 `HLA` 统计共现得分显著的聚簇 |
| **`tcrdist3` 跨患者搜索仅拿单条 $\beta$ 链匹配到的克隆型验证无效** | 缺失配对 $\alpha$ 链结构限制造成不同骨架配错了另一半，仍留少量无关旁观重合 | 尽量基于 `10x scVDJ` 提供的 **完整双链 `α + β` 元克隆型** 定位特异性，或严苛下调半径界至 `< 10⁻⁶` |

---

## 关联关键词卡

* [TCR特异性聚簇GLIPH2局部模体与百万级扩展](../关键词库/免疫信息学与免疫组库/TCR特异性聚簇GLIPH2局部模体与百万级扩展.md)
* [TCR结构距离TCRdist与CDR123元克隆型](../关键词库/免疫信息学与免疫组库/TCR结构距离TCRdist与CDR123元克隆型.md)
* [TCR_pMHC深度学习未见新表位泛化陷阱](../关键词库/免疫信息学与免疫组库/TCR_pMHC深度学习未见新表位泛化陷阱.md)