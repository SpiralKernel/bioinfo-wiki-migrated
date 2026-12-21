---
title: "深层突变扫描：DMS / MAVE、Enrich2 与 ACMG 临床校准"
topic: "20-CRISPR功能筛选与PerturbSeq"
updated: "2026-12-20"
---

# `05｜深层突变扫描`：`DMS / MAVE`、`Enrich2` 与 `ACMG` 临床校准

> **本篇定位**：全基因组 `CRISPR` 只能告诉我们“基因 `BRCA1` 重不重要”，但面对临床外显子测序每天报出的数万条意义未明错义变异（`VUS`, Variants of Uncertain Significance），医生更迫切需要知道“究竟 `BRCA1 p.C61G` 是彻底毁掉蛋白结构的致病突变，还是完全无害的多态性？”。**深层突变扫描（`DMS / MAVE`）**一次性把一个蛋白上成千上万个单点甚至双点全部造出来同池赛跑，是把生信打分推向真实医疗诊断的关键桥梁。

---

## 一、`DMS / MAVE` 饱和诱变设计、条形码配对与读出选择（图 20-05-1）

![DMS与MAVE饱和突变实验架构：NNK/NNS单密码子饱和突变建库、内源SGE同源替换与FACS分选/生长竞争两类表型映射](assets/20-05-dms-mave-saturating-mutagenesis-design.svg)

1. **高饱和单碱基全覆盖构建模式**
   * **外源 cDNA `ORF` 饱和库（`NNK` / `NNS` 或三碱基精密芯片合成池）**：一次性将目标蛋白长度 `300–500 aa` 每一个位点全部替换成其余 `19` 种氨基酸加终止密码子（规模约 `6,000–10,000` 个突变体）。常见通过短读 `Subassembly`（利用长随机条形码 `Barcode` 事先用长读/配对测序锚定全长 ORF 单突变映射表），后续选拔仅需低成本快扫条形码区域即可极高深度计数。
   * **内源饱和基因组编辑（`SGE`, Saturation Genome Editing — Findlay et al., *Nature* 2018）**：外源 cDNA 过表达不仅人工剂量畸高，还完全看不见内含子隐匿剪接位点损坏！利用 `CRISPR-Cas9 + ssODN/HDR` 供体池直接在原位染色体内源外显子上逐一替换出所有单碱基变化（`SNV`），连同剪接与转录稳定性全盘抓齐。
2. **两大表型分选读出通道与瓶颈警示**
   * **生存/生长竞速选择**：间隔 `T0 → T3 → T6 → T9` 连续多时间点取样；致命失活突变快速坠落。
   * **流式细胞荧光分选（`VAMP-seq / Sort-seq`）**：把靶蛋白接上 `GFP` 蛋白折叠稳定性或细胞表面抗体标记，依荧光强弱分进 **4–6 个离散灰度门（Bins）** 后各自测序还原均值适应度。无论何种架构，**同义突变（Synonymous）必须作为内置中性标准簇，无义早停（Nonsense）必须作为全失活基准锚点**！

---

## 二、`Enrich2` 多时间点加权最小二乘与随机效应整合（图 20-05-2）

![Enrich2统计精算流（Rubin 2017）：从各时间点比率算加权最小二乘斜率再跨独立重复做随机效应汇总，控制低计数采样方差陷阱](assets/20-05-enrich2-random-effects-wls-score.svg)

* **为什么绝不能偷懒只用“终末点 ÷ 起始点 `log2(T_end / T0)`”计算突变适应度？**
  1. 若某个严重致死突变在 `T1` 已经骤降并跌穿测序噪声底线，到了终末 `T3` 它早变成充满随机采样误差的 `0` 或 `1` 条读段；如果硬取两端对数，会把早死完的突变评分压瘪并剧烈放大分母误差；
  2. 如果两个突变各自只有 `10` 条读段和 `10,000` 条读段却碰巧比值同为 `-2.0`，前者的不确定性（方差）其实远远大于后者，必须靠**方差倒数加权**压缩它的权重！
* **`Enrich2`（Rubin et al., *Genome Biology* 2017）黄金双步统计引擎**：
  1. **层一（单个重复多时间点斜率回归）**：先把每个时间点各突变与野生型参考计数之比取对数比值 $M_{v,t} = \ln\frac{c_{v,t}+0.5}{c_{WT,t}+0.5} - \ln\frac{c_{v,0}+0.5}{c_{WT,0}+0.5}$，按照泊松采样方差 $\sigma^2_{v,t} \approx \frac{1}{c_{v,t}+0.5} + \frac{1}{c_{v,0}+0.5} + \dots$ 的倒数做 **加权最小二乘回归（`WLS`）**，稳定估出生长适应度斜率 $\hat{\beta}_{v,r}$ 与标准误；
  2. **层二（跨生物学重复的随机效应 Meta 汇总）**：多个独立生物学重复之间依然存在批次微小波动，采用 DerSimonian–Laird 随机效应模型算出联合分数 **`Score`** 与真正反映重复间异质性的 **`SE`**。

---

## 三、`ACMG/AMP` 临床诊断校准：`PS3 / BS3` 与 `OddsPath` 贝叶斯框架（图 20-05-3）

![ClinGen SVI功能证据临床校准框架（Brnich 2019）：经已知致病与良性基准变体实测Sensitivity/Specificity折算出OddsPath决定启用Supporting、Moderate抑或Strong](assets/20-05-acmg-ps3-bs3-oddspath-calibration.svg)

* **为什么不能看见某位点在实验室测出下降就直接给病人盖章 `ACMG PS3`（致病强证据）？**
  * 早期各实验室标准极端混乱，不同蛋白不同检测对“假阳性漏报”毫无定量底线。**ClinGen SVI 工作组（Brnich et al., *Genome Medicine* 2019）** 出台了不可逾越的硬性临床校准守则：
  1. 任何 `DMS / MAVE` 图谱想进临床判读流水线，必须先在自己的高通量体系内盲测一批提前从 `ClinVar / gnomAD` 筛选出来的独立 **验证控制集合（Validation Controls）**——包含足量确认致病/可能致病（`P/LP`）与确认良性/可能良性（`B/LB`）基准变异（按 ClinGen SVI 准则，在无更严谨统计分析时达到中等证据的基准要求为已知致病与良性对照**合计至少 `11` 个**；而要稳定支撑强证据 `Strong` 通常还需更大规模验证对照集）；
  2. 按实测图谱的“异常判别区间”和“正常判别区间”统计真实灵敏度与特异度，借助贝叶斯致病几率比公式（**`OddsPath`**）换算可承受的证据强度等级：
     * **`OddsPath > 18.7`** → 允许升级至最高级别 **`PS3_Strong`**；
     * **`4.3 < OddsPath ≤ 18.7`** → 仅允许降级付与 **`PS3_Moderate`**；
     * **`2.1 < OddsPath ≤ 4.3`** → 仅可赋予 **`PS3_Supporting`**；
     * **`0.48 ≤ OddsPath ≤ 2.1`** → 归入不确定灰区 **`Indeterminate`**（不授予 `PS3` 或 `BS3`）；
     * 良性证据 `BS3` 对应三档精确阈值：**`< 0.053` 为 `BS3_Strong`**、**`0.053 ≤ OddsPath < 0.23` 为 `BS3_Moderate`**、**`0.23 ≤ OddsPath < 0.48` 为 `BS3_Supporting`**！
  * 若一份高通量检测哪怕发了顶刊但连 `11` 个确认对照也没塞进去校验，临床准则只允许当个普通科学背景参考，**严禁赋予 `Strong` 临床权重**；且落在正负分布交界带上的模糊变异须明确划为灰区 **`Indeterminate`**，不授予 `PS3` 或 `BS3`。

---

## 四、数学推导：用贝叶斯公式从验证正负对照灵敏/特异度计算临床 `OddsPath`

ClinGen SVI（Brnich et al., 2019）规定不得用未经独立校准的实验室分值裁决病人变异；必须利用预先确认的已知致病对照总数 $N_{\text{P}}$（其中被测定正确判为功能异常数 $N_{\text{P,abn}}$）及良性对照总数 $N_{\text{B}}$（被误判成异常的假阳数 $N_{\text{B,abn}}$）构造功能测定作为似然证据的贝叶斯转换。设验证集自身先验致病比例 $P_{\text{prior}} = \frac{N_{\text{P}}}{N_{\text{P}} + N_{\text{B}}}$，当新测某变异表现为**功能异常**时，其后验致病几率条件比例为 $P_{\text{post}} = \frac{N_{\text{P,abn}}}{N_{\text{P,abn}} + N_{\text{B,abn}}}$（当零误判即 $N_{\text{B,abn}} = 0$ 时，按原论文保守惩罚规则假定存在 **`+1` 个误分类**，即令 $P_{\text{post}} = \frac{N_{\text{P,abn}}}{N_{\text{P,abn}} + 1}$ 防除以零溢出），从而直接推导临床功能异常证据奇数比 **`OddsPath`**:
$$\text{OddsPath}_{\text{abn}} = \frac{P_{\text{post}} \cdot (1 - P_{\text{prior}})}{(1 - P_{\text{post}}) \cdot P_{\text{prior}}}$$
**具体实算例题**：若某高质量 `BRCA1 SGE` 检测内置了 $20$ 个金标准致病突变（`19` 个判为异常，`1` 个落入灰区）与 $20$ 个金标准良性突变（`0` 个误判为异常，按原论文 `+1` 个假定误分类做保守修正得 $P_{\text{post}} = 19/20 = 0.95$）：由于未发现假阳性误伤且敏感度高达 `95%`，代入公式得出 **$\text{OddsPath} = 19.0 > 18.7$**，即正式获准临床付与最强标准 **`PS3_Strong`**；反之如果良性误判率飙到 `15%`（`3/20` 误判），$\text{OddsPath}$ 跌至 `6.33`，则只能降格授予 **`PS3_Moderate`**！

---

## 五、实战配置：`Enrich2` 多时间点随机效应分析 JSON 与 Python `OddsPath` 校验脚本

```json
{
  "name": "BRCA1_SGE_Replicates",
  "output directory": "./enrich2_out",
  "conditions": [
    {
      "name": "Selection",
      "selections": [
        {
          "name": "Replicate_1",
          "libraries": [
            {"name": "Rep1_T0", "timepoint": 0, "fastq": {"filename": "rep1_t0.fq.gz"}},
            {"name": "Rep1_T3", "timepoint": 3, "fastq": {"filename": "rep1_t3.fq.gz"}},
            {"name": "Rep1_T6", "timepoint": 6, "fastq": {"filename": "rep1_t6.fq.gz"}}
          ]
        },
        {
          "name": "Replicate_2",
          "libraries": [
            {"name": "Rep2_T0", "timepoint": 0, "fastq": {"filename": "rep2_t0.fq.gz"}},
            {"name": "Rep2_T3", "timepoint": 3, "fastq": {"filename": "rep2_t3.fq.gz"}},
            {"name": "Rep2_T6", "timepoint": 6, "fastq": {"filename": "rep2_t6.fq.gz"}}
          ]
        }
      ]
    }
  ],
  "scoring method": "WLS",
  "log base": 2,
  "wt sequence": "ATGGATTTATCTGCTCTTCGCGTT..."
}
```

```python
# 根据 ClinGen SVI Brnich 2019 公式评估异常区间 OddsPath 与 ACMG PS3 等级
def compute_oddspath(n_path, n_path_abn, n_ben, n_ben_abn):
    p_prior = n_path / (n_path + n_ben)
    # 若零误判 (n_ben_abn == 0)，按 Brnich et al. 2019 原法采用 +1 个假定误分类保守惩罚防除以零溢出
    n_ben_abn_adj = 1 if n_ben_abn == 0 else n_ben_abn
    p_post = n_path_abn / (n_path_abn + n_ben_abn_adj)
    odds = (p_post * (1 - p_prior)) / ((1 - p_post) * p_prior)
    level = "PS3_Strong" if odds > 18.7 else ("PS3_Moderate" if odds > 4.3 else ("PS3_Supporting" if odds > 2.1 else "Indeterminate"))
    return round(odds, 2), level

print(compute_oddspath(n_path=20, n_path_abn=19, n_ben=20, n_ben_abn=0))  # (19.0, 'PS3_Strong')
```

---

## 六、临床变异图谱与校准异常自查表

| 异常情形 | 根因排查 | 应对措施 |
|---|---|---|
| **无义早停突变（Nonsense）得分跟同义正常组混在一起无法分离** | 在所测蛋白非必需、该实验条件未提供足够功能选择压力，或存在替代拼接跳过该外显子 | 调整筛选浓度压力、换真必需背景细胞系或验证是否落于免受 NMD 的末外显子 |
| **同义突变基准集群内部呈现高度双峰甚至显著向左下坠** | 某些表面同义单碱基改变实际上正好打碎了外显子边界 **隐匿剪接供/受体基序**（多见 `SGE` 内源测试！） | 千万勿删数据！核查 `SpliceAI` 分数，往往提示发现了全新的剪接致病机制变异 |
| **同一氨基酸改变在不同密码子同义编码间打分冲突很大** | 起始 `T0` 计数量过低（`< 15 reads`）造成采样噪声，或个别条形码在 `Subassembly` 配对错接 | 设置起始计数滤网、要求至少汇合多枚独立条形码（`≥ 3 barcodes/variant`）方作单点统计 |

---

## 关联关键词卡

* [深层突变扫描DMS与MAVE变异效应图谱设计](../关键词库/CRISPR功能筛选与扰动/深层突变扫描DMS与MAVE变异效应图谱设计.md)
* [多时间点随机效应回归Enrich2功能得分统计](../关键词库/CRISPR功能筛选与扰动/多时间点随机效应回归Enrich2功能得分统计.md)
* [临床功能证据ACMG_PS3_BS3与OddsPath贝叶斯校准](../关键词库/CRISPR功能筛选与扰动/临床功能证据ACMG_PS3_BS3与OddsPath贝叶斯校准.md)
