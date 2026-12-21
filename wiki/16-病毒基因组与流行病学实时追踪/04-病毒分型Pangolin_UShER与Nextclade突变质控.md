---
title: "病毒动态分型 Pangolin / UShER 与 Nextclade 突变质控"
topic: "16-病毒基因组与流行病学实时追踪"
updated: "2026-12-19"
---

# `04｜病毒动态分型 Pangolin / UShER` 与 `Nextclade` 突变质控

> **本篇定位**：在全球海量病毒测序暴发背景下，传统的静态“属/种/型”命名彻底失灵——昨天还是一条微不足道的亚分支，下个月就占领全球 80% 病例。本篇解析国际权威动态谱系工具 **`Pangolin / UShER`**（O'Toole 等 2021）如何在千万级系统发育树上毫秒级精准落位，以及在数据发给全球共享库前，为何必须先过 **`Nextclade`**（Aksamentov 等 2021）的私有突变、缺失与移码质控“安检门”。

---

## 一、`Pangolin` 动态命名系统与 `UShER` 超快系统发育置树原理

在大型流行暴发期（如 SARS-CoV-2），病毒每周分化出新亚支——Rambaut & O'Toole 团队创建了分级动态命名（**Pango Lineages**, `A / B / B.1.1.7 / BA.5 / JN.1`），并发布自动化分型引擎 **`pangolin`**（O'Toole 等, *Virus Evolution* 2021）（图 16-04-1）：

![Pangolin从决策树pangoLEARN演化到UShER超快最大简约全球发育树置位原理](assets/16-04-pangolin-usher-lineage-placement.svg)

1. **为什么早年机器学习决策树（`pangoLEARN`）会输给 `UShER`？**
   * `pangolin` 早期版默认靠 `pangoLEARN`（随机森林/决策树）直接学每条谱系的 SNP 指纹规律。但在面对 **新出现却尚未重训进决策树的新枝条**、或者临床样本恰巧因扩增子脱落丢掉了某个核心诊断位点（全填了 `N`）时，黑盒决策树极易生硬错判成毫不相干的遥远分支！
2. **现代默认金标准——`UShER`（Ultrafast Sample Placement on Existing Trees, Turakhia 等 2021）**：
   * `UShER` 在内存里直接维护着包含上千万条全球代表毒株的极度压缩突变注释进化树（`Mutation-Annotated Tree, MAT`）。
   * 面对新输入的样本序列，`UShER` 用**最大简约法（Maximum Parsimony）** 在零点几秒内计算“把这条新毒株塞进这棵千万级进化树里的哪一根分支，所需要额外耗费的突变步骤总和最少”，一步定位最贴近的真实系统发育祖先节点并继承谱系称号！即便样本缺失若干扩增片段，依靠共享同源骨架分支信号仍能稳健指认，并可敏锐吐出多位点矛盾警报。

---

## 二、`Nextclade`（Aksamentov 等 2021）硬核质控四维门禁与造假/错组装捕手

永远不要拿刚刚拼完的 FASTA 直接写论文发表！**`Nextclade`**（Nextstrain 团队核心前置质控工具，Aksamentov 等, *JOSS* 2021）会先把你的序列靠 **`Nextalign`** 贴合密码子骨架精准对齐到标准参考毒株，再跑完一整套极严苛的质量惩罚评分体系，把样本裁定为 **`good`、`mediocre`（中等警告）或 `bad`（建议剔除！）**（图 16-04-2）：

![Nextclade四大质控惩罚指标：缺失N比例私有突变Private Mutations移码Frameshift与终止密码子](assets/16-04-nextclade-qc-private-frameshift.svg)

| `Nextclade` 核心质控维度 | 算法判别与罚分机制 | 揭示的底层生信事故真相 |
|---|---|---|
| **1. 缺失数据（`Missing Data, N`）** | 统计全序列未覆盖碱基 `N` 的总数；如超过安全容忍基准（SARS-CoV-2 经典容忍前 `300` 个未罚 `N`，之后随长度线性累加罚分至红线） | 样本高 `Ct`、建库片段化严重或大量 `ARTIC` 扩增子连片脱落；丢掉刺突等重要功能区时直接致分型失准 |
| **2. 私有突变（`Private Mutations`）** | 统计“存在你样本里、却既**不**在刚刚归属到的进化树最近祖先节点上，也**不**像标准分支共有突变”的多余孤立突变数（分可逆 `reversion` 返祖突变、标记突变与完全陌生单发私有突变） | **超高私有突变报警双面真相**：要么样本里残存人工引物没剪净/混合污染把两株突变混成一条“畸形弗兰肯斯坦镶嵌体”；要么真发现了罕见慢性免疫低下宿主体内长期进化出的极新奇高突毒株！ |
| **3. 框移缺失/插入（`Frame Shifts`）** | 检查所有蛋白编码 `ORF` 内是否有长度**不是 3 的整数倍**的插入或缺失并惩罚极高 QC 权重 | 绝大多数重要传播病毒绝不容忍关键复制基因发生真正乱码移码！看到 Frame shift 九成是 **ONT 长读长同聚物（Homopolymer）算多算少 1 个 `A/T`** 或极低深度出错 |
| **4. 提前终止密码子（`Stop Codons`）** | 扫描关键结构与非结构蛋白阅读框中部意外提前出现的截断终止子（剔除本身允许无害失活的 `ORF8` 等例外） | 指向低质量测序随机碱基取代或组装错接 |

---

## 三、病毒嵌合重组体（Recombinants, 如 `XBB`）的断点侦测防错

除了点突变慢慢累积，当某患者体内同时感染两种分支病毒时，病毒复制酶会在同一条新链合成途中**从一个病毒模板跳槽切换到另一株病毒的模板（Template Switching）**，造出基因前半段来自谱系 I、后半段来自谱系 II 的 **真实嵌合重组株（例如源自两大 `BA.2` 亚株重组生出的 `XBB` 庞大家族，按规定以 `X*` 开头命名）**（图 16-04-3）：

![病毒基因模板切换重组机制与前后半段矛盾突变簇断点识别XBB案例](assets/16-04-viral-recombination-breakpoints.svg)

* **如何在 `Nextclade` / `sc2rf` / `RIPPLES` 里一眼揪出“真重组株”还是“实验室混管污染假嵌合”？**
  * **真重组体指纹**：全基因前半段干净清晰地呈现亲本株 1 的纯合突变（`Allele Frequency ~ 95%–100%`），跨过某个干净明确的物理 **重组断点（Breakpoint）** 之后，后半段突发切换并干净呈现亲本株 2 的全部纯合突变——**全基因内部几乎找不到混合 50%/50% 双峰杂合位点**，且全球独立多家测序中心连续多次从多名传播病人里反复检出相同断点的后代分支。
  * **实验室交叉污染或共感染混样假象**：全长各个区域遍布高度不一致的 `30%/70%` 或 `50%/50%` 杂合位点，共识序列只是根据谁那一段扩增 PCR 碰巧效率稍微高 2% 就硬抓了谁的碱基，拼出一只沿着 **每个扩增子衔接边界（`~400 bp` 呈周期性跳跃切换）** 反复横跳的假“超级马赛克重组怪物”——在发表任何新型重组毒株宣称前，**务必打开原始 BAM 查看断点邻近纯合率与测序读段单分子连锁验证！**

---

## 四、实战工作流模板

### 4.1 `Nextclade` 批量质控门禁 + `Pangolin (UShER)` 谱系分型与大规模全球树实时置位

```bash
# 1. 拉取官方最新病原体参考数据集（支持 sars-cov-2、flu_h3n2_ha、mpox、rsv_a 等）
nextclade dataset get --name 'sars-cov-2' --output-dir data/sars-cov-2

# 2. Nextclade 批量密码子对齐、进化枝归属与四维质控（缺失/私有突变/移码/提前终止）
nextclade run \
  --input-dataset data/sars-cov-2 \
  --output-tsv results/nextclade.tsv \
  --output-fasta results/nextclade.aligned.fasta \
  --jobs 8 \
  consensus_batch.fasta

# 3. 更新 Pangolin 命名数据并以 UShER 最大简约置树模式执行高速分型
pangolin --update-data
pangolin consensus_batch.fasta \
  --analysis-mode usher \
  --threads 8 \
  --outfile results/pangolin_lineage_report.csv

# 4. （可选）直接调用 UShER 将新样本 VCF 置入千万级全球 MAT 树并导出最近邻局部子树用于溯源
# usher -i public-latest.all.masked.pb.gz -v query_samples.vcf -o updated.pb -d usher_subtree_out/
```

### 4.2 Python 实战：批量解析 `Nextclade + Pangolin` 质控门禁并甄别真重组断点 vs 扩增子马赛克污染

```python
import pandas as pd

def gatekeep_nextclade_pangolin(nextclade_tsv: str, pangolin_csv: str,
                                max_missing_n: int = 1500, max_private_mut: int = 15):
    """合并 Nextclade 与 Pangolin 报告，自动分级放行并标出移码、高私有突变及疑似重组体。"""
    nc = pd.read_csv(nextclade_tsv, sep="\t")
    pg = pd.read_csv(pangolin_csv)
    df = nc.merge(pg[["taxon", "lineage", "conflict", "scorpio_call", "qc_status"]],
                  left_on="seqName", right_on="taxon", how="left")

    # 汇总核心硬性放行门禁（兼容 Nextclade v3 字段名）
    n_col = "missing" if "missing" in df.columns else "qc.missingData.totalMissing"
    priv_col = "privateNucMutations.totalPrivateSubstitutions"
    fs_col = "frameShifts"

    df["has_frameshift"] = df[fs_col].fillna("").astype(str).str.strip().ne("")
    df["is_recombinant_lineage"] = df["lineage"].astype(str).str.startswith("X")
    df["pass_surveillance_qc"] = (
        df["qc.overallStatus"].isin(["good", "mediocre"])
        & (df[n_col].fillna(99999) <= max_missing_n)
        & (df[priv_col].fillna(999) <= max_private_mut)
        & (~df["has_frameshift"])
    )

    # 重点复核队列：分型冲突（conflict > 0.2）、疑似重组体（X*）或私有突变暴增
    review_mask = (
        df["is_recombinant_lineage"]
        | (df["conflict"].fillna(0) > 0.2)
        | (df[priv_col].fillna(0) > max_private_mut)
    )
    cols = ["seqName", "clade", "lineage", "conflict", "qc.overallStatus",
            n_col, priv_col, "has_frameshift", "pass_surveillance_qc"]
    return df[cols], df.loc[review_mask, cols]

# 实用提示：对 review_mask 中的疑似重组体，切勿仅凭共识 FASTA 下结论，
# 须用原始 BAM 核对前半段与后半段亲本特征位点的 ALT_FREQ 是否均接近 95%–100% 且仅存在 1–2 个干净物理断点。
```

---

## 五、常见排障自查表

| 典型故障现象 | 高概率底层根因 | 立即核查与工程修复动作 |
|---|---|---|
| `Nextclade` 报大量 `frameShifts`（移码），且全部集中在连续 5–8 个相同碱基（如 `AAAAA`）处 | 常见于 `ONT` 纳米孔早/旧版化学模型或低深度同聚物（Homopolymer）算多/算少 `1 bp` | 升级至 `Dorado SUP` 模型与 `Medaka` 适配版本抛光；对疑似移码位点回到 BAM 核对正反链 Indel 支持比例，严禁把未核实的移码共识直接上传公共库 |
| `Pangolin` 输出大量 `Unassigned` 或 `conflict` 极高，但样本覆盖度超过 `98%` | 本地 `pangolin-data` 版本过期（不认识最新分化出的亚支），或样本存在跨分支混合污染导致互相矛盾的诊断 SNP 共存 | 先执行 `pangolin --update-data` 并同步更新 `nextclade dataset`；若仍高冲突，核查样本 BAM 内是否存在大面积 `30%–70%` 杂合双峰（混样/共感染特征） |
| 同一批样本突然密集冒出“新型 `X*` 重组株”，且断点位置恰好每隔 `~400 bp` 反复切换 | 实验室高载量两株交叉污染或共感染样本在 `ARTIC` 扩增时按各扩增子效率微差交替胜出，拼出“马赛克假重组体” | 逐位点检查断点两侧亲本特征突变的原始读段频率；真重组株断点清晰且全长接近纯合（`> 95%`），混样污染则遍布杂合双峰，须剔除重测 |
| `Nextclade` 出现大量 `reversion`（返祖私有突变），导致质控直接判 `bad` | `ARTIC` 建库未执行 `ivar trim`（或引物 BED 错配）导致旧参考合成引物碱基把当前流行株的共有突变洗白回了早期参考株碱基 | 立即回查上游 `ivar trim` 日志与引物版本，核对返祖突变坐标是否正好落入引物区间，重切引物并重跑 `ivar consensus` |

---

## 关联关键词卡

* [病毒动态命名Pangolin与UShER最大简约置树](../关键词库/病毒基因组与流行病/病毒动态命名Pangolin与UShER最大简约置树.md)
* [Nextclade突变质控私有突变与移码罚分](../关键词库/病毒基因组与流行病/Nextclade突变质控私有突变与移码罚分.md)
* [病毒重组嵌合体断点检测与XBB识别](../关键词库/病毒基因组与流行病/病毒重组嵌合体断点检测与XBB识别.md)