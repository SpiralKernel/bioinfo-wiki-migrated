---
title: "代谢物 MSI 四级置信、GNPS FBMN 网络与 SIRIUS 破译"
topic: "15-质谱蛋白组与非靶向代谢组全流程"
updated: "2026-12-19"
---

# `06｜代谢物 MSI 四级置信`、`GNPS FBMN` 网络与 `SIRIUS` 破译

> **本篇定位**：非靶向代谢组最荒诞却最常见的高发学术硬伤，莫过于“拿高分辨一级 `MS1` 精确分子量去 `HMDB / KEGG` 里搜出十个异构体，挑名字最顺眼那个就敢在文章里标成‘确认发现某某生物标志物’！” 本篇彻底厘清全球代谢组学权威 **`MSI` 四级鉴定置信标尺**，打通 **`GNPS` 特征分子网络（`FBMN`）** 与 **`SIRIUS / CSI:FingerID / CANOPUS`** 的质谱“暗物质”从头破译全流程。

---

## 一、`MSI` 四级鉴定置信阶梯：死守“单靠 `MS1` 绝不能冒充 `Level 1`”红线

由于小分子存在海量结构同分异构体（例如 `C6H12O6` 一模一样的质量在自然界对应数十种己糖，且质谱精确质量哪怕达到 `1 ppm` 也绝对区分不开亮氨酸 `Leucine` 与异亮氨酸 `Isoleucine`），国际代谢组学标准倡议委员会（**`MSI`**, Sumner 等 2007 & 2014 修订）立下了全球通用的四级可信度标尺（图 15-06-1）：

![代谢物MSI四级置信标准Levels 1-4对比与单靠MS1精确质量陷阱警示](assets/15-06-metabolite-msi-levels-1to4.svg)

| `MSI` 置信级别 | 官方定性定义与硬性物理证据要求 | 严禁越级报错的科研红线 |
|---|---|---|
| **Level 1（已确认化合物 / Identified）** | 必须在**完全同一台质谱仪、同一套液相色谱柱与梯度条件下**，测出商业购置或合成的**纯标准品（Authentic Chemical Standard）**，并与样本峰满足至少**两项正交物理证据严丝合缝匹配**：精确保留时间（`ΔRT < 0.1–0.2 min`）+ `MS/MS` 二级谱碎片高度吻合（或标准核磁/离子淌度 CCS） | 任何仅靠数据库远程查库得来的名字——哪怕二级 `MS/MS` 余弦相似度高达 `0.98`——**只要未在本人当批次同一柱子上跑对照标准品，一律禁止自称 Level 1！** |
| **Level 2（推测注释物 / Putatively Annotated）** | 基于可靠实测公共/商业二级质谱图谱库（如 `GNPS / MassBank / NIST / MoNA`）的 **`MS/MS` 谱图高相似度匹配**（结合同位素与合理保留时间趋势） | 这是常规大通量非靶向组学的核心主流标注上限；汇报时必须在附图/附表清晰标明二级匹配余弦分数（`Cosine Score`）与匹配片段峰数（`Matched Peaks`） |
| **Level 3（推测化合物类别 / Putatively Characterized Class）** | 未匹配到现成标准库精确条目的完整结构，但通过特征中性丢失、诊断性二级碎片离子或计算分类模型（如 **`CANOPUS`**）明确锁定其化学归属大类（如“某类酰基肉碱”或“黄酮糖苷衍生物”） | **决不可编造唯一具体单一小分子名称直接丢进 KEGG 酶反应节点做精细催化通路闭环！** |
| **Level 4（未知化合物 / Unknown Features）** | 仅有可复现的定量化学信息（精确 `m/z` + 预测分子式 + `RT`），暂无可信结构或分类注释 | **千万记住**：如果只拿 `MS1` 精确质荷比在 `HMDB/KEGG` 反查碰撞，实质置信度极低（接近高模糊猜测），**绝对禁止**当成确凿分子身份报告，至少应留存在未定性特征表或靠 `MS2` 提级 |

---

## 二、`GNPS` 特征分子网络（`FBMN`, Nothias 等 2020）：点亮未知“暗物质家族”

纵使翻遍全世界所有公开二级谱库，常规生物样品里通常仍有超过 **`80%–90%`** 的高可信 `MS2` 谱图根本没有收录进任何标准库——这些既非噪音也非孤立垃圾、广泛充斥于体液/微生物的未知谱图统称为 **“代谢组暗物质（Metabolomics Dark Matter）”**。**`GNPS` 特征分子网络（`FBMN`, Feature-Based Molecular Networking, Nothias 等 *Nat Methods* 2020）** 用化学结构同源聚簇破解了这一困局（图 15-06-2）：

![GNPS特征分子网络FBMN融合MS1定量与保留时间分离同分异构体及邻接传播注释](assets/15-06-gnps-fbmn-molecular-network.svg)

1. **为什么现代必须用 `FBMN`，而不用早年的经典分子网络（Classical MN）？**
   * 早年经典网络仅把所有同质荷比 `MS2` 谱盲目聚并成单一节点，不仅丢失了精准色谱峰积分定量信息，还把在色谱上明明完美分开洗脱的一对**同分异构体（如相差 2 分钟出峰的两条相似 `MS2` 谱）生生合并压扁成一个混杂假节点**！
   * **`FBMN` 的革命飞跃**：上游由 `MZmine / XCMS` 完成精细色谱解卷积与跨样本定量面积积分，将带有精确 **`(m/z, RT, Peak Area Matrix)`** 的特征表配对对应代表 `MS2`（`MGF`）推入 `GNPS`：**同质荷比但不同 `RT` 的同分异构体因此保留为两个独立定量节点**，且每个节点的饼图颜色比例可直观映射各疾病/处理组的定量丰度高低！
2. **改进余弦相似度（`Modified Cosine`）连接已知锚点与暗物质邻居**：
   * 生物化学修饰（如给某已知化合物加上一个羟基 `+15.9949 Da`、甲基 `+14.0156 Da` 或乙酰基 `+42.0106 Da`）往往只平移部分携带修饰侧链的碎片离子质荷比，其余共享母核碎片依然保持对齐；`GNPS` 利用 **改进余弦相似度算法（默认常设 `Cosine ≥ 0.7` 且共享匹配峰 `≥ 6`）** 把结构类似但质量刚好差特定化学基团的谱图用连线连成家族簇。一旦簇里哪怕只有 1 个节点被 `Level 2` 谱库钉住（Anchor），顺着边上的 `Δm/z` 质量差便能迅速反推出旁边未知“暗物质”邻居的大概修饰演化结构！

---

## 三、`SIRIUS + CSI:FingerID + CANOPUS`（Dührkop 团队）：无库条件下从零破译结构与分类

连家族邻接网络里都没有任何已知结构“锚点”孤悬海外的全新未知特征怎么办？德国 **Böcker / Dührkop 团队**开发的 **`SIRIUS`** 工具生态是目前从头解析未知质谱的全球计算巅峰（图 15-06-3）：

![SIRIUS精确同位素分子式裂解树与CSI FingerID指纹检索及CANOPUS无库结构分类](assets/15-06-sirius-csifingerid-canopus.svg)

1. **第一步——`SIRIUS`：高分辨同位素轮廓 + 质量分解裂解树（Fragmentation Trees）锁定精确分子式**：
   * 面对仅高分辨单靠 `MS1` 时动辄几十个候选可能分子式，**`SIRIUS`**（Dührkop 等, *Nat Methods* 2019）将一级精确质量、天然 **`¹³C/³⁴S/³⁷Cl` 同位素包络强度比例**，与把二级全部分子碎片强行严丝合缝组装成一棵“子碎片必须是母离子化学式严格真子集”的有向无环 **分子裂解树（Fragmentation Tree）** 联合极大似然评分，在绝大多数中小分子（`< 800 Da`）中以极高准确率直击唯一真分子式！
2. **第二步——`CSI:FingerID`（Dührkop 等 2015）：从二级裂解树跨界预判分子指纹并搜索千万级全化学结构库**：
   * 生物质谱库仅仅收录几十万种标准谱，而全人类已知有机化合物库（`PubChem / HMDB / COCONUT`）却高达上亿个。`CSI:FingerID` 不要求对象在库里留过真二级质谱，而是通过核学习/支持向量机读取 `SIRIUS` 建出的裂解树化学语义，直接**预测该未知分子是否含有苯环、酯基、吲哚环等数千维“分子结构指纹向量（Molecular Fingerprint）”**，拿预测出来的指纹去检索全宇宙公开结构数据库做候选排序！（配合 **`COSMIC`** 给出置信评估 `Confidence Score` 谨防过拟合错配）。
3. **第三步——`CANOPUS`（Dührkop 等, *Nat Biotechnology* 2021）：就算连分子本身都没写进任何人类化学库，也能精准报出所属结构大类！**
   * 对于真正在地球科学或肠道微生物界从未记录过的全新代谢物，`CSI:FingerID` 找不到具体名字也在情理之中；此时 **`CANOPUS`** 深度神经网络跳过逐分子比对，直接将 `MS2` 裂解树与隐层指纹映射到 **`ClassyFire / NPClassifier`** 数千个精细化学系统学类别（如“三萜皂苷”、“长链神经酰胺”、“吲哚生物碱”），在严格符合 **`MSI Level 3`** 规范的前提下让原本完全漆黑的未知特征直接参与宏代谢通路类群统计与功能归因！

---

## 四、实战工作流模板

### 4.1 `SIRIUS + ZODIAC + CSI:FingerID + CANOPUS` 命令行从头注释（承接 `MZmine / XCMS` 导出的 `FBMN MGF`）

```bash
# 输入：由 MZmine 3/4 或 XCMS 导出的 FBMN 二级谱合并文件（fbmn_ms2.mgf，含母离子 m/z、RT、MS1 同位素与 MS2 碎片）
# 下列参数适配 SIRIUS 5.8+ CLI（若使用 SIRIUS 6，子命令复数形式如 fingerprints/structures 略有微调，运行 sirius --help 核对）
sirius \
  --input fbmn_export/fbmn_ms2.mgf \
  --output results/sirius_project \
  --cores 16 \
  formula \
    --profile orbitrap \
    --ppm-max 5 \
    --ppm-max-ms2 10 \
    --elements-enforced CHNOPS \
    --elements-considered Cl,Br \
  zodiac \
  fingerprint \
  structure \
    --database BIO \
  canopus \
  write-summaries

# 核心产出文件位于 results/sirius_project/：
# - formula_identifications.tsv    : 分子式与裂解树评分（ZodiacScore）
# - structure_identifications.tsv  : CSI:FingerID 候选结构、InChIKey 与 COSMIC ConfidenceScore
# - canopus_compound_summary.tsv   : CANOPUS 预测的 ClassyFire / NPClassifier 化学大类（MSI Level 3）
```

### 4.2 Python 实战：严格 `MSI` 分级审计 & 蛋白–代谢多组学通路 ID 对齐（防加合物/异构体重复计数）

```python
import pandas as pd

def assign_msi_levels(annot_df: pd.DataFrame) -> pd.DataFrame:
    """
    严格按 MSI 四级标尺自动核定注释级别，杜绝单靠 MS1 精确质量越级宣称 Level 1/2。
    期望列：feature_id, has_local_std, delta_rt_min, ms2_cosine, matched_peaks,
           canopus_class_prob, inchikey_14 (第一段连通性骨架), kegg_cid
    """
    def _level(row):
        # Level 1 硬条件：同机同柱纯标准品 + ΔRT < 0.15 min + MS2 余弦 >= 0.7 & 匹配峰 >= 6
        if bool(row.get("has_local_std", False)) and row["delta_rt_min"] <= 0.15 \
                and row["ms2_cosine"] >= 0.70 and row["matched_peaks"] >= 6:
            return "MSI_Level_1"
        # Level 2：公共/商业实测二级谱库（GNPS/NIST/MassBank）高相似匹配
        if row["ms2_cosine"] >= 0.70 and row["matched_peaks"] >= 6:
            return "MSI_Level_2"
        # Level 3：无精确标准库匹配，但 CANOPUS 化学大类后验概率 >= 0.70
        if row.get("canopus_class_prob", 0.0) >= 0.70:
            return "MSI_Level_3"
        return "MSI_Level_4"

    out = annot_df.copy()
    out["MSI_Level"] = out.apply(_level, axis=1)
    return out

def build_nonredundant_pathway_inputs(metab_annot: pd.DataFrame, prot_diff: pd.DataFrame,
                                      kegg_pathway_map: pd.DataFrame):
    """
    蛋白组 + 代谢组联合 KEGG/Reactome 通路映射前防重复计数审计：
      1) 代谢物仅纳入 MSI Level 1 & 2（禁止 Level 3/4 模糊猜测混入酶反应节点）；
      2) 多个加合物/双模式正负峰若映射到同一 KEGG Compound ID（或同一 InChIKey_14），
         强制按最高 MS2 评分/最强显著性折叠为 1 条唯一化合物实体；
      3) 蛋白表按规范 UniProt/KEGG Gene ID 去重后再与代谢物表拼合统计每条通路的独立实体数。
    """
    high_conf_met = metab_annot.loc[metab_annot["MSI_Level"].isin(["MSI_Level_1", "MSI_Level_2"])].copy()
    high_conf_met = (
        high_conf_met.dropna(subset=["kegg_cid"])
        .sort_values(["ms2_cosine", "abs_log2FC"], ascending=False)
        .drop_duplicates(subset=["kegg_cid"], keep="first")
    )

    unique_prot = (
        prot_diff.dropna(subset=["kegg_gene_id"])
        .sort_values("padj", ascending=True)
        .drop_duplicates(subset=["kegg_gene_id"], keep="first")
    )

    # 汇总每条通路被“唯一蛋白 + 唯一代谢物”共同命中的独立实体数
    met_hits = kegg_pathway_map.merge(high_conf_met[["kegg_cid"]], left_on="entity_id", right_on="kegg_cid")
    prot_hits = kegg_pathway_map.merge(unique_prot[["kegg_gene_id"]], left_on="entity_id", right_on="kegg_gene_id")

    summary = (
        pd.concat([
            met_hits[["pathway_id", "entity_id"]].assign(omics="Metabolite"),
            prot_hits[["pathway_id", "entity_id"]].assign(omics="Protein"),
        ])
        .drop_duplicates()
        .groupby(["pathway_id", "omics"])["entity_id"].nunique()
        .unstack(fill_value=0)
        .reset_index()
    )
    return high_conf_met, unique_prot, summary
```

---

## 五、常见排障自查表

| 典型故障现象 | 高概率底层根因 | 立即核查与工程修复动作 |
|---|---|---|
| 审稿人直接拒稿，质疑“代谢物注释证据不足、凭 `MS1` 精确质量乱报标志物” | 仅靠一级 `m/z` 匹配 `HMDB/KEGG` 却在正文写成了确定化合物名称，或把远程 `GNPS` 二级库匹配误标成 `MSI Level 1` | 用 `assign_msi_levels` 全表重贴 `MSI Level 1–4` 标签；附表公开 `Cosine Score`、`Matched Peaks` 与 `ΔRT`；关键生物标志物补购标准品同机同柱验证晋升 `Level 1` |
| `GNPS FBMN` 分子网络里同分异构体（如亮氨酸与异亮氨酸）被压成单个混合节点，或完全连不上边 | 上游用旧版经典分子网络（Classical MN）合并了不同 `RT` 的同质量峰，或碰撞能量（CE）与公共库差异过大导致共享碎片偏少 | 改用 `MZmine/XCMS → FBMN` 流程保留 `(m/z, RT)` 双坐标；采集多阶梯碰撞能量（如 `10/20/40 eV`）`MS2` 并核对 `Modified Cosine` 阈值（通常 `≥ 0.7`、`≥ 6` 峰） |
| `SIRIUS + CSI:FingerID` 对大量 `> 800 Da` 大脂质或低质量 `MS2` 报出极荒诞的结构推荐 | 分子质量过大时候选分子式呈指数爆炸，且未检查 `COSMIC ConfidenceScore` 导致低信心强行输出 Top-1 | 严格筛查 `COSMIC ConfidenceScore`（仅保留高置信候选）；对 `> 750 Da` 复杂分子或低信息量 `MS2` 优先采用 `CANOPUS` 汇报 `MSI Level 3` 化学大类而非硬报具体结构 |
| 蛋白–代谢联合通路富集出现虚假“高度显著”，但核查原始表只对应 1–2 个代谢物 | 同一代谢物的正/负离子双模式及 `[M+H]+ / [M+Na]+ / [M-H2O+H]+` 加合物映射到了同一个 `KEGG CID`，被富集算法重复计了 5–10 次 | 在通路富集前强制运行 `build_nonredundant_pathway_inputs` 按 `KEGG CID / InChIKey_14` 去重，并禁止将 `MSI Level 3/4` 未定性特征强塞入具体 KEGG 酶反应节点 |

---

## 关联关键词卡

* [代谢组MSI四级鉴定置信标准与MS1陷阱](../关键词库/质谱蛋白与代谢组/代谢组MSI四级鉴定置信标准与MS1陷阱.md)
* [GNPS特征分子网络FBMN与异构体保留](../关键词库/质谱蛋白与代谢组/GNPS特征分子网络FBMN与异构体保留.md)
* [SIRIUS裂解树与CSI_FingerID及CANOPUS](../关键词库/质谱蛋白与代谢组/SIRIUS裂解树与CSI_FingerID及CANOPUS.md)