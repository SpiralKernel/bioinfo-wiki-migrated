---
title: "谱图匹配、错误发现率与蛋白推断"
topic: "15-质谱蛋白组与非靶向代谢组全流程"
updated: "2026-12-30"
aliases: ["蛋白搜库 FDR 控制、目标诱饵库与蛋白推断 Razor 规则"]
---

# 谱图匹配、错误发现率与蛋白推断

> 一份报告写着“错误发现率 1%”。如果这个数是按谱图匹配算的，能不能说列出的每一百个蛋白大约只有一个报错？从谱图到蛋白要经过合并，错误比例也会随之变化。

一次[谱图与肽段的匹配](../关键词库/质谱蛋白与代谢组/目标诱饵库FDR与PSM到蛋白级膨胀.md)常写作 PSM。多张谱图可能属于同一肽段，一个肽段也可能被不同蛋白共享。先看报告在哪一层控制错误，再读[蛋白推断](../关键词库/质谱蛋白与代谢组/蛋白推断简约原则与Razor共享肽分配.md)。

## 一、目标–诱饵库（Target-Decoy）与“PSM 1% 远不等于蛋白 1%”的膨胀灾难

一张二级谱有时会和错误的候选肽段碰巧匹配。目标–诱饵方法向数据库加入一组预期不属于样品的候选，让它们和真实数据库中的候选共同参与比较。诱饵命中的数量帮助估计保留下来的目标匹配里可能混入多少错误。

![目标诱饵库原理与PSM 1%FDR导致蛋白级FDR剧烈膨胀机制](assets/15-02-target-decoy-fdr-inflation.svg)

1. **拼接反转诱饵库（Reversed Decoy Database）**：
   * 在搜库前把每一条真实蛋白（`Target`）序列反转（保持相同长度、相同氨基酸组成与近似肽段质量分布，仅打乱真实物理顺序）拼入同一检索空间，或采用随机洗牌伪库（`Decoy`）。
   * 核心假设：任意一段纯属随机碰撞的错误高分谱图（假阳性），落中 `Target` 与落中 `Decoy` 序列的概率完全对称对等。因此 `FDR ≈ N_decoy / N_target`（含合并库 2× 校正因子定义，具体随拼接与竞争打分模式而定），最终过滤出满足 `q-value ≤ 0.01` 的集合。
2. **从谱图合并到蛋白，分母发生了什么变化？** 下面假设提前知道真假，只用来说明计数单位如何影响错误比例，不代表软件能认出每一次错误匹配。
   * 在 10,000 次报告的目标匹配中，假定 9,900 次正确、100 次错误。这个假设结果中，错误匹配占 1%。
   * 假设正确匹配合并后支持 1,000 个真实蛋白，100 次错误匹配却各自指向一个不同的错误蛋白。若简单地把有一次命中的蛋白全列出来，就得到 1,100 个蛋白，其中 100 个是错误的，约占 9.1%。
   * 如果错误匹配都指向已经存在的真实蛋白，新增错误蛋白的数量又会不同。**9.1% 是这个特定例子的结果，不能用 1% 乘一个常数推算。**
3. **区分实际错误比例与 FDR。** 上面算的是已知真假的一份结果中的错误比例。FDR 描述相应程序在重复使用时该比例的期望。诱饵命中是估计错误的依据，不等于报告中的错误目标本身。读结果时，分别核对 PSM、肽段和蛋白组（protein group）在哪个层级控制了错误发现率。

---

## 二、蛋白推断（Protein Inference）简约原则与 `Razor` 共享肽分配

高真核生物基因组存在大量可变剪接异构体（Isoforms）与高度同源旁系同源蛋白（Paralogs）。胰蛋白酶切完后，一条 8 个氨基酸的短肽经常一模一样出现在 3 个蛋白序列中——蛋白序列本身已经在电离前被“切碎失忆”，从碎肽逆向推理完整蛋白就称为 **蛋白推断难题（Protein Inference Problem）**（图 15-02-2）：

![蛋白推断简约原则区分Unique唯一肽Shared共享肽与Razor剃刀归属规则](assets/15-02-protein-inference-razor-peptides.svg)

1. **三类肽段身份严密分层**：
   * **唯一肽（`Unique Peptide`）**：在全蛋白组空间里只唯一归属于单个蛋白（或单个无法靠现有肽段拆分的蛋白组 `Protein Group`）的黄金证据，直接锁死该蛋白真实在场。
   * **共享肽（`Shared Peptide`）**：同时存在于两个或多个不同蛋白组（例如家族同源成员 A 与 B）中的序列完全相同肽段。
   * **蛋白组（`Protein Group`）**：如果蛋白 A1 和 A2 所涵盖的全部检出肽段集合完全一致、或 A2 的所有检出肽段只是 A1 的真子集且 A2 没有专属唯一肽，软件拒绝捏造“两者皆独立高丰度存在”，而将其折叠合并为同一个不可区分的 `Protein Group`。
2. **奥卡姆剃刀：`Parsimony`（简约原则）与 `Razor Peptides`（MaxQuant 剃刀规则）**：
   * 若要求用**最少数量的蛋白组解释掉所有观察到的可信肽段**（最小集合覆盖），遇到横跨两个皆已被确认存在（或主/次候选）蛋白的共享肽段怎么办？既不能“一肽两用重复计分导致定量虚高”，也不能全丢浪费高信噪比质谱信号。
   * **`Razor` 规则裁决**：将每一条共享肽段的定量贡献，**单向且排他性地划归给当前拥有最多独立唯一/总肽段证据支撑的那个主导 `Protein Group`**（成为该主蛋白的 `Razor + Unique Peptides`），而在其他次要共现成员定量计算中不再重复计入它。这一机制在保证下游差异检验不串扰同源体定量方面居功至伟，但解读异构体特异剪接事件时务必回溯检查是否有真正的 `Unique` 肽段支撑！

---

## 三、`cRAP` 常见质谱污染剔除与单肽蛋白（One-hit Wonders）防线

千万别直接拿 `MSFragger / MaxQuant / DIA-NN` 吐出的原始蛋白表直接发热点图——里面大概率潜伏着实验员自己的头皮屑角蛋白和猪胰酶（图 15-02-3）：

![质谱常见污染库cRAP过滤Trypsin角蛋白BSA与单肽段One-hit wonders复核规则](assets/15-02-crap-contaminants-and-filtering.svg)

| 清污防线与审核条目 | 常见潜伏污染与伪阳性来源 | 生信处理铁律与核查准则 |
|---|---|---|
| **1. `cRAP` 常见污染蛋白库** | 实验员皮肤/空气落尘的**人源角蛋白（`KRT1, KRT2, KRT9, KRT10...`）**；样品裂解外加或胎牛血清残留的 **牛血清白蛋白（`BSA / ALBU_BOVIN`）**；酶解反应加入的 **测序级猪胰蛋白酶（`Trypsin`）**；链霉亲和素、溶菌酶等 | **建库搜库阶段就必须强制并入完整 `cRAP`（common Repository of Adventitious Proteins）参考序列库！** 若不合并该库，来自人手沾染角蛋白或牛血清的碎片信号极易强行错误匹配成实验物种本身（例如小鼠或植物）相似序列的同源高分蛋白！下游读取定量表第一时间按 `Potential contaminant` 标记与 `REV__`（诱饵）全数剔除 |
| **2. 单肽段鉴定蛋白（`One-hit wonders`）** | 仅凭孤立 `1` 条肽段跨过阈值而获批的蛋白组 | 尽管现代深度学习引擎结合双层 1% 蛋白 FDR 能保留部分极高可信真实低丰度短蛋白，但在重大标志物宣称、临床转归或高风险蛋白推断前，**强烈建议要求至少 `≥ 2` 条独立唯一/剃刀肽段（`≥ 2 unique/razor peptides`），或对单一支撑肽手工检查其二级 `b/y` 离子连续配对完整度与镜像谱相似性** |
| **3. 仅靠修饰位点鉴定（`Only identified by site`）** | MaxQuant 等中仅因携带某种低置信可变修饰而被列入名单、并无干净未修饰主干支撑的条目 | 下游常规全蛋白组表达定量与差异分析前默认全部清除，避免虚高蛋白数与噪声污染PCA |

---

## 四、实战工作流模板

### 4.1 `MSFragger` + `Philosopher`（Target-Decoy 三级 1% FDR + `Picked` 蛋白推断与 `Razor` 分配）

```bash
# 1. 初始化 Philosopher 工作区，自动向目标库并入 cRAP 常见污染库与反转诱饵序列（前缀 rev_）
mkdir -p fragger_run && cd fragger_run
philosopher workspace --init
philosopher database --custom ../ref/uniprot_human_reviewed.fasta --contam
DB_FASTA=$(ls -1 *-decoys-contam-*.fas | head -n 1)

# 2. 运行 MSFragger 闭库检索（需在 closed_fragger.params 中指向 $DB_FASTA 并设置 decoy_prefix = rev_）
java -Xmx32G -jar /opt/MSFragger/MSFragger.jar ../config/closed_fragger.params ../mzml_files/*.mzML

# 3. PeptideProphet 对 PSM 重打分（启用半参数非对称分布与精确质量模型）
philosopher peptideprophet \
  --decoyprobs --ppm --accmass --nonparam --expectscore \
  --decoy rev_ \
  --database "${DB_FASTA}" \
  ../mzml_files/*.pepXML

# 4. ProteinProphet 跨全队列执行简约蛋白推断（构建不可区分 Protein Group）
philosopher proteinprophet \
  --maxppmdiff 2000000 \
  --output combined \
  interact-*.pep.xml

# 5. 三层独立 FDR 收口：--picked 启用 Picked Target-Decoy 策略防大蛋白偏倚，--razor 落定共享肽归属
philosopher filter \
  --sequential \
  --picked \
  --razor \
  --psm 0.01 \
  --pep 0.01 \
  --prot 0.01 \
  --tag rev_ \
  --pepxml interact-*.pep.xml \
  --protxml combined.prot.xml

# 6. 导出结构化 psm.tsv / peptide.tsv / protein.tsv 供下游定量与审计
philosopher report
```

### 4.2 Python 审计 `Philosopher` 结果：清污（`cRAP / rev_`）、校验蛋白级 FDR 与 `Razor` / 单肽蛋白筛查

```python
import pandas as pd

def audit_protein_table(protein_tsv: str, peptide_tsv: str, min_razor_peptides: int = 2):
    """审计蛋白推断结果：剔除诱饵与 cRAP 污染、核查单肽段蛋白比例与 Razor 共享肽占比。"""
    prot = pd.read_csv(protein_tsv, sep="\t")
    pep = pd.read_csv(peptide_tsv, sep="\t")

    # 1. 识别并剔除反转诱饵（rev_）及 cRAP 常见污染（contam_）
    is_decoy = prot["Protein"].astype(str).str.startswith("rev_")
    is_contam = prot["Protein"].astype(str).str.contains("contam_", case=False, na=False)
    clean_prot = prot.loc[~is_decoy & ~is_contam].copy()

    # 2. 统计 One-hit wonders（仅凭 1 条唯一/Razor 肽段支撑的蛋白）
    # Philosopher protein.tsv 中 "Total Peptides" 含该蛋白组归属的 Razor + Unique 肽段
    razor_col = "Combined Total Peptides" if "Combined Total Peptides" in clean_prot.columns else "Total Peptides"
    unique_col = "Combined Unique Peptides" if "Combined Unique Peptides" in clean_prot.columns else "Unique Peptides"

    one_hit_mask = clean_prot[razor_col] < min_razor_peptides
    zero_unique_mask = clean_prot[unique_col] == 0

    # 3. 核查肽段表中共享肽（Mapped Proteins 非空）被 Razor 规则归属的比例
    shared_peps = pep["Mapped Proteins"].notna() & (pep["Mapped Proteins"].astype(str).str.strip() != "")

    report = {
        "raw_protein_groups": len(prot),
        "removed_decoys": int(is_decoy.sum()),
        "removed_cRAP_contaminants": int(is_contam.sum()),
        "clean_protein_groups": len(clean_prot),
        "one_hit_wonders_flagged": int(one_hit_mask.sum()),
        "groups_without_unique_peptide": int(zero_unique_mask.sum()),
        "shared_peptide_fraction": round(float(shared_peps.mean()), 4),
    }
    high_conf_prot = clean_prot.loc[~one_hit_mask].copy()
    return report, high_conf_prot

# 示例调用：
# stats, filtered_proteins = audit_protein_table("fragger_run/protein.tsv", "fragger_run/peptide.tsv")
# print(stats)
```

---

## 五、常见排障自查表

| 典型故障现象 | 高概率底层根因 | 立即核查与工程修复动作 |
|---|---|---|
| 差异分析榜单前列惊现大量 `KRT1/KRT9/KRT10`、`ALBU_BOVIN` 或 `TRYP_PIG` | 建库时漏加 `cRAP` 污染序列库，或下游读取 `protein.tsv` / `proteinGroups.txt` 时忘记过滤 `contam_` / `Potential contaminant` | 立即回溯 FASTA 并用 `philosopher database --contam` 重新建库搜库（防止外源污染强行错配到宿主同源蛋白）；在定量入口强制剔除 `rev_` 与 `contam_` |
| 蛋白数虚高但大量低丰度“新标志物”在验证实验完全无法重复 | 仅在 `PSM` 级卡了 `1% FDR` 未做蛋白级 `Picked` 竞争过滤，或者大量放行了单肽段 `One-hit wonders` | 开启 `philosopher filter --sequential --picked --prot 0.01`，在差异标志物筛选前要求 `≥ 2` 条独立 `Razor + Unique` 肽段，或对单肽蛋白逐张核验 MS2 镜像谱 |
| 某基因家族两个同源异构体中一个暴涨、另一个离奇缺失 | 共享肽段被 `Razor` 规则单向排他划归给总肽段更多的代表蛋白组，次要异构体缺少专属 `Unique` 肽段支撑 | 检索 `peptide.tsv` 中的 `Mapped Proteins` 列核对是否有专属 `Unique` 肽段；若无唯一肽证据，论文结论必须按 `Protein Group` 汇报，不可断言特定单一异构体 |
| 启用 `--picked` 后蛋白总数明显低于未启用版本，怀疑软件出错 | 正常现象——经典拼接诱饵法在长蛋白上存在偏倚，未去偏时会漏放更多假阳性蛋白 | 核查 `removed_decoys` 与蛋白级经验 `q-value` 曲线；坚持以 `Picked Protein FDR ≤ 1%` 为最终发布口径，切勿为追求“多报几百个蛋白”而放宽蛋白级 FDR |

---

## 关联关键词卡

* [目标诱饵库FDR与PSM到蛋白级膨胀](../关键词库/质谱蛋白与代谢组/目标诱饵库FDR与PSM到蛋白级膨胀.md)
* [蛋白推断简约原则与Razor共享肽分配](../关键词库/质谱蛋白与代谢组/蛋白推断简约原则与Razor共享肽分配.md)
* [质谱常见污染库cRAP与胰酶角蛋白过滤](../关键词库/质谱蛋白与代谢组/质谱常见污染库cRAP与胰酶角蛋白过滤.md)
