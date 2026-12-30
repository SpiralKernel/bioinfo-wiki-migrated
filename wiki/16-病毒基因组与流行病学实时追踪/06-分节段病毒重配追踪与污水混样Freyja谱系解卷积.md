---
title: "混合样本中的组成比例与个体差异"
topic: "16-病毒基因组与流行病学实时追踪"
updated: "2026-12-30"
aliases: ["分节段病毒重配追踪与污水混样 Freyja 谱系解卷积"]
---

# 混合样本中的组成比例与个体差异

> 把几份来源不同的记录合成一个样本，最后得到一个 30% 的比例。这个数可以概括混合物里的份额，但能不能说有 30% 的人具有相应特征？

这取决于每个人贡献的量是否相同，以及哪些人实际上进入了统计。混合物中的信号占比和人群中的人数占比有不同的[分母](../关键词库/统计与实验设计/分母归一化与相对丰度.md)。

## 一、甲型流感 `8` 节段重配（Reassortment）与严禁串联拼接的“Concatenation Bias”

两组各有 10 人。第一组每人交来 1 份记录，第二组每人交来 4 份。按人数，第二组占一半。按记录，第二组占 $40/(10+40)=80\%$。从混合材料里的记录份额推断人数份额，缺少了每个人贡献多少的信息。

不同于连续一条整 RNA 的新冠，甲型流感病毒（`IAV`）的基因组拆分成彼此物理独立包裹进病毒颗粒的 **`8` 段负链单股 RNA**（按长度大致依次编码 `PB2, PB1, PA, HA, NP, NA, MP, NS`）（图 16-06-1）：

![甲型流感8个RNA节段独立重配机制与HA对比NA或PB2系统发育树拓扑冲突Tanglegram](assets/16-06-influenza-8segment-reassortment.svg)

1. **抗原漂移（Drift） vs 基因重配抗原转换（Antigenic Shift / Reassortment）**：
   * 当一头猪或一只候鸟（混血“搅拌器”）同一时间被两种截然不同的流感毒株共同感染时，新组装出芽的子代病毒颗粒会像洗扑克牌一样随机把人类毒株的内部聚合酶骨架（`PB2/PB1/PA`，可能携哺乳动物适应突变如 `PB2 E627K`）与禽流感的全新表面糖蛋白抗原（`HA` / `NA`）打包重配到同一个新病毒体中，引发跨物种大流行！
2. **为什么死活不能先“首尾串联拼接成一条超长基因再构树”？（`Concatenation Bias`）**（图 16-06-2）：
   * **错误做法**：很多初学者把同一个流感毒株的 8 段 FASTA 首尾用分隔符连成一条 ~`13.5 kb` 长序列直接放进 `IQ-TREE` 画一棵“全基因组进化树”。
   * **毁灭性后果**：
     1. **掩盖重配事实**：既然 `HA` 树说该毒株是 H5 禽祖宗，而同一颗病毒的 `PB2` 树说它明明源自人季节性 H1N1，串联树为了强行统一成一棵单一拓扑结构，只能折中拉扯出一条在自然进化历史上 **从未真实存在过的虚假长枝位置与假单系分支**！
     2. **违背进化速率同质假设**：面临宿主强中和抗体追杀的表面抗原 `HA / NA` 进化速率远快于保守内部聚合酶 `PB2 / MP`（两者且常有高度共适应约束 `PB1-PB2-HA constellation`），强行混池违反常规极大似然单一矩阵假定引发长枝吸引偏误。
   * **正确追踪铁律——逐节段独立建树与拓扑冲突对照（`Phylogenetic Incongruence / Tanglegram / TreeSort`）**：必须分别对 `8` 个节段（至少核心 `HA, NA, PB2, PB1, PA, NP, MP, NS`）独立执行 **`MAFFT`** 多序列比对并由 `IQ-TREE` 独立构树，绘制 `HA vs NA` 或 `HA vs PB2` **连线纠缠图（`Tanglegram`）** 或成对进化距离散点冲突检验——连线大批斜跨跳跃换簇位置，即是无可辩驳的跨节段重配物理铁证！

![分节段病毒强行串联产生Concatenation Bias假分支vs逐节段建树检查拓扑冲突](assets/16-06-concatenation-bias-vs-incongruence.svg)

---

## 二、社区污水基因组流行病学与 `Freyja`（Karthikeyan 等, *Nature* 2022）解卷积

随着临床大规模核酸检测收缩、大量无症状感染不去医院采样，传统临床监测彻底出现“检测盲区与严重滞后”。下水道污水池汇聚了一个社区乃至整栋机场航站楼成千上万人每天排出的完整病毒痕迹——**同一管污水里往往同时漂浮着 `15% BA.5 + 45% XBB.1.5 + 40% JN.1` 混合鸡尾酒！**（图 16-06-3）：

![社区混合污水样本变异株比例混合与Freyja条码矩阵对数深度加权L1解卷积提前预警](assets/16-06-freyja-wastewater-deconvolution.svg)

1. **为什么常规共识工具拿到污水测序全盘瞎掉？**
   * `ivar consensus` 或 `Pangolin` 的逻辑是“每个位点挑超过半数的唯一赢家碱基写入唯一序列”。当 `50% 毒株 A + 50% 毒株 B` 混合测序时，共识流程拼出来的既不是 A 也不是 B，而是一条在全世界根本不存在、到处混着报错乱跳突变位点的“混合僵尸伪序列”！
2. **`Freyja`（UC San Diego 团队 Karthikeyan 等, *Nature* 2022）解卷积数学原理**：
   * **完全抛弃合成单条假共识序列！** 首先靠 **`UShER`** 全球突变进化树预先抽提全宇宙成千上万已知病毒谱系各自的 **谱系定义突变“特征条码库（Lineage-defining Mutation Barcode Matrix $A$）”**。
   * 对污水测序比对出的全基因组突变位点等位频率观测向量 $y$（例如某特异突变实测频率为 `32.4%`，并按该位点测序深度取对数权重 $w_i$）：`Freyja` 构造并求解受物理非负与总和为 1 约束的 **对数深度加权的 `L1` 最小绝对偏差（Weighted L1 / LAD）凸优化问题**（相比普通最小二乘对单个扩增子测序误差或离群突变位点更稳健）：
     $$\min_{x \ge 0,\; \sum_j x_j = 1} \sum_i w_i \left| (A x)_i - y_i \right|$$
   * **核心科研突破与应用价值**：
     * 一举将混合复杂污水中同时隐藏的数十条具体子谱系精确拆算出各自的 **相对百分比组成（如 `KP.3 = 42.1%, JN.1 = 38.6%, ...`）**；
     * *Nature* 原文（Karthikeyan 等, 2022）长达 295 天的真实城市追踪实证显示：高敏扩增子污水测序联合 **`Freyja`**，能够**比临床基因组监测（Clinical Genomic Surveillance）发现新谱系的时间提前最多 14 天（约 `1–2` 周）**精准捕捉到 Alpha / Delta 等重点关切变种在社区内的隐匿早期爬坡轨迹，实现极低成本的群防早期预警闭环！

---

## 三、实战工作流模板

### 3.1 甲型流感逐节段独立构树（拒绝串联）& 污水混样 `Freyja` 解卷积全流程

```bash
# 路线 A：甲型流感 8 节段独立比对与建树（严禁先拼接成单条超长序列再构树！）
mkdir -p seg_trees
for seg in PB2 PB1 PA HA NP NA MP NS; do
  mafft --auto --thread 8 "fasta_by_seg/${seg}.fasta" > "seg_trees/${seg}.aln.fasta"
  iqtree2 -s "seg_trees/${seg}.aln.fasta" -m GTR+G -nt AUTO -bb 1000 --prefix "seg_trees/${seg}"
done

# 路线 B：污水混样 Freyja 条码更新、变异/深度提取、L1 凸优化解卷积与时序聚合可视化
# 1. 拉取最新 UShER 衍生谱系突变条码矩阵（默认支持 SARS-CoV-2；其他病原可用 --pathogen 指定）
freyja update

# 2. 对每份已去引物并排序的污水 BAM 提取全基因组等位频率与深度文件
mkdir -p freyja_demix
for bam in trimmed_bams/*.trimmed.sorted.bam; do
  sample=$(basename "${bam}" .trimmed.sorted.bam)
  freyja variants "${bam}" \
    --variants "freyja_demix/${sample}_vars.tsv" \
    --depths "freyja_demix/${sample}_depths.tsv" \
    --ref ref/MN908947.3.fa

  # 3. 基于对数深度加权 L1 凸优化反推混合谱系占比（--eps 过滤 <1% 极微噪点）
  freyja demix \
    "freyja_demix/${sample}_vars.tsv" \
    "freyja_demix/${sample}_depths.tsv" \
    --output "freyja_demix/${sample}_demix.tsv" \
    --eps 0.01
done

# 4. 聚合多日期污水样本解卷积结果并绘制谱系动态演替堆叠图
freyja aggregate freyja_demix/ --output results/wastewater_aggregated.tsv
freyja plot results/wastewater_aggregated.tsv \
  --lineages \
  --output results/wastewater_lineage_dynamics.png
```

### 3.2 Python 实战：跨节段拓扑/距离不一致重配检测（对比 `HA` 与 `PB2` 进化树近邻冲突）

```python
import numpy as np
import pandas as pd
from Bio import Phylo
from scipy.stats import spearmanr

def detect_segment_reassortment(tree_a_path: str, tree_b_path: str, z_cutoff: float = 2.0):
    """
    对比两个独立节段进化树（如 HA vs PB2）在共同毒株上的成对进化距离（Patristic Distance）：
      1) 计算全局两树距离矩阵的 Spearman 秩相关性；
      2) 逐毒株核算其在树 A 与树 B 中标准化成对距离差的均方根偏差（RMSD）及最近邻排名冲突，
         快速定位高嫌疑跨节段重配毒株（供进一步绘制 Tanglegram 或 TreeSort 验证）。
    """
    ta = Phylo.read(tree_a_path, "newick")
    tb = Phylo.read(tree_b_path, "newick")
    taxa = sorted(set(t.name for t in ta.get_terminals()) & set(t.name for t in tb.get_terminals()))
    n = len(taxa)

    def _dist_mat(tree, names):
        mat = np.zeros((len(names), len(names)), dtype=float)
        for i in range(len(names)):
            for j in range(i + 1, len(names)):
                d = float(tree.distance(names[i], names[j]))
                mat[i, j] = mat[j, i] = d
        return mat

    da, db = _dist_mat(ta, taxa), _dist_mat(tb, taxa)
    triu = np.triu_indices(n, k=1)
    rho, pval = spearmanr(da[triu], db[triu])

    # Z-score 标准化消除 HA（高进化速率）与 PB2（保守低速率）的绝对枝长量纲差异
    za = (da - da[triu].mean()) / max(da[triu].std(), 1e-9)
    zb = (db - db[triu].mean()) / max(db[triu].std(), 1e-9)
    diff = np.abs(za - zb)

    records = []
    for i, strain in enumerate(taxa):
        # 检查该毒株在节段 A 的最近邻，在节段 B 中是否跌落到远端簇（排名突增）
        order_a = np.argsort(da[i])
        nn_in_a = order_a[1]  # 排除自身（索引 0）
        rank_in_b = int(np.where(np.argsort(db[i]) == nn_in_a)[0][0])
        rmsd_z = float(np.sqrt(np.mean(np.delete(diff[i], i) ** 2)))
        records.append((strain, taxa[nn_in_a], rank_in_b, round(rmsd_z, 3)))

    res = pd.DataFrame(records, columns=["strain", "closest_in_segA", "rank_of_nnA_in_segB", "patristic_z_rmsd"])
    res["reassortant_candidate"] = (res["patristic_z_rmsd"] >= z_cutoff) | (res["rank_of_nnA_in_segB"] >= max(3, int(n * 0.2)))
    return {"global_spearman_rho": round(float(rho), 3), "p_value": float(pval)}, res.sort_values("patristic_z_rmsd", ascending=False)
```

---

## 四、常见排障自查表

| 典型故障现象 | 高概率底层根因 | 立即核查与工程修复动作 |
|---|---|---|
| `freyja demix` 对污水样本输出大量零碎 `< 2%` 假谱系，或全部塌缩到古老祖先进化枝 | 污水 RNA 高度降解造成关键特征区（尤其是 `Spike`）覆盖度 `< 10×` 脱落，或本地 `freyja update` 条码矩阵滞后于当前新流行谱系 | 运行 `freyja update` 同步最新条码；检查 `*_depths.tsv` 的全基因组覆盖率（建议覆盖率 `≥ 60%–70%` 才参与正式占比趋势汇报）并设定合理 `--eps 0.01–0.02` |
| 污水测序误跑了常规 `ivar consensus + Pangolin`，结果报出罕见新重组体或高 `conflict` | 混合污水中多种流行株共同存在，共识工具按多数决硬拼出一条自然界不存在的嵌合假序列 | 严禁对多宿主混合污水样本产出单条共识序列去跑 `Pangolin`；必须直接以去引物 BAM 进入 `freyja variants → freyja demix` 进行多谱系比例解卷积 |
| 流感病毒 8 节段串联后建出的进化树自举支持率（Bootstrap）很低且冒出诡异长枝 | 样本中混入了跨谱系重配毒株，串联强制把相互矛盾的 `HA/NA` 与内部 `PB2/PB1` 演化历史硬拧成一棵单树（Concatenation Bias） | 拆分为 8 棵逐节段独立 ML 树，运行 `detect_segment_reassortment` 与 `Tanglegram` 定位拓扑冲突毒株；仅确认无重配的单一节段或同一纯系簇才可讨论联合演化 |
| 流感重配检测中某些毒株 `HA` 与 `PB2` 树冲突显著，但原始测序深度显示双峰杂合 | 该禽/猪宿主本身为两株流感病毒的同时“共感染（Co-infection）”，扩增后两节段碰巧分别抓到了不同毒株的共识，而非真正打包成单一重配颗粒 | 回查 8 个节段的原始 BAM `iSNV` 频率分布；若全基因组普遍存在 `30%/70%` 双峰杂合，须结合蚀斑纯化或单细胞测序才能确证稳定重配子代株 |

---

## 关联关键词卡

* [分节段病毒流感八节段重配与系统发育冲突](../关键词库/病毒基因组与流行病/分节段病毒流感八节段重配与系统发育冲突.md)
* [基因组串联偏倚ConcatenationBias陷阱](../关键词库/病毒基因组与流行病/基因组串联偏倚ConcatenationBias陷阱.md)
* [污水基因组监测Freyja突变条码谱系解卷积](../关键词库/病毒基因组与流行病/污水基因组监测Freyja突变条码谱系解卷积.md)
