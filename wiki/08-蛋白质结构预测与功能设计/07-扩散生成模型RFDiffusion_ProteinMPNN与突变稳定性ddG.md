---
title: "07. 扩散生成模型 RFdiffusion、ProteinMPNN 与突变稳定性 ΔΔG"
topic: "08-蛋白质结构预测与功能设计"
order: 7
depth: "SE(3) 骨架扩散、ProteinMPNN/LigandMPNN 温度权衡、scRMSD/pAE 漏斗与 ΔΔG 反对称性"
prerequisites: ["02. AlphaFold 原理与置信度 pLDDT 和 PAE 解构", "06. 理性蛋白功能设计与突变效应评估闭环"]
updated: "2026-12-21"
---

# 07. 扩散生成模型 RFdiffusion、ProteinMPNN 与突变稳定性 ΔΔG

> **本篇定位**：[专题八第 06 篇](06-理性蛋白功能设计与突变效应评估闭环.md) 建立了蛋白改造与湿实验验证的全局闭环；本篇进一步把**生成式从头设计（De Novo Design）**与**点突变热力学稳定性定量（$\Delta\Delta G$）**拆解到数学与工程实现层级。真实项目中最常栽在三个细节：**误设 `RFdiffusion` 的 contig 链映射或漏锁功能基序、把 `ProteinMPNN` 采样温度 $T$ 调太高导致序列失去折叠自洽性、以及用缺乏反对称性约束的机器学习模型预测 $\Delta\Delta G$ 导致反向突变完全违背热力学第一定律！**
> **读完你将能**：① 理解 `RFdiffusion` 在刚体群 $\mathrm{SE}(3)$ 上做骨架去噪扩散的几何直觉与三大任务模式；② 掌握 `ProteinMPNN / LigandMPNN` 的温度 $T$–恢复率–多样性权衡与计算过滤漏斗（`scRMSD < 2.0 Å`、`pLDDT > 80`、`pAE_interaction < 10`）；③ 运用正反突变反对称校验（$\Delta\Delta G_{A\to B} = -\Delta\Delta G_{B\to A}$）审计 `FoldX` 与 `ThermoMPNN` 预测可靠性。

---

## 1. $\mathrm{SE}(3)$ 等变骨架扩散模型：`RFdiffusion` 的几何直觉与三大模式

传统分子坐标扩散在欧氏空间 $\mathbb{R}^{3N}$ 中逐原子加噪，极易破坏肽键键长与手性。**`RFdiffusion`**（Watson et al., 2023）沿用 `AlphaFold2` / `RoseTTAFold` 的**残基刚体帧（Residue Frame）**表示：把每个氨基酸主链的 `N–CA–C` 原子抽象为一个位于特种欧氏群 $T_i = (R_i, x_i) \in \mathrm{SE}(3)$ 的局部坐标系（$R_i \in \mathrm{SO}(3)$ 为三维旋转矩阵，$x_i \in \mathbb{R}^3$ 为 $\mathrm{C}_\alpha$ 平移坐标）。
* **前向加噪**：在平移空间施加标准三维高斯扩散，在旋转流形 $\mathrm{SO}(3)$ 上施加布朗运动（IGSO(3) 分布），经 $T$ 步后骨架退化为均匀随机旋转的原子云；
* **反向去噪与 $\mathrm{SE}(3)$ 等变性**：由微调自 `RoseTTAFold` 的等变网络预测洁净骨架 $\hat{x}_0$——无论把输入靶蛋白整体旋转或平移多少度，去噪生成的结合骨架都随之精确同步变换，不依赖人工绝对坐标系。

| 设计任务模式 | 核心工程目标 | Contig 语法关键要点 | 典型应用场景 |
|---|---|---|---|
| **无条件生成（Unconditional）** | 仅给长度范围，从纯噪声采样全新自然界不存在的拓扑折叠 | `'contigmap.contigs=[100-150]'` | 新型对称纳米笼、高热稳支架库 |
| **基序支架（Motif Scaffolding）** | 固定已知活性中心/抗原表位几何，在两侧长出支撑骨架 | `'contigmap.contigs=[15-30/A10-25/15-30]'`（锁定 A 链 10–25） | 疫苗表位展示、金属酶催化三联体移植 |
| **靶点结合体（Binder Design）** | 固定靶蛋白（可截短至结合域省显存），针对指定 `hotspot` 长出互补结合体 | `'contigmap.contigs=[A1-140/0 65-95]'` + `ppi.hotspot_res=[A42,A45,A78]` | 纳米抗体替代、细胞因子拮抗剂 |

> [!CAUTION]
> **链 ID 重排暗坑**：`RFdiffusion` 默认把新生成的去噪链写为输出 PDB 的 **`A` 链**，而把原始输入靶标（原本是 `A` 链）顺延重排为 **`B` 链**！进入下游 `ProteinMPNN` 与 `AF2` 前，务必核对输出 PDB 链号与 `.trb` 映射字典，切勿凭直觉把靶标序列当成 binder 改写掉。

---

## 2. 逆折叠 `ProteinMPNN / LigandMPNN` 与采样温度 $T$ 的权衡

骨架确定后，需要通过**逆折叠（Inverse Folding）**为其填充氨基酸序列。**`ProteinMPNN`**（Dauparas et al., 2022）将骨架建模为 $k$ 近邻残基图（$k\text{-NN}$ 捕捉主链 `N/CA/C/O` 及虚拟 $\mathrm{C}_\beta$ 间距离），以随机解码顺序做自回归条件采样：
$$
P(s_i \mid s_{<i}, \mathcal{X}; T) = \frac{\exp(z_{i,a} / T)}{\sum_{a'=1}^{20} \exp(z_{i,a'} / T)}.
$$
* **温度 $T$ 的物理与工程权衡**：
  * **$T = 0.1$（常规推荐）**：概率分布尖锐，接近最大后验解码，天然骨架上的序列恢复率（Sequence Recovery）可达 **~50%–52%**，结构自洽率高、表达成功率稳健，但同骨架采出的多条序列相似度较高；
  * **$T = 0.2\text{--}0.3$（多样性探索）**：平滑分布增加表面与非核心区突变多样性，利于避开免疫原性或专利序列碰撞，但过高（如 $T \ge 0.5$）会显著拉高疏水核心错配率与重折叠失败率；
* **何时必须升级到 `LigandMPNN`（Dauparas et al., 2025）**：`ProteinMPNN` 眼里只有蛋白主链，**完全看不见小分子配体、血红素辅因子、金属离子或 DNA/RNA**！设计小分子结合蛋白或酶口袋时，必须改用能显式编码异源原子坐标与元素类型的 **`LigandMPNN`**，才能让口袋侧链精准形成氢键、$\pi\text{-}\pi$ 堆积与金属配位。

---

## 3. 计算过滤漏斗：`scRMSD`、`pLDDT` 与 `pAE_interaction`

生成数百至数千条设计后，绝不能仅凭逆折叠负对数似然（MPNN Score）送合成，必须经过独立正向折叠模型的**自洽过滤漏斗**（详见[专题八第 02 篇](02-AlphaFold原理与置信度pLDDT和PAE解构.md)与[自洽筛选 scRMSD 与 DMS 高通量实验验证](../关键词库/结构与设计/自洽筛选scRMSD与DMS高通量实验验证.md)）：
1. **单链骨架自洽（单体 / Motif）**：用 `ESMFold` 或单序列 `AlphaFold2`（无 MSA 模式）复折叠，要求设计骨架与复折叠结构的 $\mathrm{C}_\alpha$ 偏差 **`scRMSD < 2.0 Å`**、全链平均 **`pLDDT > 80`**（严格项目常设 `> 85`），基序支架任务还须额外验证固定基序局部 `motif_RMSD < 1.0 Å`；
2. **靶点结合体复合物过滤（`AF2 initial_guess`, Bennett et al., 2023）**：直接拿 `AF2-Multimer` 无先验盲折从头结合体往往效率低；工业标准做法是将 `RFdiffusion` 靶标–结合体坐标作为 **`initial_guess`** 输入 `AF2`（单序列给 binder、配模板给 target），核心硬门槛为：
   * 跨链界面预测对齐误差 **`pAE_interaction < 10 Å`**（最关键的湿实验命中强预测因子！）；
   * 靶标对齐后结合体偏差 `target_aligned_binder_RMSD < 2.0 Å`，结合体自身 **`pLDDT > 80`**（界面 `ipTM > 0.8` 可作辅助校验）。

---

## 4. 点突变热力学稳定性 $\Delta\Delta G$ 与防反对称性泄漏

在稳定化改造中（符号定义遵循 $\Delta\Delta G_{\text{fold}} = \Delta G_{\text{mut}} - \Delta G_{\text{wt}} < 0$ 为稳定，详见[突变稳定性 ddG 符号规范与活性稳定性权衡](../关键词库/结构与设计/突变稳定性ddG符号规范与活性稳定性权衡.md)），除了经典物理经验力场 **`FoldX`**，基于 `ProteinMPNN` 隐层表征迁移学习的 **`ThermoMPNN`**（Dieckhaus et al., 2024）已实现秒级全蛋白饱和 $\Delta\Delta G$ 扫描。

### 4.1 致命物理约束与手算校验：反对称性（Antisymmetry）
自由能是热力学态函数，与路径无关，因此从野生型 $A$ 突变为 $B$ 再突变回 $A$，必然严格满足：
$$
\Delta\Delta G_{A \to B} + \Delta\Delta G_{B \to A} = 0 \quad \Longleftrightarrow \quad \Delta\Delta G_{A \to B} = -\Delta\Delta G_{B \to A}.
$$
* **算例诊断（识别有偏模型与数据泄漏）**：天然蛋白经自然选择已高度稳定，公开实测库（如 `MegaScale` / `ProThermDB`）中约 **70%–80%** 的正向突变属于失稳突变（$\Delta\Delta G > 0$）。若某未约束的机器学习模型只记住了“但凡突变大概率给正值”的统计偏见，评估一对真实可逆突变时可能给出：
  * 正向预测 $\widehat{\Delta\Delta G}_{A\to B} = +1.80\text{ kcal/mol}$，把预测突变结构放回去再算反向突变却得出 $\widehat{\Delta\Delta G}_{B\to A} = +0.60\text{ kcal/mol}$！
  * 此时反对称偏差 $\langle\delta\rangle = 1.80 + 0.60 = \mathbf{+2.40\text{ kcal/mol}} \neq 0$（完美模型应满足 $\langle\delta\rangle \approx 0$ 且正反相关系数 $r_{\text{dir-rev}} \approx -1.0$）。
* **工程对策**：评估任何 $\Delta\Delta G$ 预测器时，必须在独立同源去重（`MMseqs2 ≤ 25%–30%`）测试集上同时跑**正向 + 反向突变双测**（如 `Ssym` 基准），或直接采用结构上内置反对称差分架构（如计算突变态与野生态表征差）的模型，并避开催化中心 `5–8 Å` 保护区。

---

## 5. 实战工作流：`RFdiffusion + LigandMPNN` 与过滤/反对称校验脚本

```bash
# 1. RFdiffusion 基序支架设计（固定 A10-A25 活性基序，两侧各长出 20-35 aa 骨架）
./scripts/run_inference.py \
  inference.output_prefix=outputs/motif_scaffold \
  inference.input_pdb=enzyme_motif.pdb \
  'contigmap.contigs=[20-35/A10-25/20-35]' \
  inference.num_designs=50

# 2. LigandMPNN（保留小分子/金属原子上下文，对骨架进行 T=0.1 逆折叠采样）
python run.py \
  --model_type "ligand_mpnn" \
  --pdb_path outputs/motif_scaffold_0.pdb \
  --out_folder outputs/lmpnn_seqs \
  --temperature 0.1 \
  --batch_size 8 \
  --number_of_batches 1 \
  --seed 42
```

```python
import pandas as pd
import numpy as np

# 3. 计算过滤漏斗：筛出同时通过 scRMSD / pLDDT / pAE_interaction 门槛的候选设计
scores = pd.read_csv("af2_initial_guess_metrics.csv")
passed = scores.query("scRMSD < 2.0 and pLDDT > 80.0 and pAE_interaction < 10.0")
print(f"漏斗通过率: {len(passed)}/{len(scores)} ({len(passed)/len(scores):.1%})")

# 4. ΔΔG 预测器反对称性审计（输入列: mut_id, ddg_forward, ddg_reverse）
ddg = pd.read_csv("ddg_antisymmetry_audit.csv")
delta_bias = (ddg["ddg_forward"] + ddg["ddg_reverse"]).mean()
r_dir_rev = np.corrcoef(ddg["ddg_forward"], ddg["ddg_reverse"])[0, 1]
print(f"平均反对称偏差 <δ> = {delta_bias:+.3f} kcal/mol (理想=0.000), r_dir-rev = {r_dir_rev:.3f} (理想=-1.000)")
```

---

## 6. 常见工程排障自查表 & 参考文献

| 常见故障现象 | 根因排查 | 修正对策 |
|---|---|---|
| `RFdiffusion` 生成结合体全部漂浮远离靶点或穿透靶标 | `ppi.hotspot_res` 编号与输入 PDB 实际链/残基号错位，或截短靶标时切丢了界面环 | 用脚本检查 PDB 实编号，选 3–5 个表面暴露疏水热区残基并在截短后核对坐标 |
| `ProteinMPNN` 采出序列经 `AF2` 复折叠 `scRMSD > 4 Å` | 采样温度 $T$ 过高（如 `0.5`）或忘记对生成骨架施加主链坐标微扰/固定基序 | 将 `--sampling_temp` 降至 `0.1`，每骨架采样 8–16 条序列再过自洽漏斗 |
| `FoldX` 算出的单点 $\Delta\Delta G$ 出现 `+15 kcal/mol` 异常尖峰 | 未先执行 `RepairPDB` 消除晶体结构初始范德华碰撞，导致假冲突放大 | 严格先跑 `foldx --command=RepairPDB`，且 `BuildModel` 设 `--numberOfRuns=3` 取均值 |
| 机器学习 $\Delta\Delta G$ 交叉验证 $r > 0.8$，实测湿实验几乎失效 | 训练集与测试集存在高同源蛋白泄漏，且模型仅学到“突变=失稳”单向偏置 | 改用 `MMseqs2 ≤ 25%` 聚类切分，并用反向突变检验 $\langle\delta\rangle$ 与 $r_{\text{dir-rev}}$ |

### 参考文献
1. **Watson JL, Juergens D, Bennett NR, et al. (2023).** *De novo design of protein structure and function with RFdiffusion.* Nature 620:1089–1100.
2. **Dauparas J, Anishchenko I, Bennett N, et al. (2022).** *Robust deep learning–based protein sequence design using ProteinMPNN.* Science 378(6615):49–56.
3. **Dauparas J, Lee GR, Pecoraro R, et al. (2025).** *Atomic context-conditioned protein sequence design using LigandMPNN.* Nature Methods 22:717–723.
4. **Bennett NR, Coventry B, Goreshnik I, et al. (2023).** *Improving de novo protein binder design with deep learning.* Nature Communications 14:2625.
5. **Dieckhaus H, Brocidiacono M, Randolph NZ, Kuhlman B (2024).** *Transfer learning to leverage larger datasets for improving protein stability prediction (ThermoMPNN).* PNAS 121(6):e2314853121.
6. **Pucci F, Bernaerts KV, Kwasigroch JM, Rooman M (2018).** *Quantification of biases in predictions of protein stability changes upon mutations.* Bioinformatics 34(21):3659–3665.
