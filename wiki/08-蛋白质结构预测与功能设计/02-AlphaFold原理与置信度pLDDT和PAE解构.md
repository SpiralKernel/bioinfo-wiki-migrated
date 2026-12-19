---
title: "02. AlphaFold 原理与置信度 pLDDT 和 PAE 解构"
topic: "08-蛋白质结构预测与功能设计"
order: 2
depth: "Evoformer/AF3 扩散、pLDDT 区间、PAE 域块与 ipTM 界面评估"
prerequisites: ["01. 蛋白质序列结构基础与同源建模原则", "双序列与多序列比对及远缘同源检索"]
updated: "2026-12-17"
---

# 02. `AlphaFold` 原理与置信度 `pLDDT` 和 `PAE` 解构

> **本篇定位**：自从 **`AlphaFold2 / AlphaFold3`（及开源极速版 `ColabFold`）** 问世，生物学家几乎不再需要手动折腾几十步同源拼接，随手粘贴一条序列就能得到原子级 3D 结构。然而新的学术灾难也随之暴发——**“把 `< 50 pLDDT` 的无序橙色飘带当成真实物理螺旋拿去做对接”、“看到整蛋白 `pTM = 0.85` 就宣布两个蛋白稳稳结合在一起，却完全没看 `ipTM = 0.25`”、“只读单一默认模型忽略多构象交替动态”**！本篇彻底拆解 `AF2/AF3` 内部几何机制与四大置信度指标的精确物理意义。
> **读完你将能**：① 看懂 `AF2`（**`Evoformer` 共演化 MSA 与残基对表征协同更新 + `IPA` 几何结构模块**）与 `AF3`（**`Pairformer` 轻量 MSA + 全原子扩散模型 Diffusion 涵盖小分子/核酸/离子**）核心差异；② 精准解码 **`pLDDT` 4 级色带**、**`PAE` $N\times N$ 块状热图**（域内 `<2 Å` vs 域间 `>25 Å` 柔性铰链绝对禁测跨距！）；③ 亲手算 **`0.8 × ipTM + 0.2 × pTM`**（识别 `pTM=0.85, ipTM=0.25 => 0.37` 的经典假复合物陷阱）并了解 **MSA 下采样（`AF-Cluster`）** 探索构象异质性边界。

---

## 1. 从序列共演化到三维扩散：`AF2 (Evoformer)` 与 `AF3 (Diffusion)` 架构跃迁

`AlphaFold` 能够以接近晶体解析精度的水平从头折叠，背后依靠两套物理与演化直觉（详参 [AlphaFold2 演化矩阵 Evoformer 与 AF3 扩散](../关键词库/结构与设计/AlphaFold2演化矩阵Evoformer与AF3扩散.md)）：

1. **`AlphaFold2` 的核心引擎（`MSA + Pair Representation → Evoformer → IPA`）**：
   * **共演化信号（Co-evolution）**：如果两条空间上紧密咬合接触的氨基酸残基在亿年演化里发生了一次体积增大突变，另一位点往往会出现体积缩小补偿突变以保住核心不被撑破！`AF2` 首先靠 `MMseqs2`（ColabFold）或 `JackHMMER / HHblits` 搜出深度多序列比对（`MSA`），再用 **`Evoformer`** 让一维进化树约束与二维残基配对表征（Pair representation，借助三角乘法更新与三角自注意力传播配对几何自洽信息，而非受硬性三角不等式约束的物理距离矩阵）来回交叉互喂 48 层信息；
   * **不变点注意力（`IPA`, Invariant Point Attention）**：直接把残基看作三维空间刚体三角架（$\mathrm{N–C}_\alpha\text{–C}$ 局部坐标系），确保整个网络对三维刚体全局旋转与平移严格等变！
2. **`AlphaFold3` 的通用生物分子泛化（`Pairformer + Diffusion`）**：
   * 大幅缩减昂贵的 `MSA` 轨道并升级为以配对表征为核心的 **`Pairformer`**；
   * 用全原子坐标 **条件扩散生成模型（Diffusion Module）** 取代仅限氨基酸的骨架三角架 `IPA`，直接把**蛋白 + DNA/RNA + 小分子配体 + 金属离子 + 共价糖基化修饰**拉进同一套三维坐标系一起去噪生成！同时引入随机性（相同种子外采样多样性提高，需多 seed 验证且扩散采样在极无序区仍可能产生伪局部螺旋幻觉！）。

![AlphaFold2 Evoformer/IPA 架构 vs AlphaFold3 Pairformer/Diffusion 多分子协同机制图](assets/08-02-af2-evoformer-and-af3-diffusion.svg)

---

## 2. 置信度铁律：逐残基 **`pLDDT`** 与残基对误差矩阵 **`PAE`**

拿到预测模型 `.cif/.pdb` 与伴随 `.json` 后，**绝不能只盯着彩色卡通图看美感**，必须联合审查两张标尺（详参 [置信度 pLDDT 区间与 PAE 相对误差矩阵](../关键词库/结构与设计/置信度pLDDT区间与PAE相对误差矩阵.md)）：

### 2.1 `pLDDT`（0–100，局部局域距离差预测）：只管“我这一小块自身折叠对不对”
* 注意区分粒度：**`AF2` 输出逐残基（per-residue）`pLDDT`**，而 **`AF3` 将粒度细化为逐原子（per-atom）`pLDDT` 与按 token（残基/配体原子）对齐的 `PAE`**！
* **`pLDDT > 90`（深蓝，极高可信）**：骨架通常可靠，大多数侧链构象可信，但**关键结合位点残基的精确旋转异构体（Rotamer）仍不可仅凭高 pLDDT 想当然**；
* **`70 ≤ pLDDT ≤ 90`（浅蓝，骨架可信）**：二级结构与主链骨架拓扑可靠，可用于总体结构对照（侧链构象仍有明显摆动空间）；
* **`50 ≤ pLDDT < 70`（亮黄，低置信度）**：需高度谨慎——常对应真实柔性环或部分欠稳定区；
* **`pLDDT < 50`（橙色，极低置信度 / 飘带）**：**高度提示固有无序区域（IDR）、缺乏必要相互作用配对/辅因子上下文、或处于特定状态依赖构象！** 请记住：**这些漂浮在三维空间里的“细长橙色意大利面条”并不代表稳定的物理静态位置**，在做后续可视化、体积或分子对接盒子设定前常须裁除或设屏蔽并核实生物学上下文！

### 2.2 `PAE`（Predicted Aligned Error，单位 `Å`）：唯一判断“两个结构域相对位置可不可信”的金镜
假设某个 `200 aa` 蛋白包含两个独立紧实折叠结构域：`D1 (1–100)` 与 `D2 (101–200)`，中间由柔性接头连接：
* 两个结构域内部各自 **`pLDDT` 均高达 `93`（全片深蓝）**，但在 `200 × 200` `PAE` 热图上会呈现出清晰的 **`2×2` 棋盘方块**（图以横轴为待评估残基、纵轴为对齐基准残基）：
  * **对角块 `(D1, D1)` 与 `(D2, D2)` 呈现深绿（`PAE < 2 Å`）**：各自结构域内部三维排布稳如泰山；
  * **非对角交互块 `(D1, D2)` 与 `(D2, D1)` 一片灰白（`PAE > 25 Å`）**：说明预测模型虽然把左右两半球各自叠对了，但**对这两块域的相对空间取向完全没有把握**（注意：高域间 PAE 既可能是真实柔性铰链摆动，也可能是缺乏共演化对接证据，单靠 PAE 本身不能断定铰链运动物理特征）。因此**严禁测量跨过灰白块的“两个结构域残基间绝对距离”或者直接在它们夹缝里硬塞结合口袋！**

![pLDDT 4 级区间色带语义及双域蛋白 PAE 对角块(<2Å) vs 域间误差(>25Å)解析图](assets/08-02-plddt-bands-and-pae-blocks.svg)

---

## 3. 复合物陷阱 **`ipTM` vs `pTM`** 与动态构象采样子采样

拿 `AlphaFold-Multimer` 或 `AF3` 预测两个蛋白 `A–B`（或蛋白–配体）结合复合物时，最常见的致命误读是只看 `pTM` 而不看界面专项分 `ipTM`，或直接拿自信分取代真实物理结合判据（详参 [复合体界面评估 ipTM 与构象异质性](../关键词库/结构与设计/复合体界面评估ipTM与构象异质性.md)）：
* **综合排序分公式（须严格区分 `AF2-Multimer` 与 `AF3`！）**：
  * **`AlphaFold-Multimer` 排序分**：
    $$
    \mathrm{Ranking\text{ }Score}_{\text{AF2-Multimer}} = 0.8 \times \mathrm{ipTM} + 0.2 \times \mathrm{pTM}.
    $$
  * **`AlphaFold3` 复合体 `ranking_score`** 额外引入无序占比奖励与严重原子冲突重罚：$\mathrm{Ranking\text{ }Score}_{\text{AF3}} = 0.8 \times \mathrm{ipTM} + 0.2 \times \mathrm{pTM} + 0.5 \times \mathrm{fraction\_disordered} - 100 \times \mathrm{has\_clash}$，因此仅凭 `pTM` 与 `ipTM` 无法还原完整 `AF3` 排序！
* **算例拆解（识别“高单体分掩盖低界面置信”陷阱）**：
  * **低界面置信候选 A**：蛋白 `A`（400 aa）和 `B`（400 aa）各自单体叠得极好，撑起整场预测 **`pTM = 0.85`**，但跨链界面几乎无把握、PAE 跨链全飘灰白——**`ipTM = 0.25`** $\implies$ `AF2-Multimer` 排序分仅为 $0.8\times 0.25 + 0.2\times 0.85 = \mathbf{0.370}$（绝对不可把单体折叠漂亮误读为界面结合可信！）；
  * **高界面置信候选 B**：**`pTM = 0.82, ipTM = 0.85`** $\implies$ `AF2-Multimer` 综合得分 **`0.844`**！通常经验门槛：**`ipTM > 0.8`** 为高可信预测界面，**`0.6–0.8`** 为灰区（须结合跨链实际接触残基对上的 `PAE < 5 Å` 检查，注意小肽配体或极不对称短链对接时全局 `ipTM` 可能偏严苛，可辅看局部界面分 `ipSAE`）；**`< 0.6`** 界面预测极不可信——**而无论 `ipTM` 多高，两个蛋白在生理条件下是否真正结合，最终仍必须由 `SPR/BLI/Co-IP` 等独立湿实验证据裁决！**

> **警惕“静态水晶球偏倚”与 `MSA Subsampling` 探索边界**：
> 许多激酶、GPCR 与转运蛋白在活体里在“开放 / 闭合（DFG-in / DFG-out）”或“失活 / 激活”两种能量近似态之间来回切换，而默认全量深 `MSA` 下 `AF2` 往往偏爱 PDB 训练集高频态。通过调节 MSA 聚类预算（如 `ColabFold --max-msa 16:32` 指定 `max-seq:max-extra-seq`，或 **`AF-Cluster`** 按进化聚类分组馈入不同支系 MSA），能够诱导模型提出多种候选备择构象假设——但注意：**MSA 子采样本身产生的是备择构象假设，不能直接确定真实物理构象群体分布比例或自由能大小！**

![AF2-Multimer 中 pTM=0.85 但 ipTM=0.25 (综合 0.37) 低界面置信陷阱及 MSA 子采样探索多构象假设图](assets/08-02-iptm-ranking-trap-and-msa-subsampling.svg)

---

## 4. 实战工作流模板：`ColabFold` 批预测、MSA 子采样与提取 `pLDDT / PAE / ipTM`

```bash
# --- 模块 A：localcolabfold 极速批量预测（单体与 A:B 多聚体统一用 ":" 分隔链序列） ---
# 准备 complex.fasta（表头写 >complex1，序列行用 "MAAA...:MVVV..." 用英文冒号隔开两条链！）
# 注意：ColabFold v1.5.5 开启 --amber 且未设 --num-relax 时默认松弛全部模型；仅需前 1 名可显式加 --num-relax 1
colabfold_batch \
  complex.fasta \
  af_multimer_out/ \
  --model-type alphafold2_multimer_v3 \
  --num-recycle 6 \
  --num-seeds 3 \
  --amber --num-relax 1 \
  --use-gpu-relax

# --- 模块 B：如怀疑蛋白具有多构象切换（如激酶激活/失活），通过 MSA 子采样参数 (max-seq:max-extra-seq) + Dropout 采样备择构象 ---
colabfold_batch \
  kinase.fasta \
  kinase_alt_confs/ \
  --max-msa 16:32 \
  --num-seeds 16 \
  --use-dropout \
  --num-recycle 3

# --- 模块 C：自动审计每个输出模型的 pLDDT、pTM、ipTM 与双向跨链 PAE（严格显式检查缺字段与空结果！） ---
python3 - <<'PY'
import glob, json

paths = sorted(glob.glob('af_multimer_out/*_scores_rank_*.json'))
if not paths:
    raise FileNotFoundError("未找到 *_scores_rank_*.json 输出文件，请检查输入目录！")

len_A = 400  # 请替换为输入 FASTA 第一条链（A 链）的实际氨基酸长度，以切分跨链 PAE 矩阵
for p in paths:
    with open(p) as fh:
        d = json.load(fh)
    ptm, iptm, plddt, pae = d.get('ptm'), d.get('iptm'), d.get('plddt'), d.get('pae')
    if ptm is None or iptm is None or not plddt:
        print(f"{p}: [缺失关键字段 ptm/iptm/plddt]，请核查模型类型（单体无 iptm）")
        continue
    # 注：ColabFold *_scores_rank_*.json 中 ptm/iptm 常已舍入到两位小数，重算分仅作近似复核
    rank_score = 0.8 * iptm + 0.2 * ptm
    mean_plddt = sum(plddt) / len(plddt)
    pae_info = "PAE缺失"
    if pae is not None and len(pae) > len_A:
        ab = [v for row in pae[:len_A] for v in row[len_A:]]
        ba = [v for row in pae[len_A:] for v in row[:len_A]]
        cross = ab + ba  # 全跨链块统计；正式审计建议进一步限定在实际跨链接触残基对上汇总！
        pae_info = f"cross_PAE_min={min(cross):.2f}Å, cross_PAE_mean={sum(cross)/len(cross):.2f}Å"
    print(f"{p}: mean_pLDDT={mean_plddt:.1f}, pTM={ptm:.2f}, ipTM={iptm:.2f}, approx_AF2M_rank={rank_score:.3f}, {pae_info}")
PY
```

---

## 5. 配套关键词与参考文献

### 本篇关联关键词卡片
* **AlphaFold 与置信度解构（本篇新增）**：[AlphaFold2 演化矩阵 Evoformer 与 AF3 扩散](../关键词库/结构与设计/AlphaFold2演化矩阵Evoformer与AF3扩散.md) · [置信度 pLDDT 区间与 PAE 相对误差矩阵](../关键词库/结构与设计/置信度pLDDT区间与PAE相对误差矩阵.md) · [复合体界面评估 ipTM 与构象异质性](../关键词库/结构与设计/复合体界面评估ipTM与构象异质性.md)
* **前序衔接**：[拉氏构象图 Ramachandran 与结构暮光区](../关键词库/结构与设计/拉氏构象图Ramachandran与结构暮光区.md) · [结构相似性度量 RMSD 与 TM-score](../关键词库/结构与设计/结构相似性度量RMSD与TM_score.md) · 延伸：[复合体设计自洽验证](../关键词库/结构与设计/自洽筛选scRMSD与DMS高通量实验验证.md)

### 参考文献
1. **Jumper J, Evans R, Pritzel A, et al. (2021).** *Highly accurate protein structure prediction with AlphaFold.* Nature 596:583–589.
2. **Abramson J, Adler J, Dunger J, et al. (2024).** *Accurate structure prediction of biomolecular interactions with AlphaFold 3.* Nature 630:493–500.
3. **Mirdita M, Schütze K, Moriwaki Y, Heo L, Ovchinnikov S, Steinegger M (2022).** *ColabFold: making protein folding accessible to all.* Nature Methods 19:679–682.
4. **Wayment-Steele HK, Ojoawo A, Otten R, et al. (2024).** *Predicting multiple conformations via sequence clustering and AlphaFold2 (AF-Cluster).* Nature 625:832–839.
