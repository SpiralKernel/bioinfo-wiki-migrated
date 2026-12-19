#!/usr/bin/env python3
"""Build six editable teaching SVGs for Topic 10 Chapters 03–04."""

from argparse import ArgumentParser
import math
from pathlib import Path
import sys
import xml.etree.ElementTree as ET

sys.dont_write_bytecode = True

from plot_spatial_g12 import SVG, audit, badge, smart_card, smart_table
from plot_struct_g34 import (
    BLUE, CORAL, GOLD, GOLD_INK, INK, MINT, MUTED, PALE, ROOT, ROSE,
    SAND, SKY, TEAL, axes, center, key, pair,
)

OUT = ROOT / '10-空间组学与单细胞多模态整合/assets'
GRID = '#DFE7EC'
WHITE = '#FFFFFF'


def svg_sparkx_spatialde():
    s = SVG('10-03-svg-detection-sparkx-vs-spatialde.svg',
            '空间可变基因（SVG）检测：SPARK-X 无参投影与 SpatialDE 长度尺度',
            '常规 HVG 忽视物理坐标盲区；SPARK-X 11 核达线性扩展 O(N)，SpatialDE 区分点灶与宏梯度 ℓ', 920)
    pair(s, 678,
         ('非空间 HVG 盲区 vs SPARK-X（11 核 O(N) 投影）', 'H = I − 11ᵀ/n 中心化；T = tr[(HP_yH)(HP_SH)]/n'),
         ('SpatialDE 高斯过程长度尺度 ℓ 与测序深度混杂防线', '特征长度区分局部病灶 vs 梯度条带；须引入 X_in 协变量'))

    smart_card(s, 78, 266, 678, 134, SAND, '传统非空间 HVG 的视觉盲区',
               ('完全相同的一批基因均值与方差，可以随机散布如白噪声（非 SVG），',
                '也可以精确聚集在肿瘤侵袭前缘或淋巴滤泡（真 SVG）——HVG 对此完全失明。'), GOLD_INK)
    smart_card(s, 78, 418, 678, 210, MINT, 'SPARK-X 核心机制：非参数投影协方差 + 11 核 Cauchy 合并',
               ('• 构建中心化空间投影阵 P_S = S(SᵀS)⁻¹Sᵀ，复杂度从 O(N³) 降至线性 O(N)；',
                '• 组合 1 个线性核 + 5 个高斯变换核 + 5 个余弦周期核（共 11 个核并行检验）；',
                '• 最后以 Cauchy 组合输出单一稳健 P 值，抗零膨胀假阳且支持十万级切片。'), TEAL)
    smart_card(s, 78, 646, 678, 168, ROSE, '最强混杂告警：细胞占比梯度与边缘脱水总 UMI 梯度',
               ('只要上皮区集中在右侧、间质集中在左侧，或边缘测序更浅（UMI 少），',
                '即使管家基因也会报成极端 SVG！必须在 X_in 扣除 log_UMI 与细胞组成。'), CORAL)

    smart_card(s, 842, 266, 678, 300, SKY, 'SpatialDE 核衰减 K_ℓ = exp(−d² / (2ℓ²)) 物理含义', (), BLUE)
    xp, yp = axes(s, 932, 356, 510, 126, [0, 50, 100, 150, 200], [0, 0.5, 1.0], 200, 1.15,
                  '', '相关性 K_ℓ', ymin=0)
    center(s, 932 + 255, 356 + 126 + 56, '空间欧氏距离 d（沿用坐标单位）', 16, MUTED)
    for ell, col in ((20, CORAL), (90, TEAL)):
        pts = [(xp(d), yp(math.exp(-d * d / (2 * ell * ell)))) for d in range(0, 201, 5)]
        s.poly(pts, col, 3.0)
    key(s, 1245, 368, '短 ℓ=20：局部簇灶', CORAL)
    key(s, 1245, 396, '长 ℓ=90：皮层梯度', TEAL)

    smart_card(s, 842, 578, 678, 122, PALE, 'SpatialDE 运行前提（O(N³) 计算瓶颈）',
               ('须先经 NaiveDE.stabilize() 方差稳定及 regress_out() 剔除总 UMI 后拟合，',
                '并明确标注长度参数 ℓ 所继承的物理单位（µm vs 像素）。'), MUTED)
    smart_card(s, 842, 714, 678, 100, MINT, '选型要点：区分“空间诱导可塑性” vs “簇标志基因”',
               ('真正寻找微环境塑造基因时，应在单一主细胞群体内部跑条件 SVG 检验。',), TEAL)

    s.foot('SPARK-X 算法见 Zhu et al., Genome Biol 2021；SpatialDE 见 Svensson et al., Nat Methods 2018。')
    s.model(dict(
        spark_x=dict(complexity='O(N)', total_kernels=11,
                     kernel_breakdown=dict(linear=1, gaussian=5, cosine=5),
                     pvalue_combination='Cauchy combination', formula='T = tr[(H P_y H)(H P_S H)] / n'),
        spatialde=dict(complexity='O(N^3)', covariance='sigma_s^2 * K_l + sigma_e^2 * I',
                       requires_preprocessing=['NaiveDE.stabilize', 'regress_out_total_UMI']),
        confounders=['cell_type_composition', 'sequencing_depth_gradient'],
    ))
    return s.save()


def spatial_domains():
    s = SVG('10-03-spatial-domains-mrf-gnn-banksy.svg',
            '空间结构域识别：从“椒盐聚类”到 MRF、图注意力与 BANKSY 平滑',
            '常规 Leiden 忽略位置形成孤立噪点；空间平滑需谨防 GraphST 等过度抹除狭长免疫浸润边界', 920)
    pair(s, 678,
         ('四类空间聚域框架机制与边界对比', '如何将物理紧邻关系引入低维表征'),
         ('BANKSY 单参数 λ 连续切换效应与平滑警报', 'λ = 0.2（精细细胞型）vs λ = 0.8（宏微环境域）'))

    smart_table(s, (78, 206, 444, 756), 270, 62,
                ('空间域算法', '空间耦合与降维策略', '核心参数与固有盲区'),
                [('常规 Leiden', '仅凭基因表征构 kNN 图', '无坐标 → 切片充斥椒盐碎点'),
                 ('BayesSpace', 'Student-t + Potts MRF', '绑 Visium 格；spatialEnhance 为插值'),
                 ('STAGATE', '空间图注意力自编码器 GAT', 'rad_cutoff 对齐单位；防跨缝连边'),
                 ('GraphST', '图对比学习+平滑后处理', 'refinement=True 易擦除狭窄边界')],
                highlights=(2,), font_size=15)

    smart_card(s, 78, 594, 678, 220, ROSE, 'Refinement 过平滑灾害警示（GraphST / MRF）',
               ('肿瘤侵袭前缘往往只有 1–3 层细胞厚度或呈现散在渗入的 CD8+ 效应淋巴细胞；',
                '强行邻域多数投票平滑会把稀少前哨细胞全吸纳入周围大域！',
                '务必留档并列对比 refinement = False 原生嵌入聚类结果。'), CORAL)

    smart_card(s, 842, 266, 678, 152, SKY, 'BANKSY（Singhal 等, Nat Genet 2024）扩维公式',
               ('B = [ √(1−λ) · X_自身 ,  √(λ/2) · N_邻域均值 ,  √(λ/2) · N_Gabor梯度 ]',
                '无需繁重深度训练，仅凭调节混合权重 λ 即可切换关注层级：'), BLUE)

    for top, fill, ink, title, bar_ratio, txt in [
        (438, MINT, TEAL, '示例参数  λ = 0.2（低平滑）', 0.2,
         '自身转录组占主导（80% 权重倾向）→ 优先区分紧密混合的异型细胞亚型。'),
        (572, SAND, GOLD_INK, '示例参数  λ = 0.8（高平滑）', 0.8,
         '邻域微环境平均与梯度占主导 → 融合出连贯宏观皮层或 TLS 结构域。'),
    ]:
        smart_card(s, 842, top, 678, 118, fill, title, (txt,), ink)
        s.rect(1290, top + 16, 200, 18, WHITE, GRID, r=4)
        s.rect(1290, top + 16, 200 * bar_ratio, 18, ink, r=4)
        s.text(1276, top + 30, f'邻域={bar_ratio:.1f}', 15, ink, 'end', 700)

    smart_card(s, 842, 706, 678, 108, ROSE, '跨密度陡变组织的 k-NN 物理半径膨胀',
               ('坏死空腔边缘若按固定近邻数量 k=15 构图，实际物理采样半径会猛扩数倍！',), CORAL)

    s.foot('各方法需在同一物理单位及可控尺度下比对簇边界与单细胞原生标注一致性。')
    s.model(dict(
        methods=['Leiden_non_spatial', 'BayesSpace', 'STAGATE', 'GraphST', 'BANKSY'],
        banksy_lambda_examples=[dict(lambda_val=0.2, focus='cell_type_separation'),
                                dict(lambda_val=0.8, focus='tissue_domain_segmentation')],
        refinement_caution='may erase narrow invasive borders or infiltrating T cells',
    ))
    return s.save()


def slice_alignment_paste():
    s = SVG('10-03-slice-alignment-paste-and-stitch3d.svg',
            '连续组织切片二维配准与三维重建：PASTE、PASTE2 与 STitch3D',
            '全量平衡最优传输面对缺损切片会被迫硬拉错配；部分传输 PASTE2 与按实距三维连图突破局限', 920)
    pair(s, 678,
         ('PASTE（α 权重 FGW）vs PASTE2 部分匹配对比', '目标函数：(1−α) · 表达 KL 散度 + α · 内部几何结构保距'),
         ('连续串联与 STitch3D 三维物理间隔还原', '显式传入真实 slice_dist_micron 跨层构建邻域与参考映射'))

    smart_card(s, 78, 266, 678, 146, SKY, 'PASTE（Zeira 等, 2022）：FGW 最优传输耦合阵 π',
               ('以默认 α = 0.1 等权重兼顾“分子转录相似性 (1−α)”与“片内几何距离保距 (α)”；',
                '支持 pairwise_align 刚性叠置与 center_align 多复本降噪融合中心片。'), BLUE)
    smart_card(s, 78, 432, 678, 182, ROSE, '初代 PASTE 最大陷阱：全量平衡运输强制满配',
               ('若第 2 张连续切片因制片撕裂缺损了右下角 20% 区域或略微缩放，',
                'Balanced OT 的边缘边际和约束会强迫第 1 片的边缘硬贴错配到残片上！'), CORAL)
    smart_card(s, 78, 634, 678, 180, MINT, 'PASTE2 升级（Liu 等, 2023）：Partial FGW 部分对齐',
               ('引入可覆盖比例 s ∈ (0, 1]，主动把未在另一切片出现的缺损区域留空不配，',
                '仅对真实共享组织结构块计算旋转平移对齐与点耦合转移。'), TEAL)

    smart_card(s, 842, 266, 678, 190, MINT, 'STitch3D（Wang 等, 2023）：三维空间图联合参考解析',
               ('• Step 1：对齐全部连续切片二维平面坐标 (align_spots)；',
                '• Step 2：依照真实物理间距 slice_dist_micron 建跨切面三维图邻接阵；',
                '• Step 3：协同单细胞参考表达联合推算全器官三维连续结构域。'), TEAL)
    smart_card(s, 842, 474, 678, 166, SAND, '连续堆叠漂移、镜像翻转与跳片间距失真',
               ('1. 超过 5 片连续 pairwise_align 易累积角漂移，对称器官可能镜像翻转 180°；',
                '2. 若丢片跳切而未倍增 slice_dist_micron，三维 z 轴耦合比例将严重畸变。'), GOLD_INK)
    smart_card(s, 842, 658, 678, 156, PALE, '切片空隙与大形变边界声明',
               ('切片间隙未物理测序层仅能作插值参考；明显非刚性皱折撕裂须先用地标弹性配准。',), MUTED)

    s.foot('PASTE (Nat Methods 2022)、PASTE2 (2023) 与 STitch3D (Nat Biotechnol 2023) 均适用连续物理组织块而非跨患者对齐。')
    s.model(dict(
        paste=dict(method='Fused Gromov-Wasserstein OT', default_alpha=0.1, balanced_assumption_flaw=True),
        paste2=dict(method='Partial FGW OT', handles_missing_tissue_regions=True),
        stitch3d=dict(requires_slice_dist_micron=True, inter_slice_gap_interpolated=True),
    ))
    return s.save()


def seurat_wnn_math():
    s = SVG('10-04-seurat-wnn-modality-weights-math.svg',
            'Seurat v5 WNN 逐细胞模态权重计算与 Multiome 降维陷阱',
            '高维 RNA 方差会在直接拼接中淹没低维 ADT；WNN 以局部互预测亲和力动态定量每细胞权重', 920)
    pair(s, 678,
         ('为何直接横向拼接会失效 + WNN 核心互预测公式', 's_i^m = clip_{[0,200]}(A_i^{m|m} / (A_i^{m|u} + 10⁻⁴))'),
         ('逐细胞手算核对（0.7310 vs 0.2690）与 LSI_1 陷阱', '依据细胞当前状态自适应调节权重；Multiome ATAC 须跳第 1 维'))

    smart_card(s, 78, 266, 678, 156, ROSE, '线性拼接陷阱：高维噪声在 L₂ 距离上的维度碾压',
               ('D² = Σ_{1..2000} ΔRNA² + Σ_{1..50} ΔADT²：数千高变基因方差直接淹没表面蛋白；',
                '且祖细胞周期态靠 RNA、记忆 T 细胞 CD45RA/RO 分型则主要看表面 ADT！'), CORAL)
    smart_card(s, 78, 442, 678, 198, SKY, 'Seurat WNN 跨模态局部预测亲和力（Hao 等, Cell 2021）',
               ('1. 同模态 A_i^{m|m} = exp(−max(D_i^{m|m} − d_min, 0) / (σ_i^m − d_min))',
                '2. 跨模态 A_i^{m|u}：拿 u 模态找来的近邻反过来预测模态 m 的亲和度；',
                '3. Softmax 权重：w_i^m = exp(s_i^m) / (exp(s_i^m) + exp(s_i^u))。'), BLUE)
    smart_card(s, 78, 658, 678, 156, MINT, '权重生物学直觉',
               ('某模态邻域预测自身越锐利、跨模态邻居却测不准，比率 s_i 越大，权重越接近 1。',), TEAL)

    smart_card(s, 842, 266, 678, 250, MINT, '手算例验证：RNA = (0.8, 0.4)，ADT = (0.6, 0.6)',
               ('• RNA 比率 s_RNA = 0.8 / (0.4 + 10⁻⁴) ≈ 1.9995',
                '• ADT 比率 s_ADT = 0.6 / (0.6 + 10⁻⁴) ≈ 0.9998',
                '• Softmax：w_RNA = 0.7310 ； w_ADT = 1 − 0.7310 = 0.2690'), TEAL)
    badge(s, 862 + 638 * 0.365, 488, 638 * 0.731, 32, TEAL, 'w_RNA = 0.7310 (73.1%)', WHITE, 16, r=4)
    badge(s, 862 + 638 * 0.865, 488, 638 * 0.269, 32, BLUE, 'w_ADT = 0.2690', WHITE, 15, r=4)

    smart_card(s, 842, 536, 678, 154, ROSE, '10x Multiome (RNA + ATAC) 必踩雷区：剔除 LSI_1！',
               ('TF-IDF + SVD 的首维 LSI_1 极度相关于总片段测序深度，而非染色质生物差异；',
                'FindMultiModalNeighbors(dims.list = list(1:50, 2:40)) 须让 ATAC 从第 2 维起算！'), CORAL)
    smart_card(s, 842, 706, 678, 108, PALE, '下游构图一致性',
               ('后续须指定 RunUMAP(nn.name="weighted.nn") 与 FindClusters(graph.name="wsnn")。',), MUTED)

    s.foot('定量算例与 Seurat v5.3.0 参数经严格核算；分析后必须绘制逐簇 RNA.weight 核实权重符合已知生物预期。')
    s.model(dict(
        worked_example=dict(A_rna=[0.8, 0.4], A_adt=[0.6, 0.6],
                            s_rna=round(0.8 / 0.4001, 4), s_adt=round(0.6 / 0.6001, 4),
                            w_rna=0.7310, w_adt=0.2690),
        multiome_lsi_dims='2:40 (must exclude LSI 1 correlated with sequencing depth)',
        graphs=dict(umap_nn='weighted.nn', clustering_graph='wsnn'),
    ))
    return s.save()


def totalvi_multivi_glue():
    s = SVG('10-04-totalvi-multivi-and-glue-integration.svg',
            '单细胞多组学联合潜变量体系：totalVI、MultiVI 与 GLUE',
            '按是否同时测到配对双模态及是否存在游离抗体背景，选择匹配的生成式概率潜空间模型', 920)
    cols = [
        (48, 'A', 'totalVI（CITE-seq 去噪融合）', 'Gayoso 等, Nat Methods 2021', SKY, BLUE,
         [('适用对象', '同细胞双测 RNA + ADT 表面蛋白'),
          ('RNA 生成分支', '标准负二项（NB）分布'),
          ('ADT 双组分混合', '分离“环境游离抗体背景”与“表面真实结合前景”'),
          ('工程关键', '传未做 CLR 的原生 protein_counts 与 batch_key')]),
        (558, 'B', 'MultiVI（混合配对+单模态）', 'Ashuach 等, Nat Methods 2023', MINT, TEAL,
         [('适用对象', '10x Multiome + 独立 scRNA/scATAC 混合'),
          ('双独立编码器', 'RNA (NB) 编码 + ATAC 峰 (Bernoulli) 编码'),
          ('跨模态桥接约束', '双模态细胞惩罚两分支潜后验对称 KL 距离对齐'),
          ('工程关键', '单模态借配对桥接平滑投影入联合隐空间')]),
        (1068, 'C', 'GLUE（完全无配对跨组学）', 'Cao & Gao, Nat Biotechnol 2022', SAND, GOLD_INK,
         [('适用对象', '完全各自独立采集的 scRNA-seq + scATAC-seq'),
          ('特征先验引导图', '依基因坐标重叠与调控窗口构建双部 Guidance 图'),
          ('双自编码解码重构', '细胞嵌入 U × 图关联特征嵌入 V 内积还原矩阵'),
          ('工程关键', '必先跑 check_graph 核对基因组版本与连通度')]),
    ]
    for cx, letter, title, sub, fill, ink, items in cols:
        s.panel(cx, 158, 484, 678, letter, title, sub)
        y = 266
        for heading, desc in items:
            is_warn = '工程' in heading
            smart_card(s, cx + 22, y, 440, 126, ROSE if is_warn else fill,
                       heading, (desc,), CORAL if is_warn else ink, title_size=19, body_size=16)
            y += 140

    s.foot('totalVI 输出 get_protein_foreground_probability() 剥离非特异吸附；GLUE 支持无配对同时推算 Peak-Gene 调控余弦分。')
    s.model(dict(
        models=[
            dict(name='totalVI', paired_required=True, rna_dist='NB',
                 adt_dist='two-component NB mixture (foreground + ambient background)'),
            dict(name='MultiVI', paired_and_unpaired_mixed=True, rna_dist='NB', atac_dist='Bernoulli'),
            dict(name='GLUE', unpaired_only_capable=True, alignment_mechanism='feature guidance graph autoencoder'),
        ],
    ))
    return s.save()


def peak2gene_leakage():
    s = SVG('10-04-atac-peak2gene-and-promoter-leakage.svg',
            'Peak2Gene 增强子关联：fragment 口径、稀疏聚合与启动子泄漏谬误',
            '10x fragments.tsv.gz 第 5 列只记 PCR 重复数；拿目标基因自身启动子峰推算相关性属典型循环自证', 920)
    pair(s, 678,
         ('10x fragments.tsv.gz 结构差异与稀疏聚合边界', '区分去重片段计数 vs readSupport vs Tn5 切口偏置'),
         ('Peak2Gene / LinkPeaks 匹配背景与启动子泄漏陷阱', 'ArchR (250 kb) vs Signac (500 kb) 与环状循环谬误破局'))

    smart_card(s, 78, 266, 678, 178, SKY, '10x Cell Ranger fragments.tsv.gz 五列格式真相',
               ('col 1–4：chrom, start, end, barcode（每行已代表 1 条 PCR 去重后的唯一片段！）；',
                'col 5：readSupport（支持的原始重复读对数，切勿加权放大 counts 引入 PCR 偏倚）。'), BLUE)
    smart_card(s, 78, 462, 678, 168, MINT, 'Tn5 转座酶物理切口位点（+4 / −5 bp）vs 全长重叠',
               ('Tn5 剪切 DNA 时存在 9 bp 粘性错位：正端 +4 bp、负端 −5 bp；',
                '做足迹分析与紧凑峰计数须提取精确切口，不可拿几百 bp 长片段全长铺满。'), TEAL)
    smart_card(s, 78, 648, 678, 166, SAND, '极端稀疏矩阵：k=100 Metacell 聚合后的自由度幻觉',
               ('二倍体位点几乎全为 0/1/2，ArchR 借 k=100 近邻 Metacell 平滑相关性；',
                '高重叠 Metacell 间不再独立，切忌把重叠相关性当作独立大样本 p 值。'), GOLD_INK)

    smart_card(s, 842, 266, 678, 184, PALE, 'ArchR vs Signac 主流实现（锁定版本防行为差异）',
               ('• ArchR addPeak2GeneLinks()：IterativeLSI 下 maxDist = 250 kb；',
                '• Signac LinkPeaks()：默认 500 kb，以同 GC/长度/可及性背景峰测置换 Z；',
                '• 版本警报：锁定 Signac 主版本，v2 默认检验行为与旧版有变动。'), INK)
    smart_card(s, 842, 468, 678, 224, ROSE, '致命循环谬误：启动子泄漏（Promoter Leakage）',
               ('TSS ± 2 kb 内的 Peak 直接物理重合目标基因（或共表达邻居）自身启动子；',
                '若该 Peak 同时参与推算 GeneScore 或落于启动子之上，',
                '高 Peak–RNA 相关性仅证明启动子自身开放，绝非远端增强子特异成环证据！'), CORAL)
    smart_card(s, 842, 710, 678, 104, MINT, '合格增强子声明底线（必须正交验证）',
               ('报道前先剔除落入共表达基因 TSS ± 2 kb 的峰，并辅以 HiChIP 或 CRISPRi 核验。',), TEAL)

    s.foot('参考 Granja et al., Nat Genet 2021 (ArchR) 与 Stuart et al., Nat Methods 2021 (Signac)。')
    s.model(dict(
        fragments_format=dict(cols=['chrom', 'start', 'end', 'barcode', 'readSupport'],
                              each_row_is_dedup_fragment=True,
                              do_not_weight_by_readSupport=True,
                              tn5_cut_shift=dict(plus=4, minus=-5)),
        peak2gene_tools=dict(archr=dict(k_metacell=100, maxDist_bp=250_000),
                             signac=dict(distance_bp=500_000, background_matched=['GC', 'length', 'accessibility'],
                                         pin_major_version='Signac v2 changed LinkPeaks defaults')),
        promoter_leakage_window_kb=2,
    ))
    return s.save()


FIGURES = (
    svg_sparkx_spatialde,
    spatial_domains,
    slice_alignment_paste,
    seurat_wnn_math,
    totalvi_multivi_glue,
    peak2gene_leakage,
)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--audit', type=Path, help='render PNG previews and write a geometry audit report')
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    paths = [figure() for figure in FIGURES]
    if args.audit:
        return 0 if audit(paths, args.audit, prefix='spatial-g34-preview-') else 1
    for path in paths:
        print(path.name)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
