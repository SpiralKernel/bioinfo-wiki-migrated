#!/usr/bin/env python3
"""Build six editable teaching SVGs for Topic 14 Chapters 03–04."""

from argparse import ArgumentParser
from pathlib import Path
import sys

sys.dont_write_bytecode = True

from plot_epi3d_g12 import Epi3DSVG, OUT
from plot_spatial_g12 import audit, smart_card, smart_table
from plot_struct_g34 import (
    BLUE, CORAL, GOLD_INK, INK, MINT, MUTED, PALE, ROSE,
    SAND, SKY, TEAL, axes, center, key, pair,
)


def wgbs_vs_emseq():
    s = Epi3DSVG('14-03-wgbs-bisulfite-vs-emseq.svg',
                 '单碱基甲基化测绘革命：WGBS 重亚硫酸盐断链 vs EM-seq 酶法保护',
                 'WGBS 强酸高温毁损九成 DNA 骨架并产生高 GC 覆偏黑洞；EM-seq 借 TET2 + APOBEC3A 温和酶转低至 10 pg 适用 cfDNA/FFPE', 920)
    pair(s, 678,
         ('WGBS 化学惨痛代价：酸热断链与高 GC 丢覆盖', '需 100 ng – 1 µg 高量起点，CpG 岛经常形成覆盖凹坑'),
         ('EM-seq 两步酶法：TET2 保护 5mC + APOBEC3A 脱氨 C', 'DNA 链完整无损，仅需 10 pg – 10 ng 完美适配微量 cfDNA'))

    smart_table(s, (78, 224, 480, 756), 270, 68,
                ('比较核心维度', 'WGBS (亚硫酸盐化学法)', 'EM-seq (TET2 + APOBEC3A)'),
                [('转化机理', '亚硫酸氢钠强酸高热脱氨裸 C', 'TET2 氧化护 5mC + APOBEC3A 脱氨'),
                 ('DNA 骨架损坏', '严重化学断链降解（丢分子多）', '生理温和体系不伤磷酸二酯骨架'),
                 ('最低起始投入', '常需 100 ng – 1 µg 完整 DNA', '可低至 10 pg – 10 ng（救活 cfDNA/FFPE）'),
                 ('高 GC 均匀度', 'CpG 岛易降解成覆深空白凹洞', '高度均匀一致，同深多抓大量真 CpG')],
                color=TEAL, highlights=(1, 2), font_size=15)

    smart_card(s, 78, 608, 678, 206, MINT, '为什么游离血浆 cfDNA（肿瘤早筛）与微量胚胎必选 EM-seq？',
               ('游离血浆 DNA 本身片段已碎至 ~167 bp 且含量以微克计的千分之一计算；',
                '再用 WGBS 酸泡一遭基本所剩无几，而 EM-seq 无损保护能让仅 10 pg–10 ng 碎片建出超高复杂度均匀文库！'), TEAL)

    steps = [
        (268, 126, SKY, BLUE, 'EM-seq 第一步：TET2 + BGT 酶氧化糖基化护盾',
         ('精准给全部 5mC 与 5hmC 套上羧基/糖基保护帽，使其免疫后续一切脱氨基攻击。',)),
        (412, 126, MINT, TEAL, 'EM-seq 第二步：APOBEC3A 胞苷脱氨酶精准清除裸 C',
         ('仅将毫无护盾的未修饰胞嘧啶 C 温和脱氨基化为 U（经 PCR 扩增稳定读为 T）。',)),
        (556, 126, SAND, GOLD_INK, '酶法唯一隐含风险：保护不全（假阴性）或脱氨不全（假阳性）',
         ('若 TET2 氧化不彻底导致 5mC 被误转成 T 则偏低，若 APOBEC3A 效率掉链子则引发虚高，须全批挂双标品！',)),
        (698, 116, PALE, MUTED, '成本权衡提醒',
         ('海量大样且 DNA 极其充裕（>1 µg）时标准 WGBS 试剂成本略低，但微量和高难度样本必倾 EM-seq。',), MUTED),
    ]
    for top, h, fill, ink, title, lines in steps[:3]:
        smart_card(s, 842, top, 678, h, fill, title, lines, ink)
    smart_card(s, 842, 698, 678, 116, PALE, steps[3][4], steps[3][5], MUTED)

    s.foot('WGBS 输入常需 100 ng–1 µg；EM-seq 输入下探至 10 pg–10 ng 且高度保留高 GC CpG 岛均匀覆深。')
    return s.save(dict(
        wgbs_input='100 ng - 1 ug',
        emseq_input='10 pg - 10 ng',
        emseq_enzymes=['TET2 (protection)', 'APOBEC3A (deamination)'],
    ))


def bismark_conversion_5hmc():
    s = Epi3DSVG('14-03-bismark-conversion-and-5hmc.svg',
                   '三字母映射与质控红线：Bismark、转化率 ≥99% 审计与 5mC/5hmC 界限',
                   'C→T 转化后只能依赖三字母索引映射；必查 λ-DNA 与 CHH 转化率 ≥99% 门槛，同时谨记常规法分不开 5mC 与 5hmC', 920)
    pair(s, 678,
         ('Bismark 三字母索引映射与 M-bias 端头偏倚修剪', '抹去正反双链 C/T 歧义再回溯原始碱基计算每位点比率'),
         ('两道死守质量线：转化率 ≥99% 审查与 5mC/5hmC 区分限度', 'λ-DNA 漏转 >1% 全盘作废；常规 WGBS/EM-seq 混读 5mC 与 5hmC'))

    smart_card(s, 78, 266, 678, 184, SKY, '为什么绝对禁止拿普通 BWA-MEM 直接比对转化后 FASTQ？',
               ('全基因组约九成以上的裸露 C 在建库中已被故意转化为 T！',
                '普通四字母比对器会把海量正当转化为 T 的位点全部当作错配惩罚直接丢光或大幅偏移；',
                'Bismark（配 Bowtie2/HISAT2）与 bwa-meth 将双链读段和参考库全数压缩成三字母表后再平行对齐。'), BLUE)
    smart_card(s, 78, 468, 678, 174, SAND, '建库 5′/3′ 补平端头污染：必看 M-bias Plot！',
               ('末端修复（End-repair）常在破碎片段末几个碱基顺手补入带人工甲基化的 dCTP；',
                '质控图 M-bias 若发现 read 最端头前 5–10 bp 出现反常极高假甲基柱，必须以 Trim Galore / Bismark 裁掉两端！'), GOLD_INK)
    smart_card(s, 78, 660, 678, 154, PALE, '合并正负链对称 CpG（去重优先）',
               ('双端重测序重叠区（Overlap）不可重复统计同一分子两次甲基化次数，Bismark extractor 默认自动剔除重叠计次。',), MUTED)

    smart_card(s, 842, 266, 678, 184, ROSE, '红线 1：不完全转化率审计 —— 未转化 >1%（转化率 <99%）即全面作废！',
               ('只要 1% 的未甲基 C 没成功转成 T，就会全盘伪造虚高假甲基！',
                '务必掺入完全无修饰噬菌体 λ-DNA 内参（或看真核哺乳类体细胞原生近零的非 CpG CHH 比例）：',
                '当 λ-DNA 残余未转化 C 超过 1%（即 Conversion Rate < 99%）时，样本绝对禁止混入下游差异计算！'), CORAL)
    smart_card(s, 842, 468, 678, 174, MINT, '红线 2：无论 WGBS 还是标准 EM-seq，都无法区分 5mC 与 5hmC！',
               ('在两套常规工作流下，5-甲基胞嘧啶（沉默 5mC）与活跃去甲基化中间态 5-羟甲基胞嘧啶（5hmC）',
                '都被同样保护并最终读为 C！在大脑神经元或早期胚胎研究需改用 ONT Dorado 联合模型或 bACE-seq/oxBS 拆分。'), TEAL)
    smart_card(s, 842, 660, 678, 154, SKY, '高精准最小深度要求',
               ('单碱基定量稳健纳入差异统计通常需各组至少 5×–10× 覆盖以上，单样极低深度请直接聚合平滑区域评估。',), BLUE)

    s.foot('转化率门控 ≥ 99% (λ-DNA / CHH 检验)；常规 WGBS 与标准 EM-seq 无法独立区分 5mC 与 5hmC。')
    return s.save(dict(
        aligners=['Bismark', 'bwa-meth'],
        min_conversion_rate_pct=99,
        unmethylated_spike='Lambda DNA',
        cannot_distinguish=['5mC', '5hmC'],
    ))


def dmr_dss_beta_binomial():
    s = Epi3DSVG('14-03-dmr-beta-binomial-dss.svg',
                   '差异甲基化区域 DMR 建模：为何放弃单点 χ² 而采用 DSS β-二项平滑',
                   '直接拿比值跑 t 检验忽略了测序深度方差与个体离散，混池跑卡方彻底废掉生物学重复；DSS β-二项加局部平滑才是正解', 920)
    pair(s, 678,
         ('单点 CpG 统计的两大死穴：忽略深度方差 & 池化假阳性', '2× 的 1/2 vs 50× 的 25/50 等值不同权；混池卡方制造天量假 DMR'),
         ('DSS / bsseq 层次 β-二项空间平滑模型', '显式拆分个体离散 φ 与二项抽样深度，共享邻近平滑稳定聚合区块'))

    smart_card(s, 78, 266, 678, 174, ROSE, '错误做法 A：直接把百分比 β = M / (M+U) 送进普通 t 检验',
               ('1. 丢掉覆深信息：某处覆盖只有 2 条 read（1/2 = 0.50）与覆盖 50 条 read（25/50 = 0.50）被当作同权重等精；',
                '2. 端界非正态：大量接近 0% 或 100% 位点方差收缩，严重违背线性正态方差齐性假设。'), CORAL)
    smart_card(s, 78, 458, 678, 174, ROSE, '错误做法 B：把 3 只重复小鼠 reads 粗暴相加池化跑 Fisher / χ² 检验',
               ('把样本 1+2+3 全混进一个 150× 大池子瞬间抹掉了组内个体差异（Dispersion = 0）；',
                '原本仅由某一只突变体挑高的波动会被当成 P = 10⁻¹² 极显著差异，假阳性率直接爆破！'), CORAL)
    smart_card(s, 78, 650, 678, 164, PALE, '孤立单点碎裂陷阱',
               ('真生物学调控几乎总表现为连续一片几十上百 bp 的协调改变（DMR），靠孤立单点挑拣漏检率极高。',), MUTED)

    smart_card(s, 842, 266, 678, 198, MINT, '黄金标准：DSS（Feng 等）与 bsseq 层次 β-二项分布模型',
               ('• 第一层（个体间生物学离散 φ_i）：允许同组内不同个体的真实甲基化水平在均值 μ_g 附近按 Beta 分布波动；',
                '• 第二层（上机测序抽样）：给定个体真实水平和实测总覆深 N_ij，甲基化读段数服从 Binomial(N_ij, p_ij)；',
                '• 空间信息借力（Smoothing）：因为相邻 CpG 高度共变，通过局部窗口（~500 bp）平滑借力估计更稳离散方差！'), TEAL)
    smart_card(s, 842, 482, 678, 166, SKY, '稳健 DMR（差异甲基化区域）聚合界定硬指标',
               ('一般筛选连续含 ≥ 3–5 个 CpG、长度 ≥ 50–100 bp、且组间平均绝对差值 |Δβ| ≥ 0.15–0.20 合并形成真 DMR！',), BLUE)
    smart_card(s, 842, 666, 678, 148, SAND, '细胞异质性反混淆提醒',
               ('分析全血或完整组织 WGBS 之前务必估算免疫细胞比例混杂（如 EpiDISH），切莫把细胞组分切换当作表观重写。',), GOLD_INK)

    s.foot('Feng et al., Nucleic Acids Res 2014 (DSS); Hansen et al., Genome Biol 2012 (bsseq); 兼顾覆深权重与组内离散。')
    return s.save(dict(
        recommended_tools=['DSS', 'bsseq', 'methylKit (overdispersion)'],
        statistical_model='Hierarchical Beta-Binomial with spatial smoothing',
        dmr_filters=dict(min_cpgs=3, min_delta_beta=0.20),
    ))


def hic_cooler_juicer():
    s = Epi3DSVG('14-04-hic-workflow-cooler-juicer.svg',
                   '三维基因组 Hi-C/Micro-C 流程：接触质控与 Cooler (.cool) vs Juicer (.hic)',
                   'Hi-C 经交联酶切重连测出三维近邻；Pairtools 须验 cis 比例 >60%–75% 并滤除自连，沉淀为 .hic 与 .cool/.mcool 双生态', 920)
    pair(s, 678,
         ('Hi-C / Micro-C 分子机理与双端独立比对 QC 门槛', 'Micro-C 以 MNase 打至 ~150 bp 核小体精度；必验 cis>60–75%'),
         ('Juicer (.hic) 与 Cooler (.cool/.mcool) 双主流生态', '全生态矩阵存算格式特征及无缝互转规范'))

    smart_card(s, 78, 266, 678, 184, SKY, '分子核心：甲醛交联 + 酶切补平生物素重连捕获三维近邻',
               ('• 常规 Hi-C：采用 4 碱基限制酶（MboI / DpnII）均匀切分核内交联染色质，解析 ~5–10 kb 级环与域；',
                '• 超高分辨率 Micro-C：换用微球菌核酸酶（MNase）精细拆解至单核小体尺度（~150 bp），看清紧密增强子互作！'), BLUE)
    smart_card(s, 78, 468, 678, 174, ROSE, '生信比对生死门：必须采用“双端独立比对 + Pairtools 切点过滤”',
               ('常规 BWA-MEM 配对模式假定两段读段相距 300 bp，遇到跨几 Mb 的 Hi-C 嵌合接头全部判错丢弃！',
                '务必按独立单端方式（bwa mem -5SP）对齐再用 Pairtools/Juicer 滤除同片段未切开自连（Dangling ends < 1–2 kb）。'), CORAL)
    smart_card(s, 78, 660, 678, 154, MINT, '合格文库三维占比底线',
               ('优质 Hi-C 中同染色体有效顺式接触（cis）远压倒跨染色体反式噪音（通常 cis > 60%–75%；大量跨染反式提示交联崩解高背景）。',), TEAL)

    smart_table(s, (842, 1002, 1252, 1520), 270, 68,
                ('三维生态与格式', '数据结构底层设计', '核心算子与适用强项'),
                [('Cooler (.cool)', 'HDF5 稀疏三元组 COO 分块存储', 'cooltools / bioframe；直接接轨 Python 数据科学'),
                 ('Multi (.mcool)', '内嵌多分辨率金字塔（5k→1M）', 'HiGlass 实时无缝缩放极速浏览大图矩阵'),
                 ('Juicer (.hic)', '高度压缩二进制多分辨率容器', 'Aiden Lab 原生 GPU 加速 HiCCUPS & Juicebox')],
                color=BLUE, highlights=(0, 1), font_size=15)

    smart_card(s, 842, 588, 678, 226, PALE, '双生态无损跨平台转换',
               ('依托 hic2cool 与 cooler dump 随时可在 .hic 与 .mcool 之间双向无损切换——',
                '典型高效率组合：前期用 Pairtools/Cooler 完成清洗平衡与 TAD/AB，必要时配合 Mustache 直接通读两个格式叫环！',), INK)

    s.foot('Pairtools / 4DNucleome 标准规定 bwa mem -5SP 独立比对；健康文库常要求 cis/(cis+trans) > 60–75%。')
    return s.save(dict(
        microc_resolution_bp=150,
        cis_ratio_threshold_pct=[60, 75],
        formats=['Cooler (.cool/.mcool)', 'Juicer (.hic)'],
    ))


def hic_ice_kr_ps():
    s = Epi3DSVG('14-04-ice-kr-normalization-ps.svg',
                   '接触矩阵均衡（ICE / KR）与基因组距离幂律衰减 O/E 变换 P(s)',
                   '原始 Hi-C 计数受酶切位点、GC 与可比对率严重扭曲；需先做 ICE/KR 平衡使行列和相等，再除以 P(s) 得 Observed/Expected', 920)
    pair(s, 678,
         ('为什么绝对不能拿“原始裸 Hi-C 矩阵”比互作强度？', '酶切热点与高 GC 带来几倍假高亮条纹；须经 ICE / KR 行列等价平衡'),
         ('线性距离威力曲线 P(s) 与 O/E (Observed / Expected)', '剥除 P(s) ~ s⁻¹ 顺式物理贴近主轴，照亮远距离真正三维热点'))

    smart_card(s, 78, 266, 678, 174, ROSE, '原始接触计数（Raw Matrix）的三大系统偏倚来源',
               ('哪怕两条染色质三维上毫无特异互作，限制性内切酶密度高、序列唯一可比对性好（高 Mappability）、',
                'GC 适中的 bin 在矩阵里也呈现刺眼的高亮十字条纹，彻底混淆真实三维聚集。'), CORAL)
    smart_card(s, 78, 458, 678, 174, MINT, '矩阵迭代平衡数学法则（ICE 与 KR Balancing）',
               ('假定观测计数 M_ij ≈ b_i · b_j · T_ij（b_i 为局部技术可见度偏倚）；',
                'Cooler ICE 与 Juicer KR 算法同时求解各区间矫正系数，令校正后的矩阵每行与每列交互总和严格相等！'), TEAL)
    smart_card(s, 78, 650, 678, 164, SAND, '稀疏低覆区丢弃前哨',
               ('着丝粒或黑名单空洞如果仅剩一两条错配 read，强制行归一会炸出无穷大噪声条纹——均衡前必须先将极端稀疏行清零屏蔽！',), GOLD_INK)

    smart_card(s, 842, 266, 678, 286, SKY, '顺式接触概率随基因组线性距离 s 衰减规律 P(s)', (), BLUE)
    xp, yp = axes(s, 950, 348, 450, 114, [1, 2, 3], [-3, -2, -1], 3.3, -0.5, 'log₁₀(线性距离 s / 100 kb)', 'log₁₀ P(s)', xmin=0.3, ymin=-3.5)
    pts_ps = [(0.5, -0.8), (1.0, -1.3), (1.5, -1.8), (2.0, -2.3), (2.5, -2.8), (3.0, -3.3)]
    s.poly([(xp(px), yp(py)) for px, py in pts_ps], BLUE, 3.2)
    key(s, 1138, yp(-0.82), '分形球状体主轴 P(s) ~ s⁻¹', BLUE)

    smart_card(s, 842, 568, 678, 246, SKY, '计算 O/E（Observed / Expected）矩阵解除近邻偏压',
               ('在同条染色体上距离 s = 50 kb 的两个点天然碰撞率比距离 s = 2 Mb 高百倍以上！',
                '因此分析远距区室与结构相关性时，必须将 ICE 平衡后的实测值除以同一距离 s 下的均值 P(s)：',
                '  O/E_ij = T_ij / Expected(|i − j|)  ⇒  彻底凸显跨越兆碱基的真实特异物理吸引或排斥！'), BLUE)

    s.foot('ICE (Imakaev et al., Nat Methods 2012) & KR (Knight-Ruiz) 解决一维系统偏向；O/E 是 A/B 区室与环计算底座。')
    return s.save(dict(
        balancing_methods=['ICE (Iterative Correction)', 'KR (Knight-Ruiz)'],
        scaling_law='P(s) ~ s^-1 (fractal globule)',
        oe_transform='Observed / Expected(|i - j|)',
    ))


def ab_compartments_pc1():
    s = Epi3DSVG('14-04-ab-compartments-pc1-sign.svg',
                   '三维 A/B 空间区室识别陷阱：PC1 特征向量符号随机翻转与外部特征定号',
                   'PCA 第一特征向量符号 + / - 在数学上完全等价随机，不同染色体或实验组间极易反号；必须绑定基因密度或 H3K27ac 校准定号', 920)
    pair(s, 678,
         ('棋盘式 A/B 空间区室划分生物学意义', 'A 区室（开放活跃常染色质）vs B 区室（贴附核纤层静默区）'),
         ('全网最常见乌龙：不校准 PC1 符号直接相减！', '数学特征向量正负等效，每条染色体必须用基因密度/GC 锁定 A 为正'))

    smart_table(s, (78, 226, 474, 756), 270, 74,
                ('空间区室分类', '染色质状态与核空间定位', '关联基因组特征轨道'),
                [('A 区室 (开放)', '常染色质、转录活跃、位于核内中心', '高基因密度、高 GC、富集 H3K27ac / ATAC'),
                 ('B 区室 (致密)', '异染色质、转录静默、紧贴核纤层 LAD', '贫基因、低 GC、富集 H3K9me3 与晚期复制')],
                color=TEAL, highlights=(0,), font_size=15)

    smart_card(s, 78, 560, 678, 254, SKY, '从 Hi-C 到 A/B 区室的标准三步管线（cooltools eigs-cis）',
               ('1. 降分辨率重分箱（通常选 100 kb – 500 kb bin，保证矩阵各像素接触足够充实连续）；',
                '2. 算出 ICE + O/E 标准化矩阵，再横向求取整条染色体的皮尔逊相关系数矩阵（呈现强烈棋盘格交替图案）；',
                '3. 执行特征值分解取第一主成分向量 PC1（或 E1），利用正负零界线划分 A 与 B 区室！'), BLUE)

    smart_card(s, 842, 266, 678, 198, ROSE, '毁灭级数学陷阱：PC1 的正负符号在每条染色体上完全任意随机！',
               ('线性代数里特征矩阵 Av = λv 中，v 与 −v 是完全等价的同一个解！',
                '导致软件计算 chr1 时输出正值代表 A，但算 chr2 时随机跳成负值代表 A；',
                '或者同一条 chr3 在对照组为正，处理组翻为负——直接相减瞬间造出“整条染色体 A→B 大崩溃”的荒唐伪结论！'), CORAL)
    smart_card(s, 842, 482, 678, 166, MINT, '唯一强制纠偏铁律（Phasing PC1 Sign）',
               ('提取出任意染色体的 PC1 向量后，立刻算它与同尺度“基因密度 / GC含量 / H3K27ac”的相关系数 r：',
                '凡遇 r < 0，立即执行整条向量乘以 −1！强制全库统一锁定“A 区室恒为正，B 区室恒为负”！'), TEAL)
    smart_card(s, 842, 666, 678, 148, SAND, '注意大范围异染色质多着丝粒臂干扰',
               ('对短臂极其短小或仅有一大整块异染色质的近端染色体，需单拆长短臂算特征向量防混淆。',), GOLD_INK)

    s.foot('cooltools eigs-cis --phasing-track 通过 GC/基因密度自动校正 E1 正负号，禁止拿未定号向量直接跨组比对。')
    return s.save(dict(
        compartment_bin_kb=[100, 500],
        compartments=dict(A='active euchromatin, gene-dense, H3K27ac', B='inactive heterochromatin, LAD, H3K9me3'),
        phasing_requirement='Flip PC1 by -1 if correlation with gene_density or GC < 0',
    ))


FIGURES = (
    wgbs_vs_emseq,
    bismark_conversion_5hmc,
    dmr_dss_beta_binomial,
    hic_cooler_juicer,
    hic_ice_kr_ps,
    ab_compartments_pc1,
)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--audit', type=Path, help='render PNG previews and write a geometry audit report')
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    paths = [figure() for figure in FIGURES]
    if args.audit:
        return 0 if audit(paths, args.audit, prefix='epi3d-g34-preview-') else 1
    for path in paths:
        print(path.name)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
