#!/usr/bin/env python3
"""Build six editable teaching SVGs for Topic 11 Chapters 03–04."""

from argparse import ArgumentParser
import math
from pathlib import Path
import sys

sys.dont_write_bytecode = True

from plot_biofm_g12 import BioFMSVG
from plot_spatial_g12 import audit, badge, smart_card, smart_table
from plot_struct_g34 import (
    BLUE, CORAL, GOLD, GOLD_INK, INK, MINT, MUTED, PALE, ROOT, ROSE,
    SAND, SKY, TEAL, axes, center, pair,
)

OUT = ROOT / '11-生物基础模型与Transformer应用/assets'
WHITE = '#FFFFFF'


def spliceai_pangolin():
    s = BioFMSVG('11-03-spliceai-10kb-context-and-pangolin.svg',
                 '万碱基前体剪接解码：SpliceAI 与组织特异 Pangolin',
                 '借空洞残差卷积看穿上下游 ±5,000 nt（共 10,000 nt）调控窗，捉出深内含子隐匿剪接突变', 920)
    pair(s, 678,
         ('SpliceAI（Cell 2019）：10,000 nt 感受野抓隐匿剪接', '±5,000 nt 侧翼上下文发现远离开显子交界的深内含子突变'),
         ('Pangolin（Genome Biol 2022）：四器官特异剪接预测', '融合跨物种预训练识别脑、心、肝、睾丸差异剪接改变'))

    smart_card(s, 78, 266, 678, 198, SKY, 'SpliceAI-10k 感受野几何：目标位点前后各看 ±5,000 nt', (), BLUE)
    s.rect(128, 354, 578, 26, MINT, TEAL, r=4)
    badge(s, 417, 367, 86, 30, CORAL, '目标突变点', WHITE, 14)
    s.text(132, 410, '← 5,000 nt 上游侧翼（5k）', 15, TEAL, weight=700)
    s.text(702, 410, '下游侧翼（5k）→', 15, TEAL, 'end', 700)
    center(s, 417, 444, '总上下文 = 10,000 nt（捕获深内含子隐匿供体/受体活化）', 15, BLUE, 700)

    smart_table(s, (78, 250, 420, 756), 482, 56,
                ('ΔScore 阈值分层', '假阳性率特征', '临床/遗传病解释参考定位'),
                [('≥ 0.2（高灵敏）', '偏宽容筛查', '初筛候选变异，必配家系与表达核实'),
                 ('≥ 0.5（常规）', '精确-召回平衡', '多数高置信隐匿/丧失剪接经典入选线'),
                 ('≥ 0.8（高特异）', '强假阳控制', '极强序列剪接破坏，仍需 NMD 与组织核实')],
                highlights=(1, 2), font_size=15)

    smart_card(s, 78, 706, 678, 108, PALE, '经典 80/400/2k/10k 四模型集成策略',
               ('标准 spliceai 默认将 80, 400, 2,000, 10,000 nt 四尺度输出求均稳健汇报。',), MUTED)

    smart_card(s, 842, 266, 678, 168, MINT, 'Pangolin 突破 1：多物种进化序列预训练',
               ('不仅看单个人类参考，同时学习猕猴、小鼠、大鼠同源前体 mRNA，放大保守顺式顺剪元件识别能力。',), TEAL)
    smart_card(s, 842, 452, 678, 178, SKY, 'Pangolin 突破 2：四大组织器官剪接使用率剖面',
               ('针对神经系统或遗传性心肌病等外周血根本测不到的病灶外显子，',
                '直接分别输出 大脑、心脏、肝脏、睾丸 4 种组织各自的增减概率评分。'), BLUE)
    smart_card(s, 842, 648, 678, 166, ROSE, '不可替代临床转录组实测警告',
               ('任何仅凭基因组序列的剪接打分均不知道样本在该器官该基因本身是否真实转录！',), CORAL)

    s.foot('Jaganathan et al., Cell 2019 (SpliceAI); Zeng & Li, Genome Biol 2022 (Pangolin)。')
    return s.save(dict(
        spliceai=dict(flank_each_side_nt=5000, total_context_nt=10000, delta_thresholds=[0.2, 0.5, 0.8]),
        pangolin=dict(context_nt=10000, tissues=['heart', 'liver', 'brain', 'testis']),
    ))


def rna_entropy_rinalmo():
    s = BioFMSVG('11-03-rna-language-models-entropy-and-rinalmo.svg',
                 'RNA 语言模型困境与破局：4 字母低信息熵 vs RiNALMo 跨家族泛化',
                 '4 字母核酸熵（2.00 bits）仅蛋白（4.32 bits）一半不到且 37.5% 随机配对成双；RiNALMo 泛 ncRNA 突围', 920)
    pair(s, 678,
         ('物理瓶颈：RNA 字母低信息熵与 37.5% 伪氢键配对', '4 种碱基 (2.00 bits) vs 20 种氨基酸 (4.32 bits)'),
         ('RNA-FM 与 RiNALMo 跨未见 RNA 家族结构泛化机制', '千万级非编码数据库去重训练提取普适折叠物理规律'))

    smart_card(s, 78, 266, 678, 286, SAND, '理论最大单字母香农熵对比（log₂ M bits）', (), GOLD_INK)
    xp, yp = axes(s, 196, 362, 440, 126, (), [0, 2.0, 4.32], 3, 5.0, '', '信息熵 (bits / 位点)', xmin=0)
    s.rect(xp(0.8) - 44, yp(2.00), 88, yp(0) - yp(2.00), CORAL, r=5)
    center(s, xp(0.8), yp(1.0), '2.00 bits', 16, WHITE, 700)
    center(s, xp(0.8), yp(0) + 22, 'RNA（4 碱基）', 15, INK, 700)
    s.rect(xp(2.2) - 44, yp(4.32), 88, yp(0) - yp(4.32), TEAL, r=5)
    center(s, xp(2.2), yp(2.3), '4.32 bits', 16, WHITE, 700)
    center(s, xp(2.2), yp(0) + 22, '蛋白（20 氨基酸）', 15, INK, 700)

    smart_card(s, 78, 568, 678, 126, ROSE, '37.5% 随机伪配对杂波（AU / UA / GC / CG / GU / UG）',
               ('包含 G–U 摆动配对，16 种碱基双联子里居然有 6 种（6/16 = 37.5%）能天然形成氢键！',
                '导致随机打乱序列也充斥短发夹假共变信号，极大干扰进化共变抓取。'), CORAL)
    smart_card(s, 78, 708, 678, 106, PALE, '结构约束冗余（同型茎环互换）',
               ('只要维持互补配对，不同基因区碱基可以大幅替变而结构照旧，使模型难以学习精细序列文法。',), MUTED)

    smart_card(s, 842, 266, 678, 168, SKY, 'RNA-FM（Chen 等, 2022）：先驱自监督 ncRNA 嵌入',
               ('于千万级 RNAcentral 无注释序列实施掩码自监督学习，证实无需人工标注即可提取结构与配对特征。',), BLUE)
    smart_card(s, 842, 452, 678, 198, MINT, 'RiNALMo（Penić 等, Nat Commun 2025）：通用 RNA 语言模型飞跃',
               ('• 扩展至百兆规模（~650M 级别）配合 RoPE 与超大规模去冗余多元 ncRNA 预训练语料；',
                '• 在极苛刻“跨未见家族（Inter-family holdout）”二级结构评测上大幅跨越早期过拟合折纸网！'), TEAL)
    smart_card(s, 842, 668, 678, 146, SAND, '实验边界：序列预测折叠 ≠ 细胞内唯一动态真实构象',
               ('细胞内受蛋白伴侣、Mg²⁺ 离子与共转录动力学塑造，多态互变核糖开关难以单靠静态碱基阵独断。',), GOLD_INK)

    s.foot('定量算式：log₂(4) = 2.00 bits, log₂(20) = 4.3219 bits; 配对占比 6/16 = 37.5%。RiNALMo 见 Nat Commun 2025。')
    return s.save(dict(
        rna_alphabet=4, protein_alphabet=20,
        rna_entropy_bits=2.0, protein_entropy_bits=round(math.log2(20), 2),
        rna_random_pair_pct=37.5,
        models=['RNA-FM', 'RiNALMo'],
    ))


def splicing_vs_rmats():
    s = BioFMSVG('11-03-in-silico-splicing-vs-experimental-rmats.svg',
                 '计算预测模型 vs RNA-seq 实测（rMATS / WASP）：三大真实体内差异机制',
                 '即使 SpliceAI 给出 0.90 极大预测，目标器官不转录、缺失反式 RBP 或遭遇 NMD 降解都将改写结局', 920)
    pair(s, 678,
         ('裸序列大模型（SpliceAI/Borzoi）看到 vs 看不到的维度', '静态序列潜力评价缺失体内动态调控与细胞背景'),
         ('干湿闭环策略：如何串联序列警报与 rMATS / WASP 实测', '避开“测不到异常接头就错判无致病突变”的 NMD 盲区'))

    smart_table(s, (78, 224, 488, 756), 270, 62,
                ('生物学决定环节', '序列大模型（如 SpliceAI）能否看到', '实测转录组（rMATS/WASP）状态'),
                [('核心剪接序列破坏', '✅ 极精准捕获（10 kb 内）', '✅ 直接给出跨越外显子 PSI 定量'),
                 ('组织表达开关状态', '❌ 看不见该病人启动子是否甲基化', '✅ 实测 TPM 决定基因根本转不转录'),
                 ('反式 RBP 蛋白环境', '❌ 缺乏 NOVA / PTBP1 蛋白实时浓度', '✅ 忠实体现组织实时竞争剪接结局'),
                 ('NMD 无义降解清零', '✅ 无视降解直接报序列潜力高危', '⚠️ 极易因坏产物被销毁而漏检异常读段')],
                highlights=(0, 3), font_size=15)

    smart_card(s, 78, 594, 678, 220, ROSE, 'NMD（无义介导降解）导致的两头反差惨案',
               ('当深度内含子突变产生含提前终止密码子（PTC）的假外显子时，细胞质 NMD 机制立刻将其摧毁。',
                '若分析者只跑普通 rMATS 看异常剪切读段比例（ΔPSI），表面看来异常读段寥寥无几甚至为零；',
                '必须把序列预测警报与基因总体表达降半及 WASP 等位基因特异表达失衡（ASE）联动！'), CORAL)

    steps_r = [
        (268, 128, SKY, BLUE, '1. 序列侧初筛（SpliceAI / Pangolin ΔScore ≥ 0.2/0.5）',
         ('对 WGS/WES 全内含子变异扫描潜伏剪接破坏可能性，尤其锁定常规注释漏掉的深内含子区。',)),
        (414, 134, MINT, TEAL, '2. 联合宿主患者配对转录组（RNA-seq rMATS + WASP ASE）',
         ('先看该基因在发病组织是否正常表达；存在多杂合 SNP 时查 WASP 是否发生单拷贝显性丢失（NMD 佐证）。',)),
        (566, 124, SAND, GOLD_INK, '3. 正交功能湿验证（Minigene 报告质粒 / NMD 抑制剂）',
         ('若受制组织不可活检，用构建含上下游外显子的 Minigene 转染细胞或放线菌酮阻断降解确认异常接头。',)),
        (706, 108, PALE, MUTED, '跨专题衔接',
         ('RNA-seq 剪接定量与比对等位偏移细节见专题七第 02 篇（rMATS 与 WASP ASE 实战）。',)),
    ]
    for idx, (top, h, fill, ink, title, lines) in enumerate(steps_r):
        smart_card(s, 842, top, 678, h, fill, title, lines, ink)
        if idx < 2:
            s.line(1181, top + h + 3, 1181, steps_r[idx + 1][0] - 4, MUTED, 1.6, arrow=True)

    s.foot('序列人工智能评分 + 患者转录组实测互补，绝不可拿单侧空白否定另一侧真实机制。')
    return s.save(dict(
        sequence_models=['SpliceAI', 'Pangolin', 'Borzoi'],
        transcriptome_tools=['rMATS', 'WASP_ASE'],
        invisible_to_seq_models=['promoter_silencing', 'trans_RBP_concentration', 'NMD_decay'],
    ))


def scfm_encoding():
    s = BioFMSVG('11-04-scfm-encoding-geneformer-rank-vs-scgpt-bins.svg',
                 '单细胞表达阵如何输入 Transformer：Geneformer 秩排序 vs scGPT 分箱',
                 'Geneformer 非参数秩排序抛弃绝对表达倍数；scGPT 51 档量化将区间内数值粗糙压平', 920)
    pair(s, 678,
         ('Geneformer（Nature 2023）：中位归一秩排序编码', '语料 Genecorpus-30M；长度 V1 2,048 → V2 4,096 基因'),
         ('scGPT（Nat Methods 2024）：连续值 51 档分箱量化', '离散整型表达 Bin + 基因 ID 嵌入，自回归掩码预训练'))

    smart_card(s, 78, 266, 678, 178, SKY, '第一步：跨细胞全局中位表达标准化（压下管家基因）',
               ('Geneformer 将单颗细胞里每个基因计数值除以该基因在 3,000 万颗细胞语料里的全局非零中位数：',
                'ACTB 这类全细胞高表达基因权重被压低，而专一表达的转录因子 PAX5/FOXP3 跃升序列最顶端！'), BLUE)
    smart_card(s, 78, 462, 678, 178, MINT, '第二步：降序排列截断进句子（2,048 / 4,096 词长）',
               ('排列例：[FOXP3, CTLA4, IL2RA, ..., GAPDH]（彻底抛掉原始小数计数值，只保留绝对排位序！）。',
                '优势：极度耐受不同单细胞平台间剧烈的捕获总深度与归一化缩放偏差。'), TEAL)
    smart_card(s, 78, 658, 678, 156, ROSE, '信息损失死穴：10 倍暴涨与 1.2 倍微升在排位里等价',
               ('只要这个细胞最靠前的十几个基因排名先后未倒换，关键基因绝对上调十倍的定量信息完全消失！',), CORAL)

    smart_card(s, 842, 266, 678, 200, SKY, 'scGPT 51 档分箱编码逻辑（n_bins = 51）',
               ('1. 仅抽取活跃非零高变基因集合，把每个基因实数表达水平按分位数或等距切进 0..50 共 51 个整数档；',
                '2. 输入序列为 [<cls>, (基因A + Bin_48), (基因B + Bin_12), ...]，类似句词混合值嵌入。'), BLUE)
    smart_card(s, 842, 484, 678, 166, SAND, '量化压扁与基因子采样随机噪声',
               ('落入同一离散档位内的细腻倍数调节直接被四舍五入合并；受限上下文宽度常采样截取 1,200–3,000',
                '个基因，对低表达关键细胞因子随机抛弃风险高。'), GOLD_INK)
    smart_card(s, 842, 668, 678, 146, PALE, '结构决定用途边界',
               ('二路线皆在丢弃底层绝对测序误差的同时损失了精密定量灵敏度，后续评估须对照连续计数量化模型。',), MUTED)

    s.foot('Theodoris et al., Nature 2023 (Geneformer V1=2,048, V2=4,096); Cui et al., Nat Methods 2024 (scGPT 51 bins)。')
    return s.save(dict(
        geneformer=dict(corpus='Genecorpus-30M', encoding='rank_value', max_tokens_v1=2048, max_tokens_v2=4096),
        scgpt=dict(encoding='value_binning', default_bins=51, corpus_cells_m=33),
    ))


def scfm_zeroshot_benchmark():
    s = BioFMSVG('11-04-scfm-zeroshot-benchmark-vs-scvi-baselines.svg',
                 '单细胞大模型零样本真相：Kedzierska (2025) 对比轻量 scVI/Harmony',
                 '冻结不微调的预训练嵌入在细胞分群与批次整合中常落后专门批次模型 scVI 及快速 PCA+Harmony', 920)
    pair(s, 678,
         ('零样本（Zero-shot）盲测结果与原因剖析', 'Kedzierska 等 (Genome Biol 2025)：为何庞大 scFM 未能即插即用夺冠'),
         ('公平基准审查流水线（scEval / Boiarsky 2023）', '任何大模型报告必须与“十秒级透明轻基线”同图赛跑'))

    smart_table(s, (78, 250, 484, 756), 270, 62,
                ('基准评测方案', '批次融合与细胞类型聚类表现', '典型算力开销与可解释性'),
                [('scVI / scANVI', '✅ 专攻潜变量显式解耦技术批次', '单卡数分钟，潜变量可做差异检查'),
                 ('HVG + PCA + Harmony', '✅ 强稳健经典线性基线（极难被击败）', '数十秒即可跑完，透明度极高'),
                 ('Geneformer（Zero-shot）', '⚠️ 冻住向量受测序深度与物种语料噪音牵制', '百万级参数 GPU 推理，需重新微调'),
                 ('scGPT（Zero-shot）', '⚠️ 零样本跨新组织边界聚类常见漂移', '百兆级推理，微调后才明显提升')],
                highlights=(0, 1), font_size=15)

    smart_card(s, 78, 594, 678, 220, ROSE, '为什么预训练语料再大，“零样本”也自动去不掉你的实验批次？',
               ('Geneformer/scGPT 预训练目标只是遮盖猜测缺掉的基因分箱或名次——这让模型把不同技术平台、',
                '不同裂解效率乃至患者背景共变原封不动记进特征表示里，未像 scVI 一样显式把 batch_key 正交剥离！'), CORAL)

    smart_card(s, 842, 266, 678, 174, SKY, '防坑铁律 1：禁止拿未微调冻结向量直接取代 scVI 去批次',
               ('在多个跨平台、跨中心肿瘤微环境整合任务中，零样本提取出的 scFM 向量仍清晰按实验批次聚集，',
                '不可盲目相信“预训练见多识广所以天然消除了技术噪音”。'), BLUE)
    smart_card(s, 842, 458, 678, 168, MINT, '防坑铁律 2：必须并排核实轻量监管模型（LogisticRegression / MLP）',
               ('Boiarsky (2023) 等证明即使在细胞分型微调环节，正则化线性分类器结合全基因表达往往几乎打平',
                '复杂大模型——汇报增益时务必注明“微调绝对提升幅度”与 GPU 成本比例。'), TEAL)
    smart_card(s, 842, 644, 678, 170, SAND, '防坑铁律 3：核查测试数据是否早躺进预训练 3,000 万库',
               ('若拿 Tabula Sapiens / 常见 PBMC 公开库充当零样本测试，其早已被海量语料遍历吸收！',), GOLD_INK)

    s.foot('详见 Kedzierska et al., Genome Biology 2025 (26:101) 与 Boiarsky et al., 2023。')
    return s.save(dict(
        benchmark_paper='Kedzierska et al., Genome Biology 2025',
        tested_zero_shot=['Geneformer', 'scGPT'],
        outperforming_light_baselines=['HVG + PCA + Harmony', 'scVI'],
    ))


def perturbation_baseline():
    s = BioFMSVG('11-04-perturbation-prediction-linear-baseline-reality.svg',
                 '基因扰动响应预测悖论：Ahlmann-Eltze (Nat Methods 2025) 线性基线评测',
                 '分布外基因敲除预测中，scGPT、Geneformer、scFoundation 与 GEARS 尚未稳定超越简单线性/均值基线', 920)
    pair(s, 678,
         ('为何扰动大模型常看起来相关高达 0.98？（绝对表达幻觉）', '95% 基因敲除后稳态不变；只有扣除对照基准（Pearson Δ）才见真章'),
         ('线性与加性基线为什么极难击败？（Nat Methods 2025）', '未见基因扰动分布外（OOD）推演的核心数据瓶颈'))

    smart_card(s, 78, 266, 678, 174, ROSE, '幻觉制造机：拿绝对表达谱（y_pred vs y_true）算 Pearson R',
               ('某细胞 2,000 个基因里有 1,900 个（95%）敲除前后几乎根本不变。',
                '一个啥也不干、死记对照静息态平均表达（预测“零变化”）的哑巴模型也能刷出 R > 0.95！'), CORAL)
    smart_card(s, 78, 458, 678, 188, MINT, '唯一合规硬核指标：变化向量相关性 Pearson Δ（减去对照组均值）',
               ('Δy_true = y_perturbed − y_control   vs   Δy_pred = ŷ_perturbed − y_control',
                '在真正考查 Top 20–50 差异变更基因的正负调节方向时，看似神准的大模型指标瞬间大跳水！'), TEAL)
    smart_card(s, 78, 664, 678, 150, PALE, '组合双敲除（Double Perturbation）评判标准',
               ('真正有意义的是发现非加性协同效应（Epistasis），而不仅仅是把单敲除偏移量机械相加。',), MUTED)

    smart_card(s, 842, 266, 678, 184, SAND, '被测试击败的四大明星深度学习体系',
               ('Ahlmann-Eltze、Huber & Anders（Nat Methods 2025）横向严苛对比了：',
                'scGPT、Geneformer、scFoundation 与 GEARS，在严格外推未见扰动测试集上全线承压，',
                '表现未能稳定超越仅数十行代码写就的“训练集平均偏移均值（Mean shift）”或简单线性模型！'), GOLD_INK)
    smart_card(s, 842, 468, 678, 174, SKY, '为什么静态观察语料训不出基因扰动因果律？',
               ('3,000 万颗细胞语料大多反映稳态关联（相关性）而非干预扰动因果！缺乏充足规模与多样性的遗传',
                '因果干预覆盖前，加宽加深 Transformer 难以凭空逆推未知靶点级联改变。'), BLUE)
    smart_card(s, 842, 660, 678, 154, MINT, '论文合规提交规范',
               ('任何单细胞扰动模型必须：1. 同框报出 Mean-shift 与 Additive Linear 基线；2. 使用 Pearson Δ 评测！',), TEAL)

    s.foot('Ahlmann-Eltze C, Huber W, Anders S, Nature Methods 2025 (22:1657–1661)。')
    return s.save(dict(
        benchmark='Ahlmann-Eltze, Huber & Anders, Nat Methods 2025',
        models_benchmarked=['scGPT', 'Geneformer', 'scFoundation', 'GEARS'],
        unchanged_genes_typical_pct=95,
        required_metric='Pearson_delta (perturbed minus control baseline)',
        strong_baselines=['training_mean_shift', 'additive_linear_model'],
    ))


FIGURES = (
    spliceai_pangolin,
    rna_entropy_rinalmo,
    splicing_vs_rmats,
    scfm_encoding,
    scfm_zeroshot_benchmark,
    perturbation_baseline,
)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--audit', type=Path, help='render PNG previews and write a geometry audit report')
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    paths = [figure() for figure in FIGURES]
    if args.audit:
        return 0 if audit(paths, args.audit, prefix='biofm-g34-preview-') else 1
    for path in paths:
        print(path.name)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
