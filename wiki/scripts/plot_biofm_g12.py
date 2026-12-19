#!/usr/bin/env python3
"""Build six editable teaching SVGs for Topic 11 Chapters 01–02."""

from argparse import ArgumentParser
import math
from pathlib import Path
import sys
import xml.etree.ElementTree as ET

sys.dont_write_bytecode = True

from plot_meta_g12 import normalize_description
from plot_spatial_g12 import audit, badge, smart_card, smart_table
from plot_struct_g34 import (
    BLUE, CORAL, GOLD, GOLD_INK, INK, MINT, MUTED, PALE, ROOT, ROSE,
    SAND, SKY, TEAL, SVG as StructSVG, axes, center, pair,
)

OUT = ROOT / '11-生物基础模型与Transformer应用/assets'
WHITE = '#FFFFFF'


class BioFMSVG(StructSVG):
    def save(self, model):
        self.model(model)
        normalize_description(self.root)
        ET.indent(self.root, space='  ')
        path = OUT / self.name
        ET.ElementTree(self.root).write(path, encoding='utf-8', xml_declaration=True)
        return path


def attention_quadratic():
    s = BioFMSVG('11-01-transformer-attention-and-quadratic-scaling.svg',
                 '自注意力 O(L²) 二次方膨胀与长序列突围路线',
                 '序列长度从 1,024 增至 16,384（16 倍），单头矩阵条目暴涨 256 倍；长程必须依托分块或混合算子', 920)
    pair(s, 678,
         ('Attention(Q,K,V) 二次方矩阵暴涨（16× 长度 ⇒ 256× 内存）', 'L=1,024（1.05×10⁶）对比 L=16,384（2.68×10⁸）条目'),
         ('突破 O(L²) 限制的三大生物模型工程路径', 'FlashAttention 无损分块 vs CNN 折叠 vs StripedHyena 2 亚二次'))

    smart_card(s, 78, 266, 678, 286, ROSE, '注意力矩阵 L×L 面积随长度 L 的二次暴涨 (256×)', (), CORAL)
    xp, yp = axes(s, 196, 370, 440, 118, (), [0, 128, 256], 3, 315, '', '矩阵条目倍增比例 (×)', xmin=0)
    s.rect(xp(0.8) - 44, yp(1), 88, yp(0) - yp(1), BLUE, r=4)
    center(s, xp(0.8), yp(1) - 10, '1× (1.05M)', 15, BLUE, 700)
    center(s, xp(0.8), yp(0) + 22, 'L = 1,024 bp', 15, INK, 700)
    s.rect(xp(2.2) - 44, yp(256), 88, yp(0) - yp(256), CORAL, r=5)
    center(s, xp(2.2), yp(256) - 10, '256× (2.68亿)', 15, CORAL, 700)
    center(s, xp(2.2), yp(0) + 22, 'L = 16,384 bp', 15, INK, 700)

    smart_card(s, 78, 568, 678, 120, SAND, '直觉代价：直接把 1,000,000 bp 塞入全注意力',
               ('单层单头阵将达 10¹² 浮点数，远远击穿任何单卡或百卡 GPU 显存上限！',), GOLD_INK)
    smart_card(s, 78, 702, 678, 112, SKY, '算式来源：S = Q Kᵀ / √d_k',
               ('每个位置两两匹配全部剩余位置，生成维度严格的 L × L 稠密打分表。',), BLUE)

    smart_table(s, (842, 1020, 1265, 1520), 270, 58,
                ('突围架构路线', '底层计算与显存机制', '复杂度与代表模型'),
                [('FlashAttention', '片上 SRAM 分块平铺零 HBM 物化', '精确无损；显存 O(L) (ESM-2)'),
                 ('CNN 折叠+Attention', '先卷积下采样 32/128× 后跑注意力', '缩短 L；Enformer / Borzoi'),
                 ('Hyena / 状态空间', 'FFT 隐式长卷积 + 数据门控', 'O(L log L)/O(L)；Evo 2 (1M)')],
                color=TEAL, highlights=(0, 2), font_size=15)

    smart_card(s, 842, 514, 678, 146, MINT, '为何 CNN + Transformer 仍霸榜基因组调控轨道？',
               ('TF 结合基序通常仅 6–20 bp；前端卷积精炼提纯短基序并大幅降维，',
                '后端多头注意力专注跨十万碱基整合增强子与启动子长程互作。'), TEAL)
    smart_card(s, 842, 676, 678, 138, PALE, '硬件实践准则',
               ('长文本微调生物模型必开 bf16 + FlashAttention-2；超 100k bp 序列改用亚二次或混合算子。',), MUTED)

    s.foot('定量算例：1,024² = 1,048,576 vs 16,384² = 268,435,456（精确 256×）。')
    return s.save(dict(
        l1=1024, l2=16384, length_fold=16, matrix_ratio=256,
        entries_l1=1024 * 1024, entries_l2=16384 * 16384,
        methods=['FlashAttention', 'CNN_downsample_plus_Transformer', 'Hyena_SSM'],
    ))


def bio_tokenization():
    s = BioFMSVG('11-01-bio-tokenization-1mer-kmer-bpe-frameshift.svg',
                 '生物序列分词：1-mer、固定 6-mer 与 BPE 面对单碱基突变的敏感性',
                 '1 bp 缺失即可使无重叠 6-mer 下游网格全数移位崩溃；BPE 在单碱基 SNP 后会拆变对齐长度', 920)
    pair(s, 678,
         ('三种核酸 Tokenization 设计与缩放比', '如何在“序列压缩倍数”与“单碱基精确坐标定位”间取舍'),
         ('单碱基 Indel/SNP 对三种分词网格的真实破坏演示', '非编码区 1 bp 缺失在固定 6-mer 上制造人造“移码灾变”'))

    smart_table(s, (78, 224, 384, 578, 756), 270, 58,
                ('分词流派', '序列长度缩减', '代表生物基础模型', '核心工程弊端'),
                [('1-mer 单碱基', '1×（无压缩）', 'HyenaDNA / Evo 2', '序列超长；依赖 sub-quad 算子'),
                 ('6-mer 无重叠', '6×（阵缩 36×）', 'Nucleotide Transf.', '单 bp Indel 令下游全盘错位'),
                 ('BPE 动态子词', '动态 ~4–6×', 'DNABERT-2 (117M)', '单 SNP 撕裂高频词改变长度')],
                highlights=(0,), font_size=15)

    smart_card(s, 78, 514, 678, 146, SKY, 'Nucleotide Transformer 6-mer 压缩收益与陷阱代价',
               ('词表由 4⁶ = 4,096 个六连体组成，注意力浮点量骤降至原 1/36；',
                '但六碱基边界纯粹是人为切割网格，在无密码子概念的内含子区同样硬性套框。'), BLUE)
    smart_card(s, 78, 676, 678, 138, MINT, 'DNABERT-2 (ICLR 2024) 为何弃用步长 1 重叠 6-mer？',
               ('早期 DNABERT 重叠切分既无压缩收益又泄露前后碱基信息（MLM 遮住 1 词旁邻全暴露），',
                '故改借 BPE 融合高频跨物种模体压缩长度提升吞吐效率。'), TEAL)

    smart_card(s, 842, 266, 678, 198, ROSE, '算例：第 2 位缺失 1 bp 对无重叠 6-mer 造成 100% 下游移码',
               ('参考分块： [ATGCCC]  [TGACGT]  [GGAATT]',
                '删第2位T： [AGCCCT]  [GACGTG]  [GAATT...]',
                '结果：虽然仅仅删了 1 个碱基，下游所有 6-mer 网格全部重新洗牌为陌生 Token！'), CORAL)
    smart_card(s, 842, 482, 678, 168, SAND, 'BPE 面对单碱基 SNP 出现的词长漂移问题',
               ('参考高频 8-mer 词 [CCAGGCTG] 在第 4 位突变为 A 后无法命中大词表，',
                '被迫拆分成 [CCA] + [G] + [GCTG] 三段，致变异体与参考总 Token 数不齐，跨位点对比失准！'), GOLD_INK)
    smart_card(s, 842, 666, 678, 148, MINT, '下游碱基级变异效应评估选型推荐',
               ('做精准饱和诱变 ISM、剪接边界或 eQTL 精细打分，优先选 1-mer 单核苷酸原生分辨率模型。',), TEAL)

    s.foot('参考 Zhou et al., ICLR 2024 (DNABERT-2), Dalla-Torre et al., Nat Methods 2025 (NT), Nguyen et al., 2023 (HyenaDNA)。')
    return s.save(dict(
        tokenizers=['1-mer', 'non-overlapping_6-mer', 'BPE'],
        kmer_6_attn_compute_reduction=36,
        dnabert2_params_m=117,
        indel_6mer_shift_pct=100,
    ))


def rope_and_lora():
    s = BioFMSVG('11-01-positional-encoding-rope-and-lora-math.svg',
                 '相对位置外推（RoPE / ALiBi）与低秩微调（LoRA 256× 降参）数学原理',
                 'RoPE 借旋转矩阵使内积只看相对碱基间隔；LoRA 分解 d×d 权重阵将单层微调参数压降 256 倍', 920)
    pair(s, 678,
         ('绝对位置表锁死长度 vs RoPE 相对距离不变性与 ALiBi', '(R_m q)ᵀ (R_n k) = qᵀ R_{n-m} k：只依存于偏移量 (n−m)'),
         ('LoRA 低秩适配器微调：ΔW = (α/r) · B A', '4,096 × 4,096 (16.78M) 在 r=8 下缩减至 65,536 参数（256×）'))

    smart_card(s, 78, 266, 678, 156, ROSE, '没有位置编码 = 碱基袋子（Bag of Bases）',
               ('纯粹自注意力对输入排序置换完全不变！打乱 DNA 碱基与启动子次序算出一样的结果；',
                '绝对位置嵌入（pos=0..511）一旦推理超越训练最大下标位置即彻底失效。'), CORAL)
    smart_card(s, 78, 438, 678, 198, SKY, 'RoPE 旋转位置编码数学魅力（Su 等, 2021）',
               ('为词向量两两维度施加与位置 m 成正比的二维正交旋转角 R_m：',
                '点积自然折叠成 (R_m q)ᵀ(R_n k) = qᵀ R_{n−m} k，只编码增强子与启动子的相对间隔 (n−m)！',
                '搭配调整频率基数 θ（NTK/YaRN），可将短训上下文平滑外推数倍以上。'), BLUE)
    smart_card(s, 78, 652, 678, 162, MINT, 'ALiBi（DNABERT-2 采用）线性斜率距离衰减',
               ('直接在注意力打分中减去斜率惩罚 m·|i−j|，零额外位置参数即能强效限制远距噪声顺滑外推。',), TEAL)

    smart_card(s, 842, 266, 678, 286, MINT, 'LoRA 参数降维：W₀(16.78M) → r=8 仅 65,536 参数 (256×)', (), TEAL)
    xp, yp = axes(s, 956, 368, 440, 120, (), [0, 8, 16.8], 3, 21, '', '单层训练参数 (百万)', xmin=0)
    s.rect(xp(0.8) - 44, yp(16.78), 88, yp(0) - yp(16.78), CORAL, r=5)
    center(s, xp(0.8), yp(16.78) - 10, '16.78M (全量)', 15, CORAL, 700)
    center(s, xp(0.8), yp(0) + 22, 'Full Fine-tune', 15, INK, 700)
    s.rect(xp(2.2) - 44, yp(0.5), 88, yp(0) - yp(0.5), TEAL, r=4)
    center(s, xp(2.2), yp(0.5) - 10, '0.0655M (65,536 · 256×压缩)', 14, TEAL, 700)
    center(s, xp(2.2), yp(0) + 22, 'LoRA (rank = 8)', 15, INK, 700)

    smart_card(s, 842, 570, 678, 118, SKY, '核心推理无开销优势（Zero Inference Latency）',
               ('部署前把旁路权重直接合并 W_merged = W₀ + (α/r)BA，计算图退回原生单一矩阵乘。',), BLUE)
    smart_card(s, 842, 702, 678, 112, SAND, '防微调忘却与过拟合护栏',
               ('极高秩（r=128+）在小样本下依然背诵；生物微调常用 r=4..16，只插 Q/V 投影层并监控校验损。',), GOLD_INK)

    s.foot('定量算例：4,096² = 16,777,216；r=8 下 2×4,096×8 = 65,536，16,777,216 / 65,536 = 256（Hu et al., ICLR 2022）。')
    return s.save(dict(
        lora_example=dict(dim=4096, rank=8, full_params=4096 * 4096, lora_params=2 * 4096 * 8,
                          reduction_fold=256),
        positional_methods=['Absolute_PE', 'RoPE', 'ALiBi'],
    ))


def enformer_borzoi():
    s = BioFMSVG('11-02-enformer-and-borzoi-regulatory-windows.svg',
                 '监督式顺式调控预测演进：Enformer (196 kb) 与 Borzoi (524 kb)',
                 'CNN 提取局域结合基序、Transformer 跨 TAD 汇总；Borzoi 以 32 bp 精度贯通表达与剪接', 920)
    pair(s, 678,
         ('感受野对比：从 Basenji 局部视野到半兆碱基尺度', '覆盖启动子、远端增强子与外显子/内含子全区协同'),
         ('Enformer 与 Borzoi 架构分工与输出分辨率拆解', '为何 128 bp 无法解析外显子边缘，而 32 bp RNA-seq 剖面可以'))

    smart_table(s, (78, 206, 386, 560, 756), 270, 58,
                ('调控模型', '输入窗口长度', '输出分辨率', '目标监督轨道特征'),
                [('Basenji2', '~131,072 bp', '128 bp 分箱', '膨胀卷积极限，缺长程注意力'),
                 ('Enformer', '196,608 bp', '128 bp 分箱', '5,313 条 CAGE/DNase/ChIP'),
                 ('Borzoi', '524,288 bp', '32 bp 细粒分箱', '双链 RNA-seq 覆盖与剪接/APA')],
                highlights=(1, 2), font_size=15)

    smart_card(s, 78, 514, 678, 146, SKY, 'Enformer（Avsec 等, Nat Methods 2021）结构解剖',
               ('输入 196,608 bp → 多级残差 CNN 步进压缩成 1,536 个 128 bp Token →',
                '11 层相对位置注意力层传递远端效应 → 裁剪中央核心 896 个箱体输出 5,313 个轨道值。'), BLUE)
    smart_card(s, 78, 676, 678, 138, MINT, 'Borzoi（Linder 等, Nat Genetics 2025）U-Net 上采样飞跃',
               ('在跨 524,288 bp 跑完注意力后再借跳跃连接（Skip-connection）上采样还原 32 bp 分辨率，',
                '因此能同时解析“总表达高低 + 外显子剪接 + 多聚腺苷酸化尾位置 (APA)”变化。'), TEAL)

    smart_card(s, 842, 266, 678, 174, MINT, '为什么预测基因体 RNA 覆盖必须提升到 32 bp？',
               ('人类典型内含外显子长度往往只有 100–150 bp；128 bp 粗分箱会把外显子剪接边缘糊成一片，',
                '压缩至 32 bp 分箱后，剪接供体/受体陡峭阶跃剖面清晰呈现，可同时诊断转录后突变。'), TEAL)
    smart_card(s, 842, 458, 678, 174, SAND, '跨物种联合预训练的物理机理收益',
               ('共同训练人类 + 小鼠同源调控轨道相当于把训练集正交样本翻倍，并迫使模型学到跨进化保守的',
                '真正 TF 语法而不是背诵人类单基因特异 GC 含量偏置。'), GOLD_INK)
    smart_card(s, 842, 650, 678, 164, ROSE, '监督训练轨道固有物理局限',
               ('只看有限参考组织测好的轨道（如 ENCODE 永生细胞系），模型无法凭空推断未测过的罕见临床',
                '微环境特异响应，也容易在个体微小 SNP 方向预测时翻车。'), CORAL)

    s.foot('Avsec et al., Nat Methods 2021 (Enformer); Linder et al., Nat Genetics 2025 (Borzoi)。')
    return s.save(dict(
        enformer=dict(input_bp=196608, bin_bp=128, core_output_bins=896, tracks=5313),
        borzoi=dict(input_bp=524288, bin_bp=32, outputs=['RNA-seq_coverage', 'splicing', 'polyadenylation']),
    ))


def personal_eqtl_failure():
    s = BioFMSVG('11-02-personal-genome-eqtl-sign-failure.svg',
                 '个人基因组 eQTL 预测陷阱：跨基因神准 vs 个体间调控方向反转',
                 'Sasse & Huang (Nat Genet 2023) 揭示参考基因组训出的调控模型跨个体预测往往搞反增减符号', 920)
    pair(s, 678,
         ('两种完全混淆的评价维度（Across-gene vs Personal eQTL）', '高 R 跨基因基准不能外推保证单个 SNP 引发的调控正负号'),
         ('为何个人单倍型评估常发生 Sign Failure 及合规补救', '缺乏个体配对监督信号导致大模型输给简单线性 PrediXcan'))

    smart_card(s, 78, 266, 678, 174, MINT, '✅ 表现极佳：跨不同基因比较（Gene A vs Gene B）',
               ('拿参考基因组比较“带开放 TATA 启动子的高表达管家基因”与“关闭异染色质基因”，',
                'Enformer / Basenji 轻松取得高 Pearson R：因为它擅长认出不同基因宏观结构特征！'), TEAL)
    smart_card(s, 78, 458, 678, 188, ROSE, '❌ 频发符号反转：同一基因跨个人（Ref vs Alt eQTL Carry）',
               ('给定真人群排队（ROSMAP / Geuvadis）个体携带的实际非编码 eQTL 单核苷酸突变：',
                '模型预测出的 Ref→Alt 表达偏移方向经常与真实 RNA-seq 测定方向恰好相反（Sign flip），',
                '跨个人变异解释率 R² 极微弱，甚至落后线性加性统计学基线 PrediXcan！'), CORAL)
    smart_card(s, 78, 662, 678, 152, PALE, '根本原因：只有“一套”参考序列的训练偏差',
               ('即便看了全人类基因组的 30 亿个碱基位置，它学的是“不同位点之间的差异”，而不是成千上万个体',
                '微弱等位变异导致同一位置稳态轻微上调还是下调的精细方向律。'), MUTED)

    smart_card(s, 842, 266, 678, 198, SAND, '常见多基因小微位点 vs 罕见高外显核心模体损伤',
               ('• 如果罕见变异直接彻底破坏了核心 TATA-box 或典型 CTCF / SP1 结合基序，模型尚可识别；',
                '• 对贡献温和、多效共定位（LD 强连锁）的常见人群 eQTL，模型在远距离叠加效应中极易失真。'), GOLD_INK)
    smart_card(s, 842, 482, 678, 166, SKY, '合格非编码变异大模型验证流程',
               ('严禁只拿 single in silico delta score 下判断！',
                '须在独立精细定位 eQTL (PIP > 0.9) 上专门汇报“方向一致率 (Directional Concordance)”。'), BLUE)
    smart_card(s, 842, 664, 678, 150, MINT, '改进前沿：个人基因组（Personal Genome）微调校准',
               ('在成对 WGS+RNA-seq 个人队列上微调模型残差或结合 MPRA 报告基因海量突变文库纠正符号偏差。',), TEAL)

    s.foot('引自 Nature Genetics 2023 双重背靠背评测：Sasse et al. (pp. 2060–2064) 与 Huang et al. (pp. 2056–2059)。')
    return s.save(dict(
        critiques=['Sasse et al., Nat Genet 2023', 'Huang et al., Nat Genet 2023'],
        strong_axis='across-gene reference prediction',
        failing_axis='across-individual personal genome eQTL sign direction',
        baseline_benchmark='PrediXcan linear eQTL model',
    ))


def dna_fm_landscape():
    s = BioFMSVG('11-02-dna-foundation-models-nt-hyena-evo2.svg',
                 '自监督 DNA 基础模型演进：NT、HyenaDNA/Evo 2 与 AlphaGenome',
                 '从定长 6-mer 掩码分类跨越至百万碱基（1 Mb）单核苷酸自回归生成与多模态精细轨道推演', 920)
    cols = [
        (48, 'A', 'Nucleotide Transformer', 'Dalla-Torre 等, Nat Methods 2025', SKY, BLUE,
         [('词表与架构', '非重叠 6-mer + 双向编码器，最高 2.5B 参数'),
          ('预训练语料', '千份人类基因组 + 跨多物种参考基因组'),
          ('强项定位', '下游表观区/增强子/启动子有监督特征迁移分类'),
          ('固有局限', '受限几 kb 短窗及 6-mer 面对 Indel 的偏移网格')]),
        (558, 'B', 'HyenaDNA → Evo / Evo 2', 'Nguyen 2023/2024; Brixi 2025', MINT, TEAL,
         [('词表与架构', '1-mer 单碱基字节级 + StripedHyena 2 混合算子'),
          ('最大上下文', '突破性拓展至 1,000,000 bp (1 Mb) 连续序列'),
          ('强项定位', '零样本全基因组有害度评分与合成基因系统从头生成'),
          ('固有局限', '预训练算力极巨且自回归生成体仍须湿实验验证')]),
        (1068, 'C', 'AlphaGenome（百万多模态）', 'Google DeepMind 2025/2026', SAND, GOLD_INK,
         [('词表与架构', '长上下文混合架构预测精细生物功能全剖面'),
          ('最大上下文', '直接达到 1,000,000 bp (1 Mb) 单碱基输出分辨'),
          ('强项定位', '联合统一输出转录、剪接、染色质可及与 3D 接触轨道'),
          ('固有局限', '依然面临跨个人微弱遗传变异及罕见细胞态校验挑战')]),
    ]
    for cx, letter, title, sub, fill, ink, items in cols:
        s.panel(cx, 158, 484, 678, letter, title, sub)
        y = 266
        for heading, desc in items:
            is_warn = '局限' in heading
            smart_card(s, cx + 22, y, 440, 126, ROSE if is_warn else fill,
                       heading, (desc,), CORAL if is_warn else ink, title_size=19, body_size=16)
            y += 140

    s.foot('Dalla-Torre et al., Nat Methods 2025; Nguyen et al., 2023/2024; Brixi et al., 2025; Google DeepMind AlphaGenome.')
    return s.save(dict(
        models=[
            dict(name='Nucleotide Transformer', tokenizer='6-mer', max_params_b=2.5),
            dict(name='Evo 2', architecture='StripedHyena 2', context_bp=1_000_000, resolution='1-bp'),
            dict(name='AlphaGenome', context_bp=1_000_000, resolution='1-bp', outputs='multimodal_regulatory_tracks'),
        ],
    ))


FIGURES = (
    attention_quadratic,
    bio_tokenization,
    rope_and_lora,
    enformer_borzoi,
    personal_eqtl_failure,
    dna_fm_landscape,
)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--audit', type=Path, help='render PNG previews and write a geometry audit report')
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    paths = [figure() for figure in FIGURES]
    if args.audit:
        return 0 if audit(paths, args.audit, prefix='biofm-g12-preview-') else 1
    for path in paths:
        print(path.name)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
