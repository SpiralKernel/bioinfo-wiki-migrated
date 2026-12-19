#!/usr/bin/env python3
"""Build the six editable SVGs for structure chapters 03–04.

    /usr/bin/python3 scripts/plot_struct_g34.py --audit /tmp/struct-g34-audit.json
"""
from argparse import ArgumentParser
import json
import math
from pathlib import Path
import sys
import tempfile
import xml.etree.ElementTree as ET

sys.dont_write_bytecode = True

from plot_reg_g34 import (
    BLUE, CORAL, GOLD, GOLD_INK, GRID, INK, MINT, MUTED, PALE, ROOT, ROSE,
    SAND, SKY, TEAL, TE_INK, SVG as RegSVG, axes, card, center, key, pair,
)

OUT = ROOT / '08-蛋白质结构预测与功能设计/assets'
ESM_SOURCE = '10.1126/science.ade2574'
FOLDSEEK_SOURCE = '10.1038/s41587-023-01773-0'
DIFFDOCK_SOURCE = 'https://arxiv.org/abs/2210.01776'
POSEBUSTERS_SOURCE = '10.1039/D3SC04185A'


class SVG(RegSVG):
    def save(self):
        ET.indent(self.root, space='  ')
        path = OUT / self.name
        ET.ElementTree(self.root).write(path, encoding='utf-8', xml_declaration=True)
        return path


def token_row(s, x, y, tokens, *, step=48, highlight=None, fill=SKY, color=BLUE):
    for i, token in enumerate(tokens):
        left = x+i*step
        marked = i == highlight
        s.rect(left, y, step-6, 36, SAND if marked else fill, r=5)
        center(s, left+(step-6)/2, y+25, token, 16, GOLD_INK if marked else color, 700)


def esm_llr():
    s = SVG('08-03-esm-plm-and-zero-shot-llr.svg', 'ESM-2 如何用序列上下文给突变打分',
            '遮住目标残基，比较模型在同一上下文中赋予突变型与野生型的概率。', 878)
    pair(s, 618, ('自监督掩码语言建模（MLM）', '从亿级天然蛋白序列学习隐式进化约束'),
         ('零样本突变效应的对数似然比', '两处位点的教学算例。两个条形共用零点与尺度。'))

    sequence, mask_pos = 'MKTAYIAK', 3
    mask_label = f'第 {mask_pos+1} 位示例'
    masked = [*sequence]
    masked[mask_pos] = 'MASK'
    s.text(88, 282, '单条蛋白序列', 20, BLUE, weight=700)
    token_row(s, 88, 297, sequence, step=68, highlight=mask_pos)
    s.line(323, 339, 323, 363, MUTED, 1.6, arrow=True)
    token_row(s, 88, 371, masked, step=68, highlight=mask_pos)
    s.text(746, 396, mask_label, 18, GOLD_INK, 'end', 700)
    s.line(418, 418, 418, 443, MUTED, 1.6, arrow=True)
    card(s, 85, 452, 668, 111, SKY, 'Transformer 全局自注意力',
         ('同时利用上游与下游残基。无需构造 MSA 或输入三维坐标。',), BLUE)
    s.line(418, 573, 418, 598, MUTED, 1.6, arrow=True)
    s.rect(85, 608, 668, 127, MINT, r=12)
    s.text(106, 646, 'P(aaᵢ | S₋ᵢ)', 30, TEAL, weight=700)
    s.text(106, 681, 'S₋ᵢ 提供上下文，模型输出第 i 位上', 19, INK)
    s.text(106, 710, '20 种标准氨基酸的条件概率。', 19, INK)

    s.text(851, 290, 'LLR = ln(P_mut / P_wt)', 28, INK, weight=700)
    domain = (-3.2, 1.2)
    x = lambda score: 876+602*(score-domain[0])/(domain[1]-domain[0])
    s.line(x(domain[0]), 618, x(domain[1]), 618, MUTED, 1.5)
    s.line(x(0), 363, x(0), 618, MUTED, 1.6)
    for tick in range(-3, 2):
        s.line(x(tick), 618, x(tick), 625, MUTED)
        center(s, x(tick), 649, str(tick).replace('-', '−'), 17, MUTED)
    center(s, 1177, 684, 'LLR（自然对数，无量纲）', 18, MUTED)
    examples = (
        ('位点算例 A', .80, .05, 407, CORAL, TE_INK, '模型显著不偏好'),
        ('位点算例 B', .20, .40, 556, TEAL, TEAL, '高上下文相容'),
    )
    model = []
    for name, wt, mut, y, color, ink, note in examples:
        llr = math.log(mut/wt)
        s.text(873, y-70, name, 22, ink, weight=700)
        s.text(873, y-35, f'P(wt) = {wt:.2f}  →  P(mut) = {mut:.2f}', 19, INK)
        s.rect(min(x(0), x(llr)), y-19, abs(x(llr)-x(0)), 31, color, r=3)
        s.text(x(0)+14 if llr < 0 else x(0)-14, y+4, f'{llr:+.4f}', 27, ink,
               'start' if llr < 0 else 'end', 700)
        s.text(873, y+37, note, 18, ink)
        model.append(dict(site=name, interpretation=note, p_wt=wt, p_mut=mut, ratio=mut/wt, llr=llr,
                          llr_display=f'{llr:+.4f}'))
    s.text(852, 731, '使用预训练模型，无需用该位点的实验标签微调。', 18, MUTED)
    s.foot('LLR 仅衡量该序列上下文中相对野生型的模型偏好，不直接判定致病性、功能增益或稳定性。')
    s.model(dict(example_type='worked example and MLM schematic', reference=ESM_SOURCE,
                 mlm=dict(model='ESM-2', training='self-supervised masked language modeling',
                          corpus_scale='hundreds of millions of protein sequences', context='whole sequence',
                          uses_msa=False, uses_structure=False, canonical_amino_acids=20,
                          toy_sequence=sequence, masked_position_1_based=mask_pos+1, masked_tokens=masked,
                          masked_position_label=mask_label),
                 zero_shot=dict(formula='ln(P_mut / P_wt)',
                                score_meaning='relative contextual sequence compatibility versus wild type',
                                examples=model, plot_domain=domain)))
    return s.save()


def orphan_folding():
    s = SVG('08-03-orphan-genes-esmfold-vs-af2.svg', 'MSA 深度影响单序列折叠与 AlphaFold2 的取舍',
            '同源序列稀少时，单序列语言模型提供隐式约束。深 MSA 可提高 AlphaFold2 的精度上限。', 899)
    pair(s, 639, ('预测精度随 MSA 深度的变化', '定性趋势示意，纵轴不对应实测 GDT 或 TM-score'),
         ('GPU 初筛与关键靶标复核', '按吞吐量与证据需求分配算力'))
    key(s, 88, 280, 'ESMFold · 单序列输入', TEAL)
    key(s, 405, 280, 'AlphaFold2 · MSA 驱动', BLUE, '9 6')

    left, top, width, height = 139, 338, 579, 267
    x = lambda depth: left+width*math.log10(depth)/3
    y = lambda relative_accuracy: top+height*(1-relative_accuracy)
    depth_ticks = ((1, '仅查询/无额外同源 (MSA=1)'), (10, '10'), (100, '100'), (1000, '1,000+'))
    s.rect(left, top, x(4)-left, height, MINT, r=0)
    s.line(left, top+height, left, top, MUTED, 1.5, arrow=True)
    s.line(left, top+height, left+width, top+height, MUTED, 1.5)
    s.text(94, 326, '相对预测精度', 18, MUTED)
    for depth, label in depth_ticks:
        px = x(depth)
        s.line(px, top+height, px, top+height+7, MUTED)
        if depth == 1:
            s.text(85, top+height+31, label, 17, MUTED)
        else:
            center(s, px, top+height+31, label, 17, MUTED)
    center(s, 429, 674, '可用 MSA 有效深度（对数刻度）', 18, MUTED)
    esm_accuracy = .60
    s.line(x(1), y(esm_accuracy), x(1000), y(esm_accuracy), TEAL, 4)
    af2_curve = tuple((x(10**(3*i/120)), y(.20+.70/(1+math.exp(-9*(i/120-.43)))))
                      for i in range(121))
    s.poly(af2_curve, BLUE, 4, stroke_dasharray='9 6')
    s.text(155, 414, '孤儿区', 21, TEAL, weight=700)
    s.text(706, 354, '深 MSA 区', 20, BLUE, 'end', 700)
    card(s, 85, 700, 669, 77, MINT, 'MSA 仅含查询时，ESMFold 可反超单序列 AF2',
         ('例如宏基因组或病毒来源的孤儿蛋白。',))

    steps = (
        (264, 90, SKY, BLUE, '单条氨基酸序列', ('跳过 HHblits / MMseqs2 同源搜索和 MSA 构建。',)),
        (386, 110, MINT, TEAL, 'ESMFold 在 GPU 上批量预测骨架',
         ('ESM-2 表征 → Folding Trunk → 原子级结构。', '较含 MSA 搜索的 AF2 全流程快约 1–2 个数量级。')),
        (528, 99, SKY, BLUE, 'AF2 / AF3 精修并复核关键靶标',
         ('海量骨架先粗筛，再复核候选。深 MSA 可用时优先利用同源约束。',)),
    )
    for i, (top_step, height_step, fill, color, title, lines) in enumerate(steps):
        card(s, 850, top_step, 665, height_step, fill, title, lines, color)
        if i+1 < len(steps):
            s.line(1182, top_step+height_step+6, 1182, steps[i+1][0]-7, MUTED, 1.6, arrow=True)
    card(s, 850, 669, 665, 108, ROSE, '长链显存警示 · > 1,500 aa',
         ('可能显存耗尽（OOM），具体取决于硬件与推理设置。',), TE_INK)
    s.foot('MSA 深度计入查询序列；无额外同源时深度为 1。折叠精度与推理加速均受输入和设置影响。')
    s.model(dict(example_type='qualitative trend and throughput workflow', reference=ESM_SOURCE,
                 precision_plot=dict(schematic=True, x_axis='available MSA effective depth',
                                     x_transform='log10 of positive depth including the query',
                                     no_additional_homologs_depth=1,
                                     display_tick_labels=[label for _, label in depth_ticks],
                                     depth_ticks=[depth for depth, _ in depth_ticks], y_units=None,
                                     esmfold_input_msa=False, shallow_advantage='ESMFold can outperform AF2',
                                     deep_advantage='AF2 with a deep MSA'),
                 workflow=['single sequence', 'ESMFold GPU screening', 'AF2/AF3 review of shortlisted targets'],
                 approximate_speed_order_range=[1, 2], speed_baseline='AF2 pipeline including MSA search',
                 oom_warning=dict(sequence_length_aa_gt=1500, hardware_and_settings_dependent=True)))
    return s.save()


def foldseek_encoding():
    s = SVG('08-03-foldseek-3di-alphabet-and-speed.svg', 'Foldseek 将三维接触编码成可检索的结构序列',
            '3Di 与氨基酸序列逐位对应，结合快速预过滤和局部比对搜索远缘结构。', 916)
    pair(s, 657, ('从最近接触邻居到 3Di 字母', '每个残基对应一个离散结构状态'),
         ('对数加速与远缘候选复核', '全库相对搜索加速范围，按原文基准的数量级表示'))

    positions = ((108, 380), (152, 339), (205, 321), (264, 326), (319, 358),
                 (305, 406), (258, 435), (202, 419), (169, 385), (128, 424))
    residue_i, residue_j = 3, 8
    s.poly(positions, BLUE, 3.3)
    x_i, y_i = positions[residue_i-1]
    x_j, y_j = positions[residue_j-1]
    s.line(x_i, y_i, x_j, y_j, TEAL, 2.6, dash='6 4')
    for idx, (px, py) in enumerate(positions, 1):
        marked = idx in (residue_i, residue_j)
        s.circle(px, py, 9 if marked else 5, TEAL if marked else SKY, '#FFFFFF' if marked else BLUE, 1.5)
    center(s, x_i+1, y_i-17, '残基 i', 17, TEAL, 700)
    center(s, x_j-7, y_j+33, '邻居 j', 17, TEAL, 700)
    s.text(377, 319, '空间最近的接触邻居', 23, TEAL, weight=700)
    s.text(377, 355, '按虚拟中心选邻居，捕捉三级接触。', 18, INK)
    s.text(377, 389, '用 10 维相对几何描述距离、角度', 18, INK)
    s.text(377, 419, '及序列间隔。VQ-VAE 量化为 20 个状态。', 18, INK)
    s.line(83, 475, 754, 475, GRID)

    aa, states = 'MKTAYIAKRG', 'DVLAVRHPQE'
    for y0, label, tokens, fill, color in ((495, 'AA', aa, SKY, BLUE), (542, '3Di', states, MINT, TEAL)):
        s.text(91, y0+25, label, 20, color, weight=700)
        token_row(s, 179, y0, tokens, step=54, highlight=residue_i-1, fill=fill, color=color)
    s.text(90, 613, '两行各用 20 字母表，等长编码后按位配对。', 18, MUTED)
    s.line(418, 628, 418, 652, MUTED, 1.6, arrow=True)
    card(s, 85, 661, 669, 122, SKY, 'MMseqs2 k-mer 预过滤 → Smith–Waterman',
         ('3Di + AA（--alignment-type 2），采用仿射空位罚分。', '候选可再用 lDDT 或 TM-score 重排。'), BLUE)

    speed_orders = (4, 5)
    start, scale, baseline = 885, 113, 380
    s.rect(start+speed_orders[0]*scale, 335, scale, 42, MINT, r=5)
    s.line(start+speed_orders[0]*scale, 355, start+speed_orders[1]*scale, 355, TEAL, 5)
    for order in speed_orders:
        s.circle(start+order*scale, 355, 6, TEAL)
    for order, label in enumerate(('1×', '10¹', '10²', '10³', '10⁴', '10⁵')):
        px = start+order*scale
        s.line(px, baseline, px, baseline+7, MUTED)
        center(s, px, baseline+31, label, 17, MUTED)
    s.line(start, baseline, start+5*scale, baseline, MUTED)
    s.text(885, 354, '传统结构比对基线', 18, MUTED, weight=700)
    s.text(1451, 319, 'Foldseek 论文基准 · 10⁴–10⁵×', 22, TEAL, 'end', 700)
    center(s, 1168, 450, '相对速度倍数（log₁₀ 尺度）', 18, MUTED)

    card(s, 850, 474, 665, 111, MINT, '序列一致性 < 15% 仍可检索远缘结构',
         ('相似折叠提供候选线索，再用统计显著性与覆盖度复核。',))
    s.rect(850, 605, 665, 178, SAND, r=12)
    s.text(872, 644, '过滤短模体假阳性', 22, GOLD_INK, weight=700)
    s.text(872, 678, 'E < 1e−3      TM-score ≥ 0.50', 22, INK, weight=700)
    s.text(872, 708, '注明归一化方向：qtmscore（查询长）/ ttmscore（目标长）。', 18, INK)
    s.text(872, 738, '双向覆盖度建议 0.7–0.8，示例 -c 0.7 --cov-mode 0', 18, INK)
    s.text(872, 768, '例如仅共享 40 aa β-发卡的局部命中。', 18, MUTED)
    s.foot('左侧字母串为编码示意。加速范围取自 Foldseek 论文基准。运行时间受数据库、硬件和配置影响。')
    s.model(dict(example_type='encoding schematic and benchmark speed-up range', reference=FOLDSEEK_SOURCE,
                 encoding=dict(neighbor='nearest virtual center', geometry_dimensions=10,
                               quantizer='VQ-VAE', alphabet_sizes=dict(AA=20, three_di=20),
                               toy_strings=dict(AA=aa, three_di=states), focal_residue_1_based=residue_i,
                               neighbor_1_based=residue_j),
                 search=dict(alignment_type=2, engine='MMseqs2', prefilter='k-mer',
                             alignment='Smith–Waterman with affine gaps and 3Di + AA substitutions',
                             reranking=['lDDT', 'TM-score']),
                 speedup=dict(orders_of_magnitude=speed_orders, factor_range=[10**n for n in speed_orders],
                              baseline_factor=1, axis='log10', baseline='traditional structure alignment',
                              benchmark='Foldseek paper', reference=FOLDSEEK_SOURCE),
                 twilight=dict(sequence_identity_pct_lt=15, evalue_lt=1e-3, tm_score_min=.50,
                               tm_score_normalization=dict(qtmscore='query length', ttmscore='target length'),
                               bilateral_coverage_recommended=[.7, .8], coverage_example=.7,
                               cov_mode=0, short_motif_example_aa=40)))
    return s.save()


def ligand(s, x, y, *, angle=0, scale=1, color=TEAL):
    """Use the same abstract ligand glyph in the docking and pocket diagrams."""
    def point(dx, dy):
        c, sn = math.cos(angle), math.sin(angle)
        return x+scale*(c*dx-sn*dy), y+scale*(sn*dx+c*dy)

    ring = [(25*math.cos(i*math.tau/6), 25*math.sin(i*math.tau/6)) for i in range(6)]
    s.poly([point(*p) for p in (*ring, ring[0])], color, 3.5*scale, fill='#FFFFFF')
    s.poly([point(*p) for p in ((25, 0), (45, 0), (59, -13))], color, 3.5*scale)
    s.circle(*point(59, -13), 4.7*scale, color)


def docking_comparison():
    s = SVG('08-04-diffdock-vs-vina-and-posebusters.svg', '分子对接的三项工作：采样、排序与物理质检',
            'Smina / Vina 和 DiffDock 用不同方法产生并排序候选构象，PoseBusters 审查构象的物理化学合理性。', 862)
    panels = (
        (48, 'A', 'Smina / AutoDock Vina', '局部构象搜索与经验评分', SKY, BLUE),
        (556, 'B', 'DiffDock / DiffDock-L', '盲对接与扩散生成', MINT, TEAL),
        (1064, 'C', 'PoseBusters', '候选构象的物理化学检查', ROSE, TE_INK),
    )
    for x, letter, title, subtitle, fill, color in panels:
        s.panel(x, 158, 488, 602, letter, title, subtitle)
        s.rect(x+32, 263, 424, 187, fill, r=11)

    # Vina confines the search to a defined grid box.
    s.path('M 105 382 C 135 317 166 307 205 332 C 236 359 274 362 313 320 '
           'C 358 275 405 299 479 332 L 479 411 H 105 Z', BLUE, 2, fill='#DCE9F2')
    s.rect(200, 292, 163, 113, 'none', BLUE, r=0, stroke_width=2, stroke_dasharray='8 5')
    ligand(s, 260, 327, angle=-.45, scale=.72, color=BLUE)

    # Several initial poses converge toward a pocket under learned denoising.
    s.path('M 613 380 C 652 331 688 337 717 357 C 747 380 771 398 799 375 '
           'C 840 338 890 291 987 335 L 987 411 H 613 Z', TEAL, 2, fill='#D8EBE7')
    ligand(s, 651, 310, angle=-.6, scale=.49, color=BLUE)
    ligand(s, 930, 307, angle=2.75, scale=.49, color=BLUE)
    s.line(692, 314, 763, 352, MUTED, 1.6, dash='6 4', arrow=True)
    s.line(880, 326, 819, 351, MUTED, 1.6, dash='6 4', arrow=True)
    ligand(s, 780, 363, angle=-.2, scale=.66)

    # The circles show overlapping van der Waals envelopes in a failed pose.
    s.circle(1267, 345, 53, '#DAA99B', CORAL, 2)
    s.circle(1326, 355, 43, '#F1D7CE', TE_INK, 2)
    s.line(1291, 337, 1309, 355, TE_INK, 3)
    s.line(1309, 337, 1291, 355, TE_INK, 3)
    center(s, 1308, 426, '配体–蛋白原子间距过小', 18, TE_INK, 700)

    rows = (
        (48, BLUE, '指定口袋与网格盒', ('在盒内优化配体平移、旋转与单键扭转。',),
         '经验打分', ('氢键、疏水、空间排斥与扭转熵罚分。', '可用 GNINA CNNscore 重打分。')),
        (556, TEAL, '无需指定口袋或搜索盒', ('对平移、旋转和扭转逐步去噪。', '从随机姿态生成多个候选构象。'),
         'Confidence 排序', ('衡量预测结合姿态的可信度。', '结合亲和力 Kd 需要独立测量。')),
        (1064, TE_INK, '检查配体化学几何', ('核对键长、键角、环平面性、手性和分子内自撞。',),
         '排除范德华碰撞', ('检查配体与蛋白原子间距，过滤穿模构象。',
                          '实验共晶重对接（-l）：RMSD < 2 Å', '命中参照姿态也不能替代物理质检。')),
    )
    for x, color, first, first_lines, second, second_lines in rows:
        left = x+34
        for y0, title, lines in ((492, first, first_lines), (614, second, second_lines)):
            s.text(left, y0, title, 23, color, weight=700)
            for j, line in enumerate(lines):
                s.text(left, y0+35+j*30, line, 18, INK)
        s.line(left, 574, x+456, 574, GRID)
    s.foot('两个对接方法的候选构象均可用 PoseBusters 检查。图中口袋、配体与范德华包络为机制示意。')
    s.model(dict(example_type='method comparison schematic',
                 references=['10.1002/jcc.21334', DIFFDOCK_SOURCE, POSEBUSTERS_SOURCE],
                 vina=dict(methods=['Smina', 'AutoDock Vina'], search_box=True,
                           pose_degrees_of_freedom=['translation', 'rotation', 'torsion'],
                           scoring='empirical', terms=['hydrogen bond', 'hydrophobic', 'steric repulsion',
                                                       'rotatable bond penalty'], optional_rescore='GNINA CNNscore'),
                 diffdock=dict(methods=['DiffDock', 'DiffDock-L'], search_box=False,
                               sampling='denoising diffusion on translation, rotation and torsion',
                               confidence_target='pose correctness', confidence_is_kd=False),
                 posebusters=dict(checks=['bond lengths', 'bond angles', 'ring planarity', 'chirality',
                                          'intramolecular clashes', 'protein-ligand van der Waals clashes'],
                                  geometric_reference_rmsd_A_lt=2, is_separate_from_rmsd=True,
                                  rmsd_validation=dict(context='redocking against an experimental co-crystal ligand pose',
                                                       reference_ligand_option='-l'))))
    return s.save()


def pocket(s, x, y, *, blocked):
    """Illustrate the same binding site with and without side-chain rearrangement."""
    s.path('M 8 16 Q 60 -11 112 19 Q 97 49 123 77 Q 156 101 183 77 '
           'Q 211 49 194 19 Q 242 -9 288 16 L 288 104 L 8 104 Z',
           BLUE, 2.1, fill=SKY, transform=f'translate({x} {y})')
    s.path('M 205 29 L 179 43 L 154 38' if blocked else 'M 205 29 L 224 55 L 246 49',
           TE_INK if blocked else BLUE, 6, transform=f'translate({x} {y})')
    ligand(s, x+138, y+(25 if blocked else 51), scale=.65, color=TE_INK if blocked else TEAL)
    if blocked:
        s.line(x+164, y+29, x+180, y+47, TE_INK, 2.8)
        s.line(x+180, y+29, x+164, y+47, TE_INK, 2.8)


def docking_thermodynamics():
    s = SVG('08-04-docking-search-vs-scoring-trap.svg', '对接打分误差可接近微摩尔与纳摩尔结合的能量差',
            '以标准结合自由能比较解离常数，再看刚性口袋与打分近似如何影响候选排序。', 942)
    pair(s, 682, ('室温下 Kd 与结合自由能的换算', '同一温度和 1 M 标准态下的热力学手算'),
         ('刚性空态口袋与打分近似', '受体侧链的摆放可以改变配体能否进入口袋'))

    temperature, gas_constant, standard_state = 298.15, .0019872, 1.0
    rt = temperature*gas_constant
    kd_nM, kd_uM = 1e-9, 1e-6
    dg_nM, dg_uM = (rt*math.log(kd/standard_state) for kd in (kd_nM, kd_uM))
    delta, ratio = dg_nM-dg_uM, kd_uM/kd_nM
    s.text(88, 287, 'ΔG° = RT ln(Kd / 1 M)', 30, INK, weight=700)
    s.text(89, 325, f'T = {temperature:.2f} K   ·   RT ≈ {rt:.4f} kcal/mol', 21, MUTED)

    domain, plot_x, plot_w = (-16, -4), 114, 609
    x = lambda dg: plot_x+plot_w*(dg-domain[0])/(domain[1]-domain[0])
    errors = (2, 3)
    s.text(89, 376, '对接打分误差示意 · 量级 2–3 kcal/mol', 20, GOLD_INK, weight=700)
    for estimate, fill in ((errors[1], SAND), (errors[0], '#E5D6B1')):
        s.rect(x(dg_uM-estimate), 396, x(dg_uM+estimate)-x(dg_uM-estimate), 32, fill, r=3)
    s.line(x(dg_uM), 394, x(dg_uM), 431, GOLD_INK, 2)
    s.text(x(dg_uM), 456, '以 1 μM 点为参照，内带 ±2，外带 ±3', 17, GOLD_INK, 'middle')
    s.line(plot_x, 527, plot_x+plot_w, 527, MUTED, 1.7)
    for tick in range(-16, -3, 2):
        px = x(tick)
        s.line(px, 527, px, 534, MUTED)
        center(s, px, 557, f'{tick}'.replace('-', '−'), 17, MUTED)
    center(s, 418, 585, '标准结合自由能 ΔG°（kcal/mol）', 18, MUTED)
    for kd_label, dg, color in (('1 nM', dg_nM, TEAL), ('1 μM', dg_uM, BLUE)):
        s.circle(x(dg), 527, 7.5, color, '#FFFFFF', 1.6)
        center(s, x(dg), 484, kd_label, 19, color, 700)
        center(s, x(dg), 510, f'{dg:.4f}'.replace('-', '−'), 20, color, 700)
    bracket_y = 613
    s.line(x(dg_nM), bracket_y, x(dg_uM), bracket_y, INK, 1.6)
    for dg in (dg_nM, dg_uM):
        s.line(x(dg), bracket_y-7, x(dg), bracket_y+7, INK, 1.6)
    center(s, (x(dg_nM)+x(dg_uM))/2, 652,
           f'1 nM − 1 μM：{delta:.4f} kcal/mol'.replace('-', '−'), 23, INK, 700)
    card(s, 85, 693, 668, 115, MINT, f'解离常数相差 {ratio:,.0f} 倍',
         ('独立打分误差带可能令排序反转。', '图中只画出 1 μM 一侧的误差带。'))

    for top_x, blocked, title, color in (
        (851, True, '刚性 Apo / AF2', TE_INK),
        (1189, False, '结合态口袋', TEAL),
    ):
        s.rect(top_x, 262, 326, 202, ROSE if blocked else MINT, r=10)
        center(s, top_x+163, 295, title, 21, color, 700)
        pocket(s, top_x+15, 312, blocked=blocked)
        center(s, top_x+163, 445, '侧链阻塞，真阳性可能漏筛' if blocked else '诱导契合，侧链让出空间',
               17, color, 700)
    s.text(851, 508, '经验分数容易忽略的贡献', 23, INK, weight=700)
    cautions = (
        ('构象熵损失', '结合限制可旋转单键，柔性配体的熵罚可能被低估。'),
        ('去溶剂化与水网络', '脱水有代价。桥接水与金属配位极化也可能遗漏。'),
        ('跨靶标比较', '口袋性质改变分数基线，直接横向比较会误导排序。'),
    )
    for i, (title, detail) in enumerate(cautions):
        top = 530+i*87
        s.rect(850, top, 665, 76, (SKY, MINT, SAND)[i], r=9)
        s.text(869, top+29, title, 20, (BLUE, TEAL, GOLD_INK)[i], weight=700)
        s.text(869, top+57, detail, 18, INK)
    s.text(851, 805, '对接打分用于候选排序。Kd 和 ΔG° 需独立测定或估计。', 18, TE_INK, weight=700)
    s.foot('用未舍入的 RT 计算，图中显示四位小数。误差带只表示教学量级，各靶标的对接打分误差须单独评估。')
    s.model(dict(example_type='thermodynamic worked example and schematic receptor pockets',
                 thermodynamics=dict(temperature_K=temperature, R_kcal_per_mol_K=gas_constant,
                                     RT_kcal_per_mol=rt, RT_display=round(rt, 4), standard_state_M=standard_state,
                                     formula='DeltaG_std = RT * ln(Kd / standard_state)',
                                     Kd_M=[kd_uM, kd_nM], deltaG_kcal_per_mol=[dg_uM, dg_nM],
                                     deltaG_display=[round(v, 4) for v in (dg_uM, dg_nM)],
                                     Kd_ratio=round(ratio), deltaG_difference_kcal_per_mol=delta,
                                     deltaG_difference_order='1 nM minus 1 μM',
                                     deltaG_difference_display=round(delta, 4), plot_domain_kcal_per_mol=domain),
                 docking_error_band=dict(half_width_kcal_per_mol=errors, center_kd_M=kd_uM,
                                         center_kcal_per_mol=dg_uM, is_confidence_interval=False,
                                         interpretation='independent scoring errors on both candidates can reverse their ranking'),
                 receptor=dict(apo_rigid_false_negative='occluding side chain',
                               holo='side-chain rearrangement via induced fit'),
                 scoring_limits=['conformational entropy', 'desolvation', 'bridging water',
                                 'metal coordination polarization', 'cross-target score baseline']))
    return s.save()


def screening_enrichment():
    s = SVG('08-04-virtual-screening-ef1-and-pains.svg', '虚拟筛选既要富集早期活性，也要逐步排查假阳性',
            '用已知活性和诱饵评估排名；标记潜在化学干扰，并排查无效对接构象。', 951)
    pair(s, 688, ('前 1% 的早期富集', '教学库 10,000 个分子，其中 50 个已知活性，随机命中率 0.5%'),
         ('从 PAINS 预警到 MD 验证', '漏斗形状表示流程，宽度表示步骤次序'))

    total, actives, selected, hits = 10000, 50, 100, 20
    top_pct = 100*selected/total
    recovery_pct = 100*hits/actives
    baseline_rate, top_rate = actives/total, hits/selected
    ef = top_rate/baseline_rate
    x, y = axes(s, 146, 326, 552, 316, (0, 25, 50, 75, 100), (0, 25, 50, 75, 100), 100, 100,
                '按打分入选的分子比例（%）', '累计回收的已知活性比例（%）')
    key(s, 87, 267, '随机期望 · EF = 1.0×', MUTED, '8 6')
    key(s, 385, 267, '端点连线 · 排序示意', TEAL, '3 5')
    s.line(x(0), y(0), x(100), y(100), MUTED, 2.7, dash='8 6')
    points = ((0, 0), (top_pct, recovery_pct), (100, 100))
    s.poly([(x(px), y(py)) for px, py in points], TEAL, 3.4, stroke_dasharray='3 5')
    leader_x = x(5)
    s.poly([(x(top_pct), y(recovery_pct)), (leader_x, y(recovery_pct)-32), (leader_x, 407)], TEAL, 1.5)
    s.circle(x(top_pct), y(recovery_pct), 7, TEAL, '#FFFFFF', 1.5)
    s.text(leader_x+14, 368, f'前 {top_pct:.0f}%（{selected} 个）', 19, TEAL, weight=700)
    s.text(leader_x+14, 399, f'命中 {hits} / {actives} 个活性（回收 {recovery_pct:.0f}%）', 18, TEAL)

    s.rect(85, 727, 668, 97, MINT, r=12)
    s.text(107, 769, f'EF₁% = ({hits}/{selected}) / ({actives}/{total:,}) = {ef:.1f}×', 27, TEAL, weight=700)
    s.text(107, 802, f'前 100 名的命中率为 {top_rate:.0%}，随机期望命中 {selected*baseline_rate:.1f} 个。', 18, INK)

    funnel = (
        (665, SAND, GOLD_INK, 'RDKit PAINS 预警',
         ('记录 FilterCatalog 命中，安排反筛（counterscreen）。', '命中仅提示潜在干扰，不自动剔除。')),
        (600, SKY, BLUE, 'Smina / DiffDock 构象采样',
         ('生成候选结合姿态并排序。',)),
        (535, ROSE, TE_INK, 'PoseBusters 物理质检',
         ('检查键几何、手性、环平面及原子碰撞。',)),
        (470, MINT, TEAL, 'MD 验证',
         ('对通过质检的候选评估结合姿态稳定性。',)),
    )
    for i, (width, fill, color, title, lines) in enumerate(funnel):
        top = 267+i*136
        s.rect(1182-width/2, top, width, 104, fill, r=11)
        center(s, 1182, top+34, title, 23, color, 700)
        for j, line in enumerate(lines):
            center(s, 1182, top+63+25*j, line, 18, INK)
        if i < len(funnel)-1:
            s.line(1182, top+110, 1182, top+129, MUTED, 1.6, arrow=True)
    s.text(852, 810, '通过计算筛选的化合物仍需实验验证活性。', 18, MUTED)
    s.foot('富集图仅给出算例约束的坐标。随机期望为对角线，排序虚线连接已知点，中间排名的活性分布未给定。')
    s.model(dict(example_type='enrichment worked example and workflow schematic',
                 ranking=dict(library_size=total, known_actives=actives, decoys=total-actives,
                              top_fraction=selected/total, top_count=selected, top_actives=hits,
                              background_hit_rate=baseline_rate, top_hit_rate=top_rate,
                              top_active_recall=hits/actives, random_expected_actives=selected*baseline_rate,
                              ef_1_percent=ef, random_ef=1.0, plot_known_points_percent=points,
                              between_points='schematic straight guides, no rank data'),
                 workflow=dict(stages=[title for _, _, _, title, _ in funnel], funnel_width_is_count=False,
                               pains=dict(tool='RDKit FilterCatalog',
                                          hit_policy='alert and log the hit; run and record counterscreen results',
                                          automatic_exclusion=False,
                                          motif_examples=['quinones', 'rhodanines', 'catechols', 'Michael acceptors']),
                               extra_rank_metrics=['BEDROC', 'early AUC'],
                               posebusters_reference=POSEBUSTERS_SOURCE,
                               pains_reference='10.1021/jm901137j')))
    return s.save()


FIGURES = (esm_llr, orphan_folding, foldseek_encoding, docking_comparison,
           docking_thermodynamics, screening_enrichment)


def audit(paths, report):
    from geometry import audit_svg

    previews = Path(tempfile.mkdtemp(prefix='struct-g34-preview-'))
    results = [audit_svg(path, ET.parse(path).getroot(), preview_dir=previews) for path in paths]
    issue_keys = ('text_collisions', 'text_graphic_collisions', 'outside_canvas', 'graphics_outside_canvas')
    passed = True
    for row in results:
        counts = {key: len(row[key]) for key in issue_keys}
        passed = passed and row['xml_valid'] and not any(counts.values())
        print(f"{row['file']} xml_valid={row['xml_valid']} "
              + ' '.join(f'{key}={count}' for key, count in counts.items()))
    report.write_text(json.dumps(dict(render_engine='librsvg / Pango', preview_dir=str(previews), figures=results),
                                 ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    print(f'Audit report: {report}\nPNG previews: {previews}')
    return passed


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--audit', type=Path, help='render six PNG previews and write a JSON geometry report')
    args = parser.parse_args()
    paths = [figure() for figure in FIGURES]
    if args.audit:
        return 0 if audit(paths, args.audit) else 1
    for path in paths:
        print(path.name)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
