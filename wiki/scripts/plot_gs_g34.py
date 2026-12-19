#!/usr/bin/env python3
"""Build the six genomic selection SVGs for Wiki chapters 03 and 04.

Run /usr/bin/python3 scripts/plot_gs_g34.py. Use --audit REPORT for the
shared librsvg/Pango audit, with preview PNGs written to a temporary directory.
"""
from argparse import ArgumentParser
from fractions import Fraction
import json
import math
from pathlib import Path
import tempfile
import xml.etree.ElementTree as ET

from plot_popgen_figures import C, ROOT, SVG as PopgenSVG, axes

OUT = ROOT / '05-基因组预测与数量遗传/assets'
TEAL, BLUE, CORAL, GOLD = (C[key] for key in ('teal', 'blue', 'coral', 'gold'))
INK, MUTED, GRID = (C[key] for key in ('ink', 'muted', 'grid'))
MINT, SKY, ROSE, SAND = '#E8F3F0', '#EBF1F7', '#F7ECE8', '#F6F0E3'
PANEL_Y, PANEL_H, HEIGHT = 158, 740, 1000


class SVG(PopgenSVG):
    def save(self):
        ET.indent(self.root, space='  ')
        path = OUT / self.name
        ET.ElementTree(self.root).write(path, encoding='utf-8', xml_declaration=True)
        return path


def panels(s, left, right):
    for x, letter, (title, subtitle) in [(48, 'A', left), (812, 'B', right)]:
        s.panel(x, PANEL_Y, 740, PANEL_H, letter, title, subtitle)


def label(s, x, y, text, size=20, color=INK, weight=400):
    s.text(x, y, text, size, color, 'middle', weight)


def box(s, x, y, w, h, fill, title, note, color=INK):
    s.rect(x, y, w, h, fill, r=12)
    s.text(x+19, y+32, title, 22, color, weight=700)
    s.text(x+19, y+62, note, 17, MUTED)


def legend_line(s, x, y, name, color, dash=None):
    s.line(x, y-6, x+29, y-6, color, 3, dash=dash)
    s.text(x+39, y, name, 18, color, weight=600)


def dot(s, x, y, color, size=6):
    s.circle(x, y, size, color, 'white', 1.5)


def heterozygosity(p):
    return 2*p*(1-p)


def vanraden():
    s = SVG('05-03-vanraden-method1-vs-method2.svg',
            'VanRaden GRM｜位点缩放与低频分型噪点',
            'Method 1 共享总期望杂合度；Method 2 按各 SNP 自身的期望杂合度缩放', HEIGHT)
    panels(s, ('同一个 SNP 的权重如何随频率变化', 'Method 1 的 s 固定为第 2 节算例的 0.875'),
           ('一次纯合误判对 Gᵢᵢ 的冲击', '模拟把同一个体的剂量从 0 错读为 2；其余 SNP 保持不变'))
    frequencies = [Fraction(i, 100) for i in range(1, 51)]
    scale = Fraction(7, 8)
    weights = [1/heterozygosity(p) for p in frequencies]
    ratio = weights[0]/weights[-1]
    x, y = axes(s, 142, 350, 567, 307, (.01, .1, .2, .3, .4, .5), (0, 10, 20, 30, 40, 50),
                .51, 55, '效应等位基因频率 p', '每个 SNP 的缩放系数', xmin=0)
    legend_line(s, 89, 282, 'Method 1   1/s', TEAL, '7 5')
    legend_line(s, 351, 282, 'Method 2   1/[2p(1−p)]', CORAL)
    s.line(x(.01), y(float(1/scale)), x(.50), y(float(1/scale)), TEAL, 2.5, dash='7 5')
    curve = [Fraction(i, 1000) for i in range(10, 501)]
    s.poly([(x(float(p)), y(float(1/heterozygosity(p)))) for p in curve], CORAL, 3.5)
    for index in (0, -1):
        dot(s, x(float(frequencies[index])), y(float(weights[index])), CORAL)
    box(s, 86, 757, 664, 105, ROSE, f'p = 0.01 的 Method 2 权重是常见位点的 {float(ratio):.1f}×',
        '期望杂合度从 p = 0.50 时的 0.50 降至 p = 0.01 时的 0.0198', CORAL)

    errors = []
    for p in (Fraction(45, 100), Fraction(2, 100)):
        before, after = -2*p, 2-2*p
        change = (after**2-before**2)/heterozygosity(p)
        errors.append(dict(p=float(p), heterozygosity=float(heterozygosity(p)),
                           z_correct=float(before), z_wrong=float(after),
                           delta_m_times_Gii=float(change), delta_exact=str(change)))
    xb, yb = axes(s, 940, 350, 540, 307, (), (0, 25, 50, 75, 100), 2.6, 112,
                  '发生误判的位点', 'm × ΔGᵢᵢ（Method 2）', xmin=.4)
    for i, (error, color, name) in enumerate(zip(errors, (BLUE, CORAL), ('常见位点', '稀有位点')), 1):
        value = error['delta_m_times_Gii']
        s.rect(xb(i)-54, yb(value), 108, yb(0)-yb(value), color, r=2)
        label(s, xb(i), yb(value)-14, f'{value:.2f}', 22, color, 700)
        label(s, xb(i), 687, f'{name}  p = {error["p"]:.2f}', 18, color, 700)
    box(s, 850, 757, 664, 105, MINT, '常规动植物 GS 优先使用 Method 1',
        '相同剂量误判经稀有位点的低杂合度分母放大，显著推高对角贡献。', TEAL)
    s.foot('左图的 Method 2 系数尚需全局除以 m；右图比较同一 m 下的单个位点贡献，柱高为 m × ΔGᵢᵢ。')
    s.model(dict(frequency_range=[.01, .50], curve_frequency_step=.001,
                 frequencies=list(map(float, frequencies)),
                 method1=dict(s=float(scale), weight=float(1/scale), exact_weight=str(1/scale)),
                 method2=dict(weight_formula='1/[2p(1-p)]', global_divisor='m',
                              weights=list(map(float, weights)), p_0_01_heterozygosity=.0198,
                              p_0_50_heterozygosity=.50, rare_to_common_ratio=float(ratio),
                              rare_to_common_ratio_exact=str(ratio),
                              rare_to_common_ratio_display=25.3),
                 homozygote_error=dict(schematic=True, true_dosage=0, called_dosage=2,
                                       comparisons=errors)))
    return s.save()


def equivalence():
    s = SVG('05-03-gblup-rrblup-equivalence.svg',
            'GBLUP ≡ RR-BLUP｜同一育种值，两种求解空间',
            '对齐中心化、固定效应与惩罚参数；按个体数 n 和标记数 m 选择求解维度', HEIGHT)
    panels(s, ('两个个体 × 两个标记｜精确手算', '同一份剂量矩阵 M、基准频率 p 与观测表型 y'),
           ('维度交叉｜立方求解代价', '稠密直接求解示意；以 GBLUP 的 n³ 为相对代价基准'))
    dosage = ((0, 0), (2, 1))
    p = (Fraction(1, 2), Fraction(1, 4))
    z = [[dose-2*freq for dose, freq in zip(row, p)] for row in dosage]
    s_total = sum(map(heterozygosity, p))
    g11 = sum(value**2 for value in z[0])/s_total
    # y=(-1,1) is an eigenvector with eigenvalue 2*G11. Z has rank 1,
    # so the marker-side right-hand side lies in its sole nonzero eigenspace.
    sol = 2*g11/(2*g11+1)
    effects = [2*value/(2*sum(v**2 for v in z[1])+s_total) for value in z[1]]
    rr_sol = [sum(value*effect for value, effect in zip(row, effects)) for row in z]
    assert rr_sol == [-sol, sol]

    s.rect(86, 266, 664, 132, SKY, r=12)
    s.text(106, 302, 'M₁ = (0, 0)；M₂ = (2, 1)；p = (0.50, 0.25)', 21, BLUE, weight=700)
    s.text(106, 340, 'Z₁ = (−1, −0.5)；Z₂ = (+1, +0.5)', 21)
    s.text(106, 376, 'y = (−1, +1)ᵀ；b = 0；s = 0.50 + 0.375 = 0.875', 20)
    for yy, title, fill, color, equation, result in [
        (423, 'GBLUP｜个体空间', MINT, TEAL, 'G = [[10/7, −10/7], [−10/7, 10/7]]；λ_G = 1',
         'û = G(G + I)⁻¹y'),
        (577, 'RR-BLUP｜标记空间', SAND, GOLD, 'λₐ = sλ_G = 0.875；â = (16/27, 8/27)ᵀ',
         '(ZᵀZ + 0.875I)â = Zᵀy；回代 û = Zâ'),
    ]:
        s.rect(86, yy, 664, 124, fill, r=12)
        s.text(106, yy+34, title, 22, color, weight=700)
        s.text(106, yy+68, equation, 21)
        s.text(106, yy+101, result, 19, MUTED)
    s.line(418, 402, 418, 419, MUTED, 1.8, arrow=True)
    s.path('M 418 407 H 70 V 606 H 82', MUTED, 1.8, marker_end='url(#arrow)')
    s.path('M 754 453 H 766 V 757 H 754', MUTED, 1.8, marker_end='url(#arrow)')
    s.line(418, 705, 418, 725, MUTED, 1.8, arrow=True)
    s.rect(86, 732, 664, 132, MINT, r=12)
    label(s, 418, 769, '两条路径给出完全相同的育种值', 20, TEAL, 700)
    label(s, 418, 808, 'û = (−20/27, +20/27)ᵀ', 28, INK, 700)
    label(s, 418, 841, f'±20/27 ≈ ±{float(sol):.6f}', 21, TEAL, 700)

    x, y = axes(s, 923, 353, 567, 306, (-2, -1, 0, 1, 2), (-6, -3, 0, 3, 6),
                2.6, 8, 'log₁₀(m/n)', 'log₁₀(求解代价 / n³)', xmin=-2.25, ymin=-7)
    legend_line(s, 860, 282, 'GBLUP   O(n³)', TEAL)
    legend_line(s, 1132, 282, 'RR-BLUP   O(m³)', BLUE, '8 5')
    s.line(x(0), y(-7), x(0), y(8), MUTED, 1.4, dash='3 5')
    s.line(x(-2.25), y(0), x(2.6), y(0), TEAL, 3)
    s.line(x(-2.25), y(-6.75), x(2.6), y(7.8), BLUE, 3, dash='8 5')
    dot(s, x(0), y(0), INK)
    cases = [
        dict(n=100000, m=3000, solve='RR-BLUP'),
        dict(n=2000, m=500000, solve='GBLUP'),
    ]
    for case, col in zip(cases, (BLUE, TEAL)):
        q = math.log10(case['m']/case['n'])
        dot(s, x(q), y(min(0, 3*q)), col, 7)
    box(s, 850, 757, 325, 105, SKY, 'n ≫ m  →  RR-BLUP', '100K 个体 × 3K 液相低密标记', BLUE)
    box(s, 1189, 757, 325, 105, MINT, 'm ≫ n  →  GBLUP', '2K 个体 × 500K 测序 SNP', TEAL)
    s.foot('左图两路共用 Z 与截距；右图交点 m = n，仅比较稠密求解主项，构矩阵成本、内存与软件实现另计。')
    s.model(dict(M=dosage, p=list(map(float, p)), Z=[list(map(float, row)) for row in z],
                 s=float(s_total), s_exact=str(s_total), heterozygosity_terms=list(map(float, map(heterozygosity, p))),
                 y=[-1, 1], b=0, G=[[float(g11), -float(g11)], [-float(g11), float(g11)]],
                 G_exact=[[str(g11), str(-g11)], [str(-g11), str(g11)]], lambda_G=1, lambda_a=float(s_total),
                 a_hat=list(map(float, effects)), a_hat_exact=list(map(str, effects)),
                 u_hat_GBLUP=[-float(sol), float(sol)], u_hat_RR_BLUP=list(map(float, rr_sol)),
                 u_hat_exact=list(map(str, rr_sol)), u_hat_display=[-.740741, .740741],
                 complexity=dict(n_exponent=3, m_exponent=3, crossing_m_over_n=1, examples=cases)))
    return s.save()


def centering_and_bend():
    s = SVG('05-03-grm-centering-and-bend.svg',
            'GRM 调校｜保留统一训练基准，修复零特征值',
            '预测先统一频率与位点掩码；求逆前检查 G 的秩与正定性', HEIGHT)
    panels(s, ('候选集移到哪个零点？', '高强度选择后，训练频率 p_train = 0.30，候选 p_cand = 0.45'),
           ('精确零特征值与混合调校', '低端谱教学示意；用 A₂₂ = I 展示同一组特征值的变化'))
    p_train, p_cand = Fraction(3, 10), Fraction(45, 100)
    offset = 2*(p_cand-p_train)
    for left, title, fill, color, cand_center in [
        (86, '各用自身频率', ROSE, CORAL, 2*p_cand),
        (425, '统一使用训练频率', MINT, TEAL, 2*p_train),
    ]:
        s.rect(left, 273, 325, 388, fill, r=12)
        label(s, left+162, 311, title, 22, color, 700)
        label(s, left+162, 354, '原始剂量均值 2p', 18, MUTED)
        s.line(left+41, 403, left+284, 403, MUTED, 1.7, arrow=True)
        for dx, name, value, col in [(115, '训练', 2*p_train, BLUE), (217, '候选', 2*p_cand, color)]:
            dot(s, left+dx, 403, col, 7)
            label(s, left+dx, 438, f'{name} {float(value):.2f}', 17, col, 700)
        s.line(left+162, 454, left+162, 482, MUTED, 1.7, arrow=True)
        label(s, left+162, 518, '中心化后 Z 的群体均值', 18, MUTED)
        s.line(left+41, 561, left+284, 561, MUTED, 1.7, arrow=True)
        zero_x = left+115
        shift = 2*p_cand-cand_center
        dot(s, zero_x, 561, BLUE, 9)
        pos = zero_x+float(shift/offset)*102
        s.rect(pos-4, 557, 8, 8, color, r=0)
        label(s, zero_x, 597, '0.00', 18, BLUE, 700)
        if shift:
            label(s, pos, 597, f'+{float(shift):.2f}', 18, color, 700)
        label(s, left+162, 635, '候选均值随之归零' if shift == 0 else '保留候选均值相对偏移', 17, color)
    box(s, 86, 693, 664, 83, ROSE, '独立中心化把候选的 Z 整体平移 −0.30',
        '候选原点变化会扭曲个体与训练集的交叉关系 G*,t。', CORAL)
    box(s, 86, 791, 664, 83, MINT, '把训练 p_train 与多态掩码 keep 原样用于候选',
        '训练和候选以同一等位基因频率为基准。', TEAL)

    raw = [Fraction(v, 1000) for v in (0, 0, 4, 12, 28, 60)]
    beta = Fraction(5, 100)
    bent = [(1-beta)*value+beta for value in raw]
    legend_line(s, 850, 282, '原始 G', CORAL, '7 5')
    legend_line(s, 1051, 282, 'G* = 0.95G + 0.05A₂₂', TEAL)
    x, y = axes(s, 926, 343, 554, 284, (1, 2, 3, 4, 5, 6), (0, .025, .05, .075, .1),
                6.35, .119, '由小到大的特征值序号（谱的低端）', '特征值 λ', xmin=.65, ymin=-.006)
    for values, color, dash in [(raw, CORAL, '7 5'), (bent, TEAL, None)]:
        coords = [(x(i), y(float(value))) for i, value in enumerate(values, 1)]
        s.poly(coords, color, 3, stroke_dasharray=dash)
        for xx, yy in coords:
            dot(s, xx, yy, color)
    s.text(973, 575, 'λ_min = 0', 18, CORAL, weight=700)
    s.text(1086, 384, '全部 λ > 0', 19, TEAL, weight=700)
    box(s, 850, 709, 664, 74, SKY, '列中心化给出 G1 = 0；浮点可出现近零负毛刺',
        '精确 G 为半正定；A₂₂ 正定时，混合后的 G* 可安全求逆。', BLUE)
    box(s, 850, 798, 664, 76, SAND, '无系谱可用 G + εI',
        '正文常用范围：混合 β = 0.01–0.05；对角微扰 ε = 10⁻⁴–10⁻²。', GOLD)
    s.foot('rrBLUP::A.mat 需要 −1 / 0 / 1 编码（M − 1）；默认按所传矩阵估计频率，预测时须保留训练基准。')
    s.model(dict(centering=dict(p_train=float(p_train), p_cand=float(p_cand),
                                training_mean_dosage=float(2*p_train), candidate_mean_dosage=float(2*p_cand),
                                independent_candidate_shift=-float(offset), independent_candidate_Z_mean=0,
                                shared_candidate_Z_mean=float(offset), mask_source='training'),
                 spectrum=dict(schematic=True, raw=list(map(float, raw)), exact_lambda_min=0,
                               possible_negative_floating_point_artifacts=True, A22='I', beta=float(beta),
                               weight_G=float(1-beta), bent=list(map(float, bent)),
                               bent_lambda_min=float(min(bent)), beta_range=[.01, .05], epsilon_range=[1e-4, 1e-2]),
                 rrBLUP_A_mat_dosage=[-1, 0, 1], input_dosage=[0, 1, 2], dosage_offset=-1))
    return s.save()


def preselection():
    s = SVG('05-04-preselection-bias-twostep-vs-ss.svg',
            '基因组预筛选｜两步去回归与单步联合评估',
            '只有表型靠前的个体获得基因型时，需保留筛选阶段用到的记录', HEIGHT)
    panels(s, ('只看已分型同胞会丢掉什么？', '教学示意：一个家系按表型排序，Top 30% 公畜送测'),
           ('两步法分段传递，ssGBLUP 联合求解', '同一群体的表型、系谱与基因型可进入一次混合模型求解'))
    family_size, selected = 10, 3
    first, spacing = 128, 64
    s.rect(234, 270, 368, 61, SKY, r=12)
    label(s, 418, 309, '同一家系的全部表型与系谱', 21, BLUE, 700)
    s.line(418, 337, 418, 368, MUTED, 1.7, arrow=True)
    s.line(first, 408, first+(family_size-1)*spacing, 408, GRID, 3)
    for i in range(family_size):
        xx = first+i*spacing
        if i < selected:
            s.rect(xx-10, 398, 20, 20, TEAL, 'white', r=3, stroke_width=1.4)
        else:
            dot(s, xx, 408, CORAL, 9)
        label(s, xx, 449, i+1, 18, MUTED)
    s.text(103, 480, '表型由高到低排序 →', 17, MUTED)
    s.path('M 107 491 V 513 H 278 V 491', TEAL, 2)
    s.path('M 292 491 V 513 H 725 V 491', CORAL, 2)
    box(s, 86, 538, 226, 98, MINT, '送测 3 / 10', '保留高表型个体', TEAL)
    box(s, 327, 538, 423, 98, ROSE, '未送测同胞 7 / 10', '纯 GBLUP 看不到淘汰同胞的表型与系谱', CORAL)
    s.line(199, 644, 199, 682, MUTED, 1.7, arrow=True)
    s.rect(86, 692, 664, 172, ROSE, r=12)
    s.text(106, 730, '仅用已测序样本 → Pre-selection Bias', 22, CORAL, weight=700)
    s.text(106, 773, '筛选截去低表型尾部，估计的育种值均值可能偏高。', 19)
    s.text(106, 813, '入选者无法代表家系的完整变异，选择方差可能误估。', 19, MUTED)

    s.text(850, 279, '传统两步法', 22, CORAL, weight=700)
    for x, title, note, fill in [
        (850, 'PBLUP', '历史表型 + 系谱', SKY),
        (1082, 'DRP 去回归', 'EBV 转伪表型', SAND),
        (1314, 'GBLUP', '使用已测序个体', ROSE),
    ]:
        box(s, x, 304, 200, 83, fill, title, note)
    for x in (1053, 1285):
        s.line(x, 344, x+25, 344, MUTED, 1.7, arrow=True)
    s.line(1414, 417, 1199, 417, CORAL, 2, dash='7 5')
    s.line(1163, 417, 951, 417, CORAL, 2, dash='7 5', arrow=True)
    s.line(1174, 411, 1188, 423, CORAL, 2)
    s.line(1174, 423, 1188, 411, CORAL, 2)
    s.text(850, 458, 'DRP 权重近似，环境效应和多性状信息可能丢失；基因组结果无法回流。', 17, MUTED)
    s.line(850, 483, 1514, 483, GRID)
    s.text(850, 525, 'ssGBLUP｜表型、系谱与基因型联合评估', 22, TEAL, weight=700)
    for x, title, note, fill, color in [
        (850, '全体表型 y', '包括未分型同胞', SKY, BLUE),
        (1082, '全体系谱 A', '分型与未分型个体', SKY, BLUE),
        (1314, '分型关系 G', '实测基因型', MINT, TEAL),
    ]:
        box(s, x, 545, 200, 78, fill, title, note, color)
    for x, end in [(950, 1041), (1182, 1182), (1414, 1323)]:
        s.line(x, 629, end, 664, MUTED, 1.7, arrow=True)
    s.rect(923, 676, 518, 85, MINT, r=12)
    label(s, 1182, 713, '联合矩阵 H⁻¹ 进入同一套 MME', 22, TEAL, 700)
    label(s, 1182, 743, '分型与未分型亲属共享信息', 18, MUTED)
    s.line(1182, 766, 1182, 795, MUTED, 1.7, arrow=True)
    label(s, 1182, 832, '同步获得全群 EBV，缓解预筛选偏倚', 22, TEAL, 700)
    s.foot('Top 30% 是机制示意；单步法对预筛选偏倚的校正依赖纳入选择所依据的表型、系谱等信息。')
    s.model(dict(schematic=True, family_size=family_size, selected=selected, ungenotyped=family_size-selected,
                 selection_fraction=selected/family_size, ranked_individuals=list(range(1, family_size+1)),
                 genotyped_ranks=list(range(1, selected+1)), ranking='phenotype_descending',
                 two_step=dict(stages=['PBLUP', 'DRP', 'GBLUP'], approximate_drp_weights=True,
                               genomic_feedback=False),
                 single_step=dict(method='ssGBLUP', inputs=['phenotypes', 'pedigree', 'genotypes'],
                                  inverse_relationship='H^-1', joint_evaluation=True,
                                  retains_available_selection_records=True)))
    return s.save()


def inverse_cells(s, x, y, matrix, offdiag_fill, offdiag_stroke):
    for i, row in enumerate(matrix):
        for j, item in enumerate(row):
            focus = i != j
            left, top = x+103*j, y+80*i
            s.rect(left, top, 99, 76, offdiag_fill if focus else SKY,
                   offdiag_stroke if focus else None, r=5, stroke_width=2)
            label(s, left+49.5, top+48, item, 26, INK, 700)


def heat_color(value, limit):
    # Tint a common white-to-teal scale so dark native labels retain contrast.
    strength = .34*float(value/limit)
    teal = tuple(int(TEAL[i:i+2], 16) for i in (1, 3, 5))
    return '#' + ''.join(f'{round(255+strength*(channel-255)):02x}' for channel in teal)


def relationship_heatmap(s, x, y, values, labels, limit):
    cell = 58
    for i in range(4):
        label(s, x+i*cell+cell/2, y-12, i+1, 17, MUTED)
        label(s, x-16, y+i*cell+cell/2+6, i+1, 17, MUTED)
    for i, row in enumerate(values):
        for j, value in enumerate(row):
            xx, yy = x+j*cell, y+i*cell
            s.rect(xx, yy, cell-1, cell-1, heat_color(value, limit), r=0)
            label(s, xx+(cell-1)/2, yy+35, labels[i][j], 16, INK, 600)
    for i, j, color in [(0, 0, GOLD), (0, 2, BLUE), (2, 0, BLUE), (2, 2, TEAL)]:
        s.rect(x+j*cell-.5, y+i*cell-.5, 2*cell, 2*cell, 'none', color, r=0, stroke_width=1.8)


def h_matrix():
    s = SVG('05-04-ssgblup-h-matrix-and-a22.svg',
            'ssGBLUP｜正确求逆，基因组关系跨块传递',
            '1、2 为未测序父母，3、4 为分型全同胞；H⁻¹ 只在已分型块加入基因组修正', HEIGHT)
    panels(s, ('先取子阵求逆 ≠ 先求逆再截块', '比较同一对已分型全同胞在两种运算下的 2 × 2 子块'),
           ('从 A 到 H｜全同胞共享反传父母', 'H₁₂ 指未测序父母 × 分型子代的整个交叉块'))
    half = Fraction(1, 2)
    g_sibs = Fraction(65, 100)
    a = [[1, 0, half, half], [0, 1, half, half],
         [half, half, 1, half], [half, half, half, 1]]
    a22_inv = [[1/(1-half**2), -half/(1-half**2)], [-half/(1-half**2), 1/(1-half**2)]]
    # Offspring have independent transmission residuals of variance 1/2
    # conditional on both unrelated parents, giving 2I in the full inverse.
    cut_inv = [[2, 0], [0, 2]]
    # A12 A22^-1 has constant entry 1/3. Only G's off-diagonals move.
    back_regression = half*sum(a22_inv[0])
    sib_change = g_sibs-half
    h11_change = 2*back_regression**2*sib_change
    h12 = half+back_regression*sib_change
    h = [[1+h11_change, h11_change, h12, h12],
         [h11_change, 1+h11_change, h12, h12],
         [h12, h12, 1, g_sibs], [h12, h12, g_sibs, 1]]

    box(s, 86, 270, 664, 82, SKY, '分型子代 3、4 的系谱块',
        'A₂₂ = [[1, 0.50], [0.50, 1]]', BLUE)
    for x, title, note, matrix, fill, stroke in [
        (86, 'A₂₂⁻¹', '取系谱子阵 A₂₂ 再求逆', [['4/3', '−2/3'], ['−2/3', '4/3']], ROSE, CORAL),
        (425, '(A⁻¹)₂₂', '从全系谱逆矩阵截取右下角', [[2, 0], [0, 2]], SAND, GOLD),
    ]:
        s.rect(x+6, 378, 313, 312, '#F4F7F8', r=12)
        label(s, x+162, 416, title, 26, INK, 700)
        label(s, x+162, 448, note, 17, MUTED)
        inverse_cells(s, x+61, 472, matrix, fill, stroke)
        label(s, x+162, 662, '非对角 ≈ −0.667' if x == 86 else '非对角 = 0', 20, stroke, 700)
    label(s, 418, 563, '≠', 24, CORAL, 700)
    box(s, 86, 731, 664, 126, MINT, 'H⁻¹ = A⁻¹ + diag(0, G⁻¹ − A₂₂⁻¹)',
        '增量只加在已分型个体 3、4 的逆矩阵子块。', TEAL)

    label(s, 1015, 288, 'A  系谱期望', 22, BLUE, 700)
    label(s, 1358, 288, 'H  联合关系', 22, TEAL, 700)
    a_labels = [[f'{float(v):.2f}' if v else '0' for v in row] for row in a]
    h_labels = [[f'{float(v):.4f}' if i < 2 and j < 2 else f'{float(v):.2f}'
                 for j, v in enumerate(row)] for i, row in enumerate(h)]
    max_value = h[0][0]
    relationship_heatmap(s, 899, 342, a, a_labels, max_value)
    relationship_heatmap(s, 1242, 342, h, h_labels, max_value)
    s.line(1146, 457, 1204, 457, MUTED, 1.8, arrow=True)
    for i, (value, mark) in enumerate([(0, '0'), (half, '0.50'), (max_value, '1.0333')]):
        xx = 1025+94*i
        s.rect(xx, 601, 22, 15, heat_color(value, max_value), GRID, r=1)
        s.text(xx+29, 615, mark, 16, MUTED)
    s.text(850, 664, '后代块  G₃₄ = 0.65  ｜  相对于系谱 0.50 增加 +0.15', 20, TEAL, weight=700)
    s.text(850, 705, '交叉块  H₁₂ 每项从 0.50 增至 0.55', 20, BLUE, weight=700)
    s.text(850, 746, '父母块  H₁₁ 的对角增至 1.0333，非对角增至 0.0333', 20, GOLD, weight=700)
    box(s, 850, 773, 664, 84, MINT, '差量通过条件回归 A₁₂A₂₂⁻¹ 跨块传递',
        '本例分型后代的 G 对角保持 1.00；上方两幅热图共用色阶。', TEAL)
    s.foot('矩阵按个体 1、2、3、4 排列；G₃₄ 指个体 3 与 4 的关系，H₁₁ 与 H₁₂ 为分块。热图按正文精度取值。')
    s.model(dict(untyped_parents=[1, 2], genotyped_full_siblings=[3, 4], individual_order=[1, 2, 3, 4],
                 A=[list(map(float, row)) for row in a], A22=[[1, .5], [.5, 1]],
                 A22_inverse=[[float(v) for v in row] for row in a22_inv],
                 A22_inverse_exact=[list(map(str, row)) for row in a22_inv],
                 A_inverse_block_22=cut_inv, off_diagonal_display=[-.667, 0],
                 G=[[1, float(g_sibs)], [float(g_sibs), 1]], G34=float(g_sibs), G34_increase=float(sib_change),
                 A12_times_A22_inverse_exact=[['1/3', '1/3'], ['1/3', '1/3']],
                 H=[list(map(float, row)) for row in h], H_exact=[list(map(str, row)) for row in h],
                 A12=[[.5, .5], [.5, .5]], H12=[[.55, .55], [.55, .55]],
                 A11=[[1, 0], [0, 1]], H11=[[1.0333, .0333], [.0333, 1.0333]],
                 inverse_update='H^-1 = A^-1 + blockdiag(0, G^-1 - A22^-1)'))
    return s.save()


def tuning_and_apy():
    s = SVG('05-04-g-a22-tuning-and-apy.svg',
            'ssGBLUP 调校｜对齐基准与 APY 核心子集',
            '先把 G 与 A₂₂ 调到可比尺度；分型规模很大时用核心子集近似基因组逆矩阵', HEIGHT)
    panels(s, ('G 与 A₂₂｜从均值对齐到逆矩阵加权', '2026 年第 15 代分型群示例；系谱基准追溯到 1990 年'),
           ('APY｜条件回归形成稀疏逆矩阵', '保留 Core 的稠密连接；Non-core 之间仅保留对角'))
    s.rect(86, 264, 664, 167, SKY, r=12)
    s.text(106, 300, '调校前的平均关系', 22, BLUE, weight=700)
    for xx, head in [(466, '平均对角'), (632, '平均非对角')]:
        label(s, xx, 334, head, 17, MUTED)
    for yy, name, diag, offdiag, color in [
        (370, 'A₂₂ 系谱基准', '1.08', '0.16', BLUE),
        (407, 'G 当代自身中心', '1.00', '≈ 0.00（微负）', TEAL),
    ]:
        s.text(106, yy, name, 20, color, weight=700)
        label(s, 466, yy, diag, 21, color, 700)
        label(s, 632, yy, offdiag, 21, color, 700)
    for yy, fill, title, note, color in [
        (459, SAND, '线性对齐  Gₐ = a + bG（如 HIBLUP 先对齐）', '匹配对角均值与全阵/非对角均值（BLUPF90 用 tunedG 2/4）。', GOLD),
        (559, MINT, '混合保正定  0.95G + 0.05A₂₂', 'BLUPF90 AlphaBeta 先混后调；HIBLUP --alpha 0.05 先调后混。', TEAL),
        (659, SKY, 'TauOmega  τG_w⁻¹ − ωA₂₂⁻¹', '将加权差量放入 H⁻¹ 的分型块（基线 τ = ω = 1.0）。', BLUE),
    ]:
        s.line(418, yy-24, 418, yy-5, MUTED, 1.7, arrow=True)
        box(s, 86, yy, 664, 76, fill, title, note, color)
    box(s, 86, 762, 664, 101, ROSE, '系谱完整时 τ = ω = 1.0',
        '断代或错记引起膨胀时，经独立验证支持后可评估 ω = 0.7–0.9。', CORAL)

    matrix_x, matrix_y, cell, count, core = 898, 352, 26, 12, 4
    label(s, 1054, 286, 'G₂₂⁻¹ 的 APY 结构', 22, TEAL, 700)
    label(s, matrix_x+core*cell/2, 329, 'Core', 17, BLUE, 700)
    label(s, matrix_x+(core+count)*cell/2, 329, 'Non-core', 17, TEAL, 700)
    blocks = ((0, 0, core, core, SKY, BLUE),
              (core, 0, count-core, core, MINT, TEAL),
              (0, core, core, count-core, MINT, TEAL),
              (core, core, count-core, count-core, '#F4F7F8', GRID))
    for i, j, w, h, fill, stroke in blocks:
        s.rect(matrix_x+i*cell, matrix_y+j*cell, w*cell, h*cell, fill, stroke, r=0)
    for i in range(count):
        for j in range(count):
            xx, yy = matrix_x+(j+.5)*cell, matrix_y+(i+.5)*cell
            if i < core or j < core:
                dot(s, xx, yy, BLUE if i < core and j < core else TEAL, 4)
            elif i == j:
                s.rect(xx-5, yy-5, 10, 10, GOLD, r=2)
    for yy, color, heading, note, further in [
        (376, BLUE, 'Core｜核心群', '10,000–15,000 头代表性', '经产种畜或祖先；匹配 Mₑ'),
        (474, TEAL, 'Non-core｜年轻个体', '向 Core 做条件回归', '保留两侧交叉块'),
        (572, GOLD, 'Non-core 条件残差', '块内只保留对角', '非对角元素全部置零'),
    ]:
        s.text(1247, yy, heading, 19, color, weight=700)
        s.text(1247, yy+31, note, 17, MUTED)
        s.text(1247, yy+57, further, 17, MUTED)
    s.text(850, 713, '累计分型超过 50,000–100,000+ 头时，稠密求逆的内存代价迅速上升。', 17, MUTED)
    box(s, 850, 752, 664, 111, MINT, '固定 Core 时，O(n₂³) → O(n₂)',
        '稠密求逆为立方；APY 的内存和求解代价随分型数线性增长。', TEAL)
    s.foot('APY 方块展示稀疏模式，面积与实际群体规模无关；线性复杂度以核心规模固定为前提。')
    s.model(dict(pedigree_base_year=1990, genotyped_year=2026, genotyped_generation=15,
                 before_tuning=dict(A22=dict(diagonal_mean=1.08, off_diagonal_mean=.16),
                                    G=dict(diagonal_mean=1.00, off_diagonal_mean=.00, off_diagonal_note='approx_slightly_negative_since_whole_matrix_mean_is_0')),
                 alignment=dict(formula='Ga = a + bG', match=['diagonal_mean', 'overall_mean'],
                                implied_a=.16, implied_b=.92,
                                blupf90_order='blend_then_tune_tunedG2_or_tunedG4',
                                hiblup_order='align_then_blend_alpha_is_A22_weight'),
                 AlphaBeta=dict(weight_Ga=.95, weight_A22=.05, blend_percent=5),
                 TauOmega=dict(formula='tau Gw^-1 - omega A22^-1', tau=1.0, omega=1.0,
                               lower_omega_example_range=[.7, .9]),
                 APY=dict(core_count_range=[10000, 15000], example_genotyped_range=[50000, 100000],
                          range_open_above=True, dimensionality_limit='Me', blocks_not_to_scale=True,
                          schematic_core=core, schematic_total=count, core_core='dense',
                          core_noncore='conditional_regression', noncore_noncore='diagonal',
                          dense_inverse_complexity='O(n2^3)', fixed_core_APY_time_and_memory='O(n2)')))
    return s.save()


FIGURES = (vanraden, equivalence, centering_and_bend, preselection, h_matrix, tuning_and_apy)


def audit(paths, report):
    from validate_popgen_figures import audit_svg

    preview_dir = Path(tempfile.mkdtemp(prefix='gs-g34-preview-'))
    keys = ('text_collisions', 'text_graphic_collisions', 'outside_canvas', 'graphics_outside_canvas')
    results = []
    for path in paths:
        root = ET.parse(path).getroot()
        json.loads(root.attrib['data-model'])
        result = audit_svg(path, root, preview_dir=preview_dir)
        results.append(result)
        counts = '  '.join(f'{key}={len(result[key])}' for key in keys)
        print(f"{path.name}  xml_valid={result['xml_valid']}  {counts}", flush=True)
    totals = {key: sum(len(result[key]) for result in results) for key in keys}
    xml_valid = sum(result['xml_valid'] for result in results)
    payload = dict(render_engine='librsvg / Pango', preview_dir=str(preview_dir),
                   xml_valid=xml_valid, figures=results, totals=totals)
    report.write_text(json.dumps(payload, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    return xml_valid == len(FIGURES) and not any(totals.values())


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--audit', type=Path, metavar='REPORT', help='render each SVG and write a geometry report')
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    paths = [plot() for plot in FIGURES]
    if args.audit:
        return 0 if audit(paths, args.audit) else 1
    for path in paths:
        print(path.relative_to(ROOT))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
