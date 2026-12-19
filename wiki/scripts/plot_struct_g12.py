#!/usr/bin/env python3
"""Build the six structure teaching figures for chapters 01–02.

Run with /usr/bin/python3 scripts/plot_struct_g12.py --audit /tmp/struct-g12.json.
"""
from argparse import ArgumentParser
import json
import math
from pathlib import Path
import tempfile
import xml.etree.ElementTree as ET

from plot_omics_g12 import C, ROOT, SVG as OmicsSVG, axes, card, center, key, pair, table

OUT = ROOT / '08-蛋白质结构预测与功能设计/assets'
TEAL, BLUE, CORAL, GOLD, PURPLE = (C[name] for name in ('teal', 'blue', 'coral', 'gold', 'purple'))
INK, MUTED, GRID = (C[name] for name in ('ink', 'muted', 'grid'))
MINT, SKY, ROSE, SAND = '#E8F3F0', '#EBF1F7', '#F7ECE8', '#F6F0E3'
WHITE = '#FFFFFF'


class SVG(OmicsSVG):
    def save(self):
        path = OUT / self.name
        ET.indent(self.root, space='  ')
        ET.ElementTree(self.root).write(path, encoding='utf-8', xml_declaration=True)
        return path


def ramachandran_and_twilight():
    s = SVG('08-01-ramachandran-and-twilight-zone.svg', '蛋白主链的允许构象与序列暮光区',
            '局部二面角受立体位阻限制；已知同折叠的蛋白质可以具有很低的序列一致性。', 980)
    pair(s, 716, ('拉氏构象图', 'φ 绕 N–Cα 旋转，ψ 绕 Cα–C 旋转'),
         ('序列一致性与结构保守性', '以已知同折叠的同源蛋白为背景，示意两类证据如何分离'))

    left, top, size = 151, 322, 382
    angle_limits = (-180, 180)
    ticks = (-180, -90, 0, 90, 180)
    s.rect(left, top, size, size, '#F6DEDA', r=0)
    x, y = axes(s, left, top, size, size, ticks, ticks, 180, 180,
                'φ（°）', 'ψ（°）', xmin=-180, ymin=-180)
    s.line(x(0), top, x(0), top + size, '#CFACA7', 1.2, dash='4 5')
    s.line(left, y(0), left + size, y(0), '#CFACA7', 1.2, dash='4 5')

    # The first point is followed by groups of three cubic Bézier points.
    regions = [
        ('beta_sheet', 'β-折叠', (-130, 135), BLUE, '#D9E7F3', 350,
         [(-163, 151), (-153, 172), (-116, 170), (-89, 154),
          (-66, 141), (-57, 115), (-68, 96), (-82, 75), (-120, 82), (-145, 99),
          (-162, 110), (-171, 136), (-163, 151)]),
        ('left_handed_alpha', '左手 α-螺旋', (60, 45), PURPLE, '#EBE4F1', 469,
         [(38, 52), (42, 69), (64, 78), (77, 60), (89, 46), (82, 30), (66, 23),
          (53, 17), (34, 33), (38, 52)]),
        ('right_handed_alpha', '右手 α-螺旋', (-57, -47), TEAL, '#D4ECE5', 582,
         [(-116, -30), (-110, -8), (-80, 0), (-59, -14), (-43, -20), (-24, -28), (-26, -54),
          (-28, -79), (-53, -88), (-72, -77), (-94, -70), (-126, -59), (-116, -30)]),
    ]
    for region, title, (phi, psi), color, fill, row, contour in regions:
        points = [f'{x(p):.2f},{y(q):.2f}' for p, q in contour]
        curves = ['C ' + ' '.join(points[i:i+3]) for i in range(1, len(points), 3)]
        s.path(f'M {points[0]} ' + ' '.join(curves) + ' Z', color, 1.9, fill)
        px, py = x(phi), y(psi)
        s.poly([(px, py), (547, py), (560, row), (573, row)], color, 1.5)
        s.circle(px, py, 6.2, color, WHITE, 1.7)
        s.text(585, row + 5, title, 19, color, weight=700)
        angles = f'({phi:+d}°, {psi:+d}°)'.replace('-', '−')
        s.text(585, row + 34, angles if region != 'left_handed_alpha' else '小型允许区', 17, MUTED)

    s.rect(585, 651, 18, 18, '#F6DEDA', '#D7A19A', r=3)
    s.text(614, 667, '位阻禁区', 18, INK)
    card(s, 82, 785, 672, 64, SKY, 'Gly 柔性较高；Pro 的 φ 约束在 −60° 附近', (), BLUE)

    twilight = (20, 35)
    left, top, width, height = 902, 326, 579, 363
    start, end = (left + width * bound / 100 for bound in twilight)
    s.rect(start, top, end - start, height, SAND, r=0)
    x, y = axes(s, left, top, width, height, (0, 20, 35, 50, 75, 100), (), 100, 1,
                '序列一致性（%）', '相对证据强度（定性示意）')
    for bound in twilight:
        s.line(x(bound), top, x(bound), top + height, GOLD, 1.2, dash='4 5')
    s.text(left - 12, top + 16, '高', 16, MUTED, 'end')
    s.text(left - 12, top + height - 5, '低', 16, MUTED, 'end')
    key(s, 903, 272, '结构相似性（同折叠示例）', TEAL)
    key(s, 1200, 272, '序列同源可判定性', BLUE, '9 6')

    identities = list(range(0, 101, 2))
    sequence = [.12 + .65 / (1 + math.exp(-(identity - 27.5) / 3.4)) for identity in identities]
    structure = [.84 + .12 * (identity / 100)**.65 for identity in identities]
    s.poly([(x(i), y(v)) for i, v in zip(identities, structure)], TEAL, 4)
    s.poly([(x(i), y(v)) for i, v in zip(identities, sequence)], BLUE, 4, stroke_dasharray='9 6')
    center(s, (start + end) / 2, 648, '暮光区', 18, INK, 700)
    card(s, 846, 785, 672, 64, MINT, '20%–35%  ·  对齐长度会影响序列证据的判读', ())
    s.foot('构象区域与两条曲线均为教学示意。暮光区参考 Rost（1999）。')

    s.model(dict(
        ramachandran=dict(schematic=True, units='degrees', phi_range=angle_limits, psi_range=angle_limits,
                          regions={name: dict(center=anchor, contour_bezier=contour)
                                   for name, _, anchor, _, _, _, contour in regions},
                          forbidden='steric clashes',
                          exceptions=dict(Gly='broader allowed conformations', Pro_phi_deg=-60)),
        twilight_zone=dict(schematic=True, source='Rost (1999), doi:10.1093/protein/12.2.85',
                           identity_pct=twilight, x_range_pct=[0, 100], alignment_length_dependent=True,
                           same_fold_example=True, curve_identity_pct=identities,
                           sequence_detectability=sequence, structure_similarity=structure)))
    return s.save()


def rmsd_and_tm_score():
    s = SVG('08-01-rmsd-vs-tmscore-math.svg', '同一次结构叠加，RMSD 与 TM-score 为何不同？',
            '最小化 RMSD 与最大化 TM-score 的目标不同，最优叠合也可能不同。', 1050)
    pair(s, 780, ('五个 Cα 位点的叠加', '虚线连接预测骨架，实线连接参考骨架'),
         ('逐残基贡献与总分', '两组柱的量纲和刻度分别标注'))

    distances = [0.5, 0.5, 0.5, 0.5, 10.0]
    tail_label = '位点 5 (C 端柔性示例)'
    d0 = 2.0
    squares = [d**2 for d in distances]
    terms = [1 / (1 + (d/d0)**2) for d in distances]
    rmsd = math.sqrt(math.fsum(squares) / len(distances))
    tm_score = math.fsum(terms) / len(distances)

    key(s, 103, 279, '参考结构', TEAL)
    key(s, 309, 279, '预测结构', BLUE, '9 6')
    xs = (147, 258, 369, 480, 653)
    reference_y = (470, 417, 458, 407, 561)
    scale = 20
    predicted_y = [py - d*scale for py, d in zip(reference_y, distances)]
    for nodes, color, dash in ((reference_y, TEAL, None), (predicted_y, BLUE, '9 6')):
        s.poly(list(zip(xs, nodes)), color, 3.6, stroke_dasharray=dash)
    for i, (px, yr, yp) in enumerate(zip(xs, reference_y, predicted_y), 1):
        if i < len(distances):
            s.line(px, yp, px, yr, CORAL, 2, dash='4 4')
        s.circle(px, yr, 4.7, TEAL, WHITE, 1.2)
        s.circle(px, yp, 4.7, BLUE, WHITE, 1.2)
        if i < len(distances):
            center(s, px, max(yr, yp) + 35, i, 20, INK, 700)
    for py in (reference_y[-1], predicted_y[-1]):
        s.line(666, py, 718, py, CORAL, 1.7)
    s.line(713, predicted_y[-1], 713, reference_y[-1], CORAL, 1.7)
    s.text(698, 450, '10.0 Å', 22, CORAL, 'end', 700)
    s.text(741, 605, tail_label, 19, CORAL, 'end', 700)
    table(s, (82, 245, 338, 431, 524, 617, 754), 638, 47,
          ('Cα 位点', '1', '2', '3', '4', '5 · C 端'),
          [('距离 dᵢ（Å）', *(f'{d:.1f}' for d in distances))])
    card(s, 82, 773, 672, 113, MINT, '四个核心位点均只偏离 0.5 Å',
         ('此图的竖直位移按比例绘制，10.0 Å 是 0.5 Å 的 20 倍。',
          '横向位置仅用于展开骨架。'))

    s.text(846, 286, '位点', 17, MUTED)
    s.text(927, 286, '平方项 dᵢ²（Å²）', 21, CORAL, weight=700)
    s.text(1231, 286, '1 / [1 + (dᵢ / d₀)²]', 21, TEAL, weight=700)
    for origin, ticks in ((927, ('0', '50', '100')), (1231, ('0', '0.5', '1'))):
        s.line(origin, 325, origin + 188, 325, GRID, 1.4)
        for i, tick in enumerate(ticks):
            px = origin + 94*i
            s.line(px, 321, px, 329, MUTED, 1)
            center(s, px, 351, tick, 16, MUTED)
    for i, (square, term) in enumerate(zip(squares, terms), 1):
        row = 371 + (i - 1)*42
        s.rect(846, row, 672, 36, ROSE if i == 5 else C['pale'], r=5)
        center(s, 866, row + 24, i, 18, INK, 700)
        for origin, fraction, label, color in ((927, square / 100, f'{square:.2f}' if i < 5 else f'{square:.1f}', CORAL),
                                               (1231, term, f'{term:.4f}', TEAL)):
            s.rect(origin, row + 12, 188*fraction, 12, color, r=0)
            s.text(origin + 202, row + 24, label, 18, INK, weight=700 if i == 5 else 400)
    s.text(846, 616, f'RMSD = √[(4 × 0.25 + 100.0) / 5] = {rmsd:.4f} Å', 23, CORAL, weight=700)
    s.text(846, 657, f'TM-score 算例： (4 × 0.9412 + 0.0385) / 5 ≈ {tm_score:.4f}', 23, TEAL, weight=700)

    gdt_cutoffs = [1, 2, 4, 8]
    gdt_hits = [60, 80, 80, 100]
    gdt = math.fsum(gdt_hits) / len(gdt_hits)
    card(s, 846, 690, 672, 113, SKY, f'GDT_TS = (60 + 80 + 80 + 100) / 4 = {gdt:.1f}%',
         ('独立算例：1、2、4、8 Å 阈值分别命中 60%、80%、80%、100%。',), BLUE)
    card(s, 846, 819, 672, 87, MINT, '标准 TM-score > 0.50 支持同折叠',
         ('判据按全长归一化；标准分 < 0.17 常见于随机配对。',))
    s.foot('五残基算例固定 d₀ = 2.0 Å 并使用给定叠合，不套用同折叠判据。总分使用未舍入的贡献；GDT_TS 为独立算例。')
    s.model(dict(
        alignment=dict(schematic=True, distances_A=distances, core_residues=[1, 2, 3, 4],
                       tail_residue=5, tail_terminus='C', tail_label=tail_label, pixels_per_A=scale,
                       same_superposition_for_both_scores=True, optimal_superpositions_can_differ=True),
        rmsd=dict(objective='minimize', square_terms_A2=squares, sum_A2=math.fsum(squares),
                  mean_A2=math.fsum(squares)/len(squares), rmsd_A=rmsd, displayed_A=round(rmsd, 4)),
        tm_score=dict(objective='maximize', toy_example=True, d0_A=d0, residue_count=len(distances),
                      contributions=terms, tail_contribution=round(terms[-1], 4),
                      score=tm_score, displayed_score=round(tm_score, 4),
                      fold_threshold_scope='standard full-length length-normalized TM-score only',
                      fold_thresholds_apply_to_toy_example=False,
                      random_fold=dict(op='<', value=0.17), same_fold=dict(op='>', value=0.50)),
        gdt_ts=dict(independent_example=True, cutoffs_A=gdt_cutoffs, hit_pct=gdt_hits, score_pct=gdt)))
    return s.save()


def homology_and_deep_learning():
    s = SVG('08-01-homology-modeling-vs-dl-era.svg', '同源建模与深度学习，共用一套几何质检',
            '先按模板证据和建模目标选择路线，再审查候选结构的立体化学。', 1005)
    pair(s, 454, ('MODELLER / SWISS-MODEL', '优先利用高一致性且与目标状态相符的实验模板'),
         ('AlphaFold2 / ColabFold', '序列证据较弱时，增加独立的结构预测证据'))

    left = [
        ('选择实验模板', ('序列一致性 > 50% 时优先核查覆盖度和结合态。',)),
        ('保留 Holo 几何', ('例如利用 90% 一致性共晶模板，保留金属配位或辅因子约束。',)),
        ('比较模板模型', ('优先选低 DOPE 的候选，再查 GMQE / QMEANDisCo。',)),
    ]
    right = [
        ('判断模板风险', ('30%–50% 的插缺易使环区错位；< 30% 时谨慎套用模板。',)),
        ('从 MSA 推断折叠', ('利用共演化线索预测结构，再用 pLDDT / PAE 查局部与域间置信度。',)),
        ('比较候选折叠', ('可用 Profile HMM 或结构比对复核远缘模板与拓扑。',)),
    ]
    for origin, stages, fill, color in ((82, left, MINT, TEAL), (846, right, SKY, BLUE)):
        for i, (title, details) in enumerate(stages):
            row = 265 + 114*i
            card(s, origin, row, 672, 87, fill, title, details, color)
            s.rect(origin + 642, row + 17, 7, 52, color, r=3)
            if i < len(stages) - 1:
                s.line(origin + 336, row + 91, origin + 336, row + 108, MUTED, 1.8, arrow=True)
        s.line(origin + 336, 592, origin + 336, 630, MUTED, 2, arrow=True)

    s.panel(48, 640, 1504, 262, 'C', 'MolProbity 立体化学质检',
            '两条路线均可用这些经验参考值；结合结构分辨率和建模目的判读。')
    checks = [
        ('Ramachandran favored', '允许构象富集', '>', 98, '%', MINT, TEAL),
        ('Ramachandran outliers', '异常主链构象', '<', 0.2, '%', ROSE, CORAL),
        ('Clashscore', '每千原子严重碰撞数', '<', 5, '', SAND, GOLD),
    ]
    for i, (name, label, op, value, suffix, fill, color) in enumerate(checks):
        x = 82 + 484*i
        s.rect(x, 745, 468, 112, fill, r=10)
        s.text(x + 18, 780, name, 20, INK, weight=700)
        s.text(x + 18, 822, label, 18, MUTED)
        s.text(x + 444, 828, f'{op} {value:g}{suffix}', 30, color, 'end', 700)
    s.text(82, 882, '同时核查侧链 rotamer、键长和键角。需要时做能量最小化并复检。', 18, INK)
    s.foot('序列一致性是模板选择的参考。进入暮光区后，需结合覆盖度、比对长度与独立的结构证据。')
    s.model(dict(
        template_modeling=dict(tools=['MODELLER', 'SWISS-MODEL'],
                               high_identity=dict(op='>', value_pct=50),
                               gray_zone_identity_pct=[30, 50], low_identity=dict(op='<', value_pct=30),
                               holo_example_identity_pct=90, preserve_holo=['metal coordination', 'cofactor'],
                               model_selection=dict(metric='DOPE', prefer='lower'),
                               complementary_checks=['GMQE', 'QMEANDisCo']),
        deep_learning=dict(tools=['AlphaFold2', 'ColabFold'], gray_zone_identity_pct=[30, 50],
                           low_identity=dict(op='<', value_pct=30), twilight_zone_identity_pct=[20, 35],
                           confidence=['pLDDT', 'PAE']),
        molprobity=dict(
            criteria_type='empirical quality-control reference targets, not universal pass/fail criteria',
            favored_pct=dict(op='>', value=98), outliers_pct=dict(op='<', value=0.2),
            clashscore=dict(op='<', value=5, units='serious clashes per 1000 atoms'),
            additional_checks=['rotamer outliers', 'bond lengths', 'bond angles'])))
    return s.save()


def alignment_tiles(s, x, y, rows, color):
    """Draw a small schematic MSA with gaps and highlighted columns."""
    for i, row in enumerate(rows):
        for j, residue in enumerate(row):
            fill = GRID if residue == '.' else color if j in (1, 5) else '#BFCFDB'
            if residue == '.':
                s.line(x + 14*j, y + 11*i + 4, x + 14*j + 9, y + 11*i + 4, fill, 1)
            else:
                s.rect(x + 14*j, y + 11*i, 9, 7, fill, r=1)


def evoformer_and_diffusion():
    s = SVG('08-02-af2-evoformer-and-af3-diffusion.svg', 'AlphaFold2 的骨架坐标系与 AlphaFold3 的全原子扩散',
            '两代模型都利用配对表征协调全局几何，生成坐标的方式和可表示的分子不同。', 970)
    pair(s, 704, ('AlphaFold2', '从 MSA 共演化与残基对表征到蛋白质结构'),
         ('AlphaFold3', '从异质生物分子输入到同一坐标系中的全原子结构'))

    af2 = [
        ('MSA + 残基对表征', ('同源序列变异为可能接触的残基对提供信号。',)),
        ('48 层 Evoformer', ('MSA 与残基对双向交换信息。', '三角注意力与乘法更新协调残基对的几何关系。')),
        ('IPA · 不变点注意力', ('以 N–Cα–C 定义残基局部骨架刚体。', '刚体坐标更新保持 SE(3) 等变性。')),
    ]
    af3 = [
        ('轻量 MSA + 分子输入', ('蛋白、DNA/RNA、小分子配体、离子与修饰残基。',)),
        ('Pairformer', ('以单个位点与配对表征为主。', '三角更新在位点对之间传播几何信息。')),
        ('全原子条件扩散 Diffusion', ('以网络表征为条件，在原子坐标上迭代去噪。', '不同随机种子可生成不同结构样本。')),
    ]
    stage_positions = ((266, 97), (395, 123), (551, 133))
    for origin, stages, fill, color in ((82, af2, SKY, BLUE), (846, af3, MINT, TEAL)):
        for i, ((title, detail), (y, height)) in enumerate(zip(stages, stage_positions)):
            card(s, origin, y, 672, height, fill, title, detail, color)
            if i < len(stages) - 1:
                s.line(origin + 336, y + height + 5, origin + 336, stage_positions[i+1][0] - 7,
                       MUTED, 1.8, arrow=True)
        s.line(origin + 336, 691, origin + 336, 719, MUTED, 1.8, arrow=True)

    alignment_tiles(s, 622, 294, ('ACDEVIG', 'VC..VLE', 'ACREVMG', 'ACSQV.G'), BLUE)
    alignment_tiles(s, 1390, 294, ('ACDEVIG', 'ACR.VMG'), TEAL)
    s.circle(1402, 334, 5, PURPLE)
    s.rect(1425, 329, 10, 10, GOLD, r=2)
    s.poly([(1451, 339), (1457, 329), (1463, 339)], CORAL, 2)
    s.circle(1480, 334, 5, BLUE, WHITE, 1.1)

    for x, color in ((621, BLUE), (1386, TEAL)):
        triad = [(x+35, 420), (x, 461), (x+69, 461)]
        s.poly([*triad, triad[0]], color, 2.5)
        s.line(x+8, 461, x+57, 461, color, 1.5, arrow=True)
        s.line(x+54, 473, x+9, 473, color, 1.5, arrow=True)
        for px, py in triad:
            s.circle(px, py, 5.5, color, WHITE, 1.1)

    # Two neighboring residue frames and the displacement between their origins.
    for x, y, direction in ((590, 643, -1), (668, 628, 1)):
        s.poly([(x-18, y-15*direction), (x, y), (x+28, y+8*direction)], BLUE, 3)
        for px, py in ((x-18, y-15*direction), (x, y), (x+28, y+8*direction)):
            s.circle(px, py, 4.5, BLUE, WHITE, 1)
        s.line(x, y-5, x, y-32, MUTED, 1.7, arrow=True)
    s.line(621, 639, 653, 630, MUTED, 1.5, dash='4 4')

    dots = [(-22, -9), (19, -16), (-10, 15), (10, 21), (6, -6), (-23, 20), (22, 5)]
    atoms = [(-21, 5), (-12, -6), (-1, -10), (12, -2), (18, 10), (3, 11), (0, 2)]
    for fraction, x in ((0, 1269), (.5, 1364), (1, 1460)):
        positions = [(x + a*(1-fraction) + p*fraction, 630 + b*(1-fraction) + q*fraction)
                     for (a, b), (p, q) in zip(dots, atoms)]
        if fraction == 1:
            s.poly(positions[:5], TEAL, 2.2)
            s.line(*positions[5], *positions[6], GOLD, 1.9)
        for i, (px, py) in enumerate(positions):
            s.circle(px, py, 4.6, TEAL if i < 5 else GOLD, WHITE, .9)
        if fraction < 1:
            s.line(x + 34, 630, x + 60, 630, MUTED, 1.7, arrow=True)

    card(s, 82, 727, 672, 102, SKY, '输出 · 蛋白质三维结构',
         ('由残基骨架框架及侧链构象给出原子坐标。',), BLUE)
    card(s, 846, 727, 672, 102, MINT, '输出 · 多类分子的联合结构',
         ('可联合预测蛋白、核酸、配体和离子，修饰也可显式建模。',))
    s.foot('架构简图据 Jumper 等（2021）与 Abramson 等（2024）。模型内部张量和去噪点云均为示意。')
    s.model(dict(
        schematic=True,
        alphafold2=dict(inputs=['MSA', 'pair representation'],
                        evoformer=dict(blocks=48, msa_pair_information_flow='bidirectional',
                                       pair_updates=['triangle attention', 'triangle multiplicative updates']),
                        structure_module=dict(method='IPA', residue_frame=['N', 'Cα', 'C'],
                                              frame_update_equivariance='SE(3)'),
                        output='protein structure'),
        alphafold3=dict(inputs=['reduced MSA', 'molecular input features'],
                        trunk='Pairformer', representations=['single', 'pair'],
                        structure_module='conditional all-atom coordinate diffusion',
                        molecular_types=['protein', 'DNA', 'RNA', 'small molecule', 'ion', 'modified residue'],
                        stochastic_sampling=True, multiple_seeds=True)))
    return s.save()


def plddt_and_pae():
    s = SVG('08-02-plddt-bands-and-pae-blocks.svg', 'pLDDT 读局部可靠性，PAE 读相对摆放',
            '即使两个域的局部 pLDDT 都很高，它们之间的取向和距离仍可能不确定。', 980)
    pair(s, 713, ('pLDDT · 局部结构置信度', '逐残基色带 0–100，数值越高表示局部结构越可靠'),
         ('PAE · 200 × 200 双域矩阵', '横轴是待评估残基，纵轴是对齐基准残基'))

    colors = ('#0053D6', '#65CBF3', '#FFDB13', '#FF7D45')
    bands = [
        (90, 100, False, True, 'pLDDT > 90', '极高置信', '主链及多数侧链可用于精细结构分析。', '#194885'),
        (70, 90, True, True, '70 ≤ pLDDT ≤ 90', '骨架可信', '适合比较二级结构与主链拓扑。', '#245B78'),
        (50, 70, True, False, '50 ≤ pLDDT < 70', '低置信', '常见于柔性环或欠稳定片段。', '#665010'),
        (0, 50, True, False, 'pLDDT < 50', '极低置信', '可能对应固有无序或未被可靠建模的片段。', '#904023'),
    ]
    left, width = 86, 664
    for (lo, hi, *_), color in zip(bands, colors):
        s.rect(left + width*lo/100, 294, width*(hi-lo)/100, 31, color, r=0)
    for tick in (0, 50, 70, 90, 100):
        px = left + width*tick/100
        s.line(px, 328, px, 337, MUTED)
        center(s, px, 360, tick, 18, MUTED)
    for i, ((_, _, _, _, bound, confidence, detail, color), fill) in enumerate(zip(bands, colors)):
        y = 388 + i*81
        s.rect(82, y, 672, 72, C['pale'], r=9)
        s.rect(100, y + 15, 37, 42, fill, r=5)
        s.text(155, y + 31, bound, 20, color, weight=700)
        s.text(410, y + 31, confidence, 20, INK, weight=700)
        s.text(155, y + 58, detail, 18, MUTED)
    card(s, 82, 730, 672, 103, ROSE, 'pLDDT < 50 的橙色飘带不可用作固定对接坐标',
         ('建模或设对接盒前，可按研究问题屏蔽该片段。',), '#904023')

    domains = {'D1': (1, 100), 'D2': (101, 200)}
    blocks = [[2, 25], [25, 2]]
    side = 190
    heat_x, heat_y = 1004, 343
    for row, y_domain in enumerate(domains):
        for col, x_domain in enumerate(domains):
            intra = row == col
            px, py = heat_x + side*col, heat_y + side*row
            fill, color = ('#216558', WHITE) if intra else ('#F0F3F2', INK)
            s.rect(px, py, side, side, fill, WHITE, r=0, stroke_width=2)
            center(s, px + side / 2, py + 80, f'{y_domain} × {x_domain}', 19, color, 700)
            center(s, px + side / 2, py + 116, f'{"<" if intra else ">"} {blocks[row][col]} Å', 29, color, 700)
            center(s, px + side / 2, py + 147, '域内误差' if intra else '域间误差', 17, color)

    for i, (name, (start, stop)) in enumerate(domains.items()):
        span = f'{start}–{stop}'
        px = heat_x + side*(i + .5)
        py = heat_y + side*(i + .5)
        center(s, px, 294, name, 21, INK, 700)
        center(s, px, 321, span, 17, MUTED)
        s.text(heat_x - 19, py - 3, name, 21, INK, 'end', 700)
        s.text(heat_x - 19, py + 23, span, 17, MUTED, 'end')
    card(s, 846, 747, 672, 86, MINT, 'D1、D2 的域内 pLDDT 均为 93',
         ('域间 PAE > 25 Å 时，避免测跨域距离或在域间定位口袋。',))
    s.foot('每格概括 100 × 100 个残基对，标签按「对齐域 × 待评估域」排列。真实 PAE 的两个方向可能不对称。')
    s.model(dict(
        plddt=dict(range=[0, 100], bands=[dict(min=lo, max=hi, min_inclusive=include_lo,
                                             max_inclusive=include_hi, color=color,
                                             label=bound, confidence=confidence)
                                      for (lo, hi, include_lo, include_hi, bound, confidence, _, _), color
                                      in zip(bands, colors)],
                   fixed_coordinate_docking=dict(avoid_below=50)),
        pae=dict(schematic=True, shape=[200, 200], units='Å', domains=domains,
                 axes=dict(x='scored residue', y='alignment reference residue'),
                 domain_plddt=dict(D1=93, D2=93), threshold_matrix_A=blocks,
                 comparison_matrix=[['<', '>'], ['>', '<']],
                 within_domain=dict(op='<', value_A=2), across_domains=dict(op='>', value_A=25))))
    return s.save()


def kinase_state(s, x, y, state):
    """Schematic kinase cleft with one of two alternative DFG-loop traces."""
    s.path(f'M {x-51} {y-5} c -14 -24 19 -45 43 -32 c 13 7 15 19 24 14'
           ' c 19 -10 37 -1 36 16 c -2 8 -10 15 -17 17', BLUE, 5.5)
    s.path(f'M {x-52} {y+5} c 4 26 24 40 47 39 c 28 0 44 -10 55 -27', BLUE, 5.5)
    if state == 'DFG-in':
        s.path(f'M {x-32} {y+19} q 13 -20 32 -13 q 9 1 25 8', TEAL, 5)
        s.circle(x + 5, y + 7, 5, TEAL, WHITE, 1.1)
    else:
        s.path(f'M {x-32} {y+19} q 11 -8 20 6 q 15 20 37 -11', CORAL, 5, stroke_dasharray='7 4')
        s.circle(x + 5, y + 32, 5, CORAL, WHITE, 1.1)


def iptm_and_subsampling():
    af3_extra_terms = '+ 0.5 × fraction_disordered − 100 × has_clash'
    s = SVG('08-02-iptm-ranking-trap-and-msa-subsampling.svg', '界面排序与多构象采样',
            f'左图用 AF2-Multimer 排序；AF3 复合物排序另加 {af3_extra_terms}。', 1000)
    pair(s, 734, ('AF2-Multimer 界面算例', 'pTM 评估整体结构，ipTM 侧重链间相对位置'),
         ('MSA 子采样与 AF-Cluster', '以激酶 DFG-in / DFG-out 为两种候选状态示意'))

    iptm_weight, ptm_weight = 0.8, 0.2
    cases = {'A': dict(pTM=0.85, ipTM=0.25, chain_lengths_aa=[400, 400], example='low-confidence interface',
                      label='低界面置信候选 A (low-confidence interface)'),
             'B': dict(pTM=0.82, ipTM=0.85, example='high-confidence interface',
                      label='高界面置信候选 B (high-confidence interface)')}
    for case in cases.values():
        iptm_part = iptm_weight * case['ipTM']
        ptm_part = ptm_weight * case['pTM']
        case.update(ipTM_contribution=round(iptm_part, 3), pTM_contribution=round(ptm_part, 3),
                    ranking=round(iptm_part + ptm_part, 3))
    s.text(84, 279, '排序分 = 0.8 × ipTM + 0.2 × pTM', 25, INK, weight=700)
    table(s, (82, 280, 421, 546, 754), 301, 43, ('复合物', 'pTM', 'ipTM', '排序分'),
          [(name, f"{case['pTM']:.2f}", f"{case['ipTM']:.2f}", f"{case['ranking']:.3f}")
           for name, case in cases.items()], highlights=(1,))
    for x0, label, color in ((102, '界面项 0.8 × ipTM', TEAL), (355, '整体项 0.2 × pTM', BLUE)):
        s.rect(x0, 454, 24, 13, color, r=2)
        s.text(x0 + 35, 467, label, 18, color, weight=700)
    x, width = 137, 505
    for i, (name, case) in enumerate(cases.items()):
        y = 486 + i*59
        center(s, 105, y + 20, name, 20, INK, 700)
        s.rect(x, y, width, 26, C['pale'], r=0)
        ip_width = width*case['ipTM_contribution']
        pt_width = width*case['pTM_contribution']
        s.rect(x, y, ip_width, 26, TEAL, r=0)
        s.rect(x + ip_width, y, pt_width, 26, BLUE, r=0)
        s.line(x + ip_width, y, x + ip_width, y + 26, WHITE, 1.5)
        s.text(x + ip_width + pt_width + 11, y + 20, f"{case['ranking']:.3f}",
               18, INK, weight=700)
    s.line(x, 585, x + width, 585, MUTED, 1.4)
    for tick in (0, .25, .5, .75, 1):
        px = x + width*tick
        s.line(px, 585, px, 591, MUTED)
        center(s, px, 614, f'{tick:g}', 17, MUTED)
    s.text(84, 654, cases['A']['label'], 20, CORAL, weight=700)
    s.text(84, 690, cases['B']['label'], 20, TEAL, weight=700)

    s.text(84, 737, 'ipTM 判读参考', 19, INK, weight=700)
    bands = [(0, .6, '< 0.6', '低置信', ROSE, CORAL),
             (.6, .8, '0.6–0.8', '灰区', SAND, GOLD),
             (.8, 1, '> 0.8', '高置信', MINT, TEAL)]
    for i, (_, _, bound, label, fill, color) in enumerate(bands):
        x0 = 82 + 226*i
        s.rect(x0, 753, 220, 68, fill, r=8)
        center(s, x0 + 110, 780, bound, 21, color, 700)
        center(s, x0 + 110, 807, label, 17, INK)
    s.text(84, 855, '灰区结合跨链界面 PAE（如 < 5 Å）和独立证据复核。', 18, MUTED)

    card(s, 846, 266, 672, 137, SKY, '全量深 MSA',
         ('预测可能集中在单一构象。', '本例集中于 DFG-in。'), BLUE)
    alignment_tiles(s, 1263, 305, ('ACDEVIG', 'VC..VLE', 'ACREVMG', 'ACSQV.G', 'ACNQV.G'), BLUE)
    s.line(1367, 332, 1390, 332, MUTED, 1.6, arrow=True)
    kinase_state(s, 1456, 327, 'DFG-in')
    s.line(1182, 410, 1182, 447, MUTED, 1.8, arrow=True)
    card(s, 846, 455, 672, 122, MINT, '改变输入 MSA 后重复预测',
         ('ColabFold  ·  --max-msa 16:32，限制 MSA 深度',
          'AF-Cluster  ·  按序列相似性聚类，分组输入 MSA'))
    s.poly([(1007, 621), (1007, 601), (1357, 601), (1357, 621)], MUTED, 1.6)
    s.line(1182, 583, 1182, 601, MUTED, 1.8)
    for x0, state, fill, color, desc in ((846, 'DFG-in', SKY, TEAL, '保留原候选'),
                                         (1196, 'DFG-out', ROSE, CORAL, '探索备择候选')):
        s.rect(x0, 627, 322, 173, fill, r=11)
        kinase_state(s, x0 + 161, 686, state)
        center(s, x0 + 161, 755, state, 21, color, 700)
        center(s, x0 + 161, 782, desc, 17, INK)
    s.text(846, 855, '能量相近的备择构象需用独立证据确认。', 18, MUTED)
    s.foot('A 的两条链各 400 aa；置信度不等于实验验证。左图不含 AF3 附加项；激酶构象仅示意 DFG 环的摆放。')
    s.model(dict(
        ranking=dict(method='AF2-Multimer', formula='0.8 * ipTM + 0.2 * pTM',
                     weights=dict(ipTM=iptm_weight, pTM=ptm_weight), complexes=cases,
                     af3_complex_ranking=dict(additional_terms='+ 0.5 * fraction_disordered - 100 * has_clash',
                                              applied_to_examples=False),
                     iptm_bands=[dict(min=lo, max=hi, min_inclusive=i < 2, max_inclusive=i > 0,
                                      label=bound, interpretation=label)
                                 for i, (lo, hi, bound, label, _, _) in enumerate(bands)],
                     gray_zone_cross_chain_pae_example=dict(op='<', value_A=5)),
        msa_subsampling=dict(schematic=True, full_msa_state='DFG-in', example='kinase',
                             colabfold_max_msa='16:32', colabfold_option='--max-msa 16:32',
                             af_cluster='cluster MSA sequences by similarity and predict per cluster',
                             sampled_states=['DFG-in', 'DFG-out'], alternative_state='DFG-out')))
    return s.save()


FIGURES = (ramachandran_and_twilight, rmsd_and_tm_score, homology_and_deep_learning,
           evoformer_and_diffusion, plddt_and_pae, iptm_and_subsampling)


def audit(paths, report):
    from geometry import audit_svg

    preview_dir = Path(tempfile.mkdtemp(prefix='struct-g12-preview-'))
    results = [audit_svg(path, ET.parse(path).getroot(), preview_dir=preview_dir) for path in paths]
    issue_keys = ('text_collisions', 'text_graphic_collisions', 'outside_canvas', 'graphics_outside_canvas')
    report.write_text(json.dumps(dict(render_engine='librsvg / Pango', preview_dir=str(preview_dir),
                                      figures=results), ensure_ascii=False, indent=2) + '\n',
                      encoding='utf-8')
    success = True
    for result in results:
        counts = {key: len(result[key]) for key in issue_keys}
        print(f"{result['file']} xml_valid={result['xml_valid']} "
              + ' '.join(f'{key}={count}' for key, count in counts.items()))
        success &= result['xml_valid'] and not any(counts.values())
    print(f'PNG previews: {preview_dir}')
    return success


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--audit', type=Path, help='render six PNG previews and write the geometry audit report')
    args = parser.parse_args()
    paths = [figure() for figure in FIGURES]
    if args.audit:
        return 0 if audit(paths, args.audit) else 1
    for path in paths:
        print(path.name)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
