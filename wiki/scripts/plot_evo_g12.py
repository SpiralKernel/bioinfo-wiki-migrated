#!/usr/bin/env python3
"""Build the six teaching SVGs for sequence and evolution chapters 01–02.

    /usr/bin/python3 scripts/plot_evo_g12.py --audit /tmp/evo-g12-audit.json
"""
from argparse import ArgumentParser
from collections import Counter
from itertools import accumulate
import json
import math
from pathlib import Path
import tempfile
import xml.etree.ElementTree as ET

from plot_omics_g12 import C, ROOT, SVG as OmicsSVG, axes, card, center, key, pair, table

OUT = ROOT / '06-序列比对组装与分子演化/assets'
TEAL, BLUE, CORAL, GOLD = (C[key] for key in ('teal', 'blue', 'coral', 'gold'))
INK, MUTED, GRID = (C[key] for key in ('ink', 'muted', 'grid'))
MINT, SKY, ROSE, SAND = '#E8F3F0', '#EBF1F7', '#F7ECE8', '#F6F0E3'
MATCH, MISMATCH, GAP = 2, -1, -2


class SVG(OmicsSVG):
    def save(self):
        path = OUT / self.name
        ET.indent(self.root, space='  ')
        ET.ElementTree(self.root).write(path, encoding='utf-8', xml_declaration=True)
        return path


def alignment(first, second, *, local=False):
    """Compute a score table and one traceback in descending score-path order."""
    m, n = len(first), len(second)
    matrix = [[0] * (n + 1) for _ in range(m + 1)]
    prev = {}
    if not local:
        for i in range(1, m + 1):
            matrix[i][0], prev[i, 0] = GAP * i, (i - 1, 0)
        for j in range(1, n + 1):
            matrix[0][j], prev[0, j] = GAP * j, (0, j - 1)
    for i in range(1, m + 1):
        for j in range(1, n + 1):
            sub = MATCH if first[i - 1] == second[j - 1] else MISMATCH
            choices = [(matrix[i - 1][j] + GAP, (i - 1, j)),
                       (matrix[i][j - 1] + GAP, (i, j - 1)),
                       (matrix[i - 1][j - 1] + sub, (i - 1, j - 1))]
            if local:
                choices.insert(0, (0, None))
            matrix[i][j], prev[i, j] = max(choices, key=lambda item: item[0])
    end = max(prev, key=lambda ij: matrix[ij[0]][ij[1]]) if local else (m, n)
    path, first_aligned, second_aligned = [end], [], []
    while step := prev.get(path[-1]):
        i, j = path[-1]
        p, q = step
        first_aligned.append(first[i - 1] if i != p else '-')
        second_aligned.append(second[j - 1] if j != q else '-')
        path.append(step)
    return dict(sequences=(first, second), matrix=matrix, traceback=path,
                score=matrix[end[0]][end[1]],
                alignment=(''.join(reversed(first_aligned)), ''.join(reversed(second_aligned))))


def draw_dp(s, x, y, result, accent, tint):
    step = 54
    first, second = result['sequences']
    path = result['traceback']
    for j, base in enumerate('∅' + second):
        center(s, x + (j + .5)*step, y - 13, base, 19, MUTED, 700)
    for i, base in enumerate('∅' + first):
        center(s, x - 21, y + (i + .5)*step + 7, base, 19, MUTED, 700)
    for i, row in enumerate(result['matrix']):
        for j, value in enumerate(row):
            trace = (i, j) in path
            fill = tint if trace else C['pale'] if min(i, j) == 0 else '#FFFFFF'
            s.rect(x + j*step + 1, y + i*step + 1, step - 2, step - 2,
                   fill, accent if (i, j) == path[0] else GRID, r=5)
            center(s, x + (j + .5)*step, y + (i + .5)*step + 7,
                   f'{value:+d}' if value > 0 else str(value).replace('-', '−'),
                   22, accent if trace else INK, 700 if trace else 400)
    for (i, j), (p, q) in zip(path, path[1:]):
        s.line(x + (j + .5 + .38*(q-j))*step, y + (i + .5 + .38*(p-i))*step,
               x + (j + .5 + .62*(q-j))*step, y + (i + .5 + .62*(p-i))*step,
               accent, 1.6, arrow=True)


def dp_alignment():
    nw = alignment('ACGT', 'AGCT')
    sw = alignment('GATC', 'AT', local=True)
    s = SVG('06-01-nw-vs-sw-dp-alignment.svg', '全局与局部比对如何选出最优路径',
            '动态规划从不同位置回溯。仿射空位罚分把开空位与延伸空位分开计价。', 1000)
    pair(s, 735, ('Needleman–Wunsch 与 Smith–Waterman', '匹配 +2 · 错配 −1 · 线性空位 −2'),
         ('线性与仿射空位罚分', 'W(k) = gₒ + k × gₑ。gₒ 为打开罚分，gₑ 为延伸罚分。'))
    for x, title, result, accent, tint in ((124, 'NW / 全局', nw, BLUE, SKY),
                                          (503, 'SW / 局部', sw, TEAL, MINT)):
        first, second = result['sequences']
        s.text(x - 28, 286, title, 23, accent, weight=700)
        s.text(x - 28, 321, f'{first} × {second}', 19, MUTED)
        draw_dp(s, x, 370, result, accent, tint)
    card(s, 85, 677, 328, 123, SKY, '右下角 (4, 4) 得 +2',
         ('A-CGT  /  AGC-T', '3 个匹配，2 个单碱基空位'), BLUE)
    card(s, 449, 677, 302, 123, MINT, '峰值 (3, 2) 得 +4',
         ('AT  /  AT', '回溯遇到首个 0 即停止'))
    s.text(86, 848, '箭头指向回溯前驱，着色单元格显示一条最优路径。', 18, MUTED)

    gap_open, extension, linear = 10, 1, 3
    x, y = axes(s, 914, 334, 547, 317, (1, 2, 4, 6, 8, 10), (0, 10, 20, 30),
                10.5, 32, '单个连续空位的长度 k（bp）', '扣分量 W(k)', xmin=.5)
    for penalty, accent, dash in ((lambda k: linear*k, BLUE, '10 6'),
                                  (lambda k: gap_open + extension*k, TEAL, None)):
        s.line(x(1), y(penalty(1)), x(10), y(penalty(10)), accent, 3.5, dash=dash)
        for k in (1, 10):
            s.circle(x(k), y(penalty(k)), 5, accent, '#FFFFFF')
    key(s, 937, 397, '线性得分 −3k', BLUE, '10 6')
    key(s, 937, 431, '仿射得分 −(10 + k)', TEAL)
    card(s, 849, 747, 666, 123, MINT, '仿射罚分下，连续 10 bp 只开一次空位',
         ('一个 10 bp 空位扣 20 分，十个 1 bp 空位共扣 110 分。',
          '右图用 −3k（左图为 −2k），两种排列均扣 30 分。'))
    s.foot('NW 从右下角回溯到原点。SW 对负得分截零。Gotoh 用匹配及两种空位状态跟踪仿射罚分。')
    s.model(dict(scoring=dict(match=MATCH, mismatch=MISMATCH, gap=GAP), NW=nw, SW=sw,
                 gap_penalty=dict(y_axis='positive penalty magnitude', g_open=gap_open,
                                  g_extend=extension, linear_per_base=linear,
                                  linear_score_per_base=-linear, left_dp_score_per_base=GAP,
                                  k=list(range(1, 11)), linear=[linear*k for k in range(1, 11)],
                                  affine=[gap_open + extension*k for k in range(1, 11)],
                                  continuous_bp=10, fragmented_gaps=10, fragmented_gap_bp=1,
                                  continuous_affine=20, fragmented_affine=110)))
    return s.save()


def blast_search():
    s = SVG('06-01-blast-evalue-and-blosum.svg', '搜索空间如何改变 E-value 与远缘同源检索',
            '固定同一比对和计分体系，库越大，随机出现同等或更高得分的期望次数越多。', 1000)
    pair(s, 735, ('同一得分 S，数据库大小相差 100 倍', 'E = K m n exp(−λS)'),
         ('速度与远缘灵敏度', '速度为常见基准参考范围，灵敏度为经验性定性参考'))
    x, y = axes(s, 159, 318, 535, 289, (1, 25, 50, 75, 100), (0, 25, 50, 75, 100),
                105, 108, '数据库大小 n / n₁（倍）', 'E / E₁（倍）')
    library = [(1, 1e-10), (100, 1e-8)]
    s.line(x(1), y(1), x(100), y(100), TEAL, 3.5)
    for scale, _ in library:
        s.circle(x(scale), y(scale), 6, TEAL, '#FFFFFF')
    s.text(x(1) + 59, y(1) - 14, '小库  ·  1 × 10⁻¹⁰', 19, TEAL, weight=700)
    s.text(x(100) - 17, y(100) - 11, '全 nr 库  ·  1 × 10⁻⁸', 19, TEAL, 'end', 700)
    s.text(87, 706, '同一比对的 Bit-score 保持不变，便于跨库比较。', 19, INK, weight=700)
    card(s, 86, 752, 321, 110, SKY, 'BLOSUM 数字越小越远',
         ('45（远）← 62 → 80（近）',), BLUE)
    card(s, 427, 752, 324, 110, MINT, 'PAM 数字越大越远',
         ('1（近） → 250（远）',))

    x, y = axes(s, 919, 323, 402, 366, (), (), 4.16, 4.6,
                '相对速度（BLAST+ = 1×，对数轴）', '远缘灵敏度（经验参考）', xmin=-.14, ymin=.45)
    for power, label in enumerate(('1×', '10×', '100×', '1,000×', '10,000×')):
        px = x(power)
        s.line(px, y(.45), px, y(.45) + 6, MUTED)
        center(s, px, y(.45) + 29, label, 15, MUTED)

    tools = {
        'BLAST+': dict(speed_range=(1, 1), sensitivity='高', schematic_y=2.0),
        'DIAMOND': dict(speed_range=(100, 2000), sensitivity='接近 blastp', schematic_y=1.6),
        'MMseqs2': dict(speed_range=(1000, 10000), sensitivity='较高（敏感模式示例）', schematic_y=3.0),
        'HMMER3': dict(speed_range=None, speed='中快', sensitivity='较高（Profile HMM 示例）',
                       schematic_log10_x=1.1, schematic_y=4.0),
    }
    for label, accent, dash in (('BLAST+', INK, None), ('DIAMOND', BLUE, '7 4'), ('MMseqs2', TEAL, None)):
        lo, hi = tools[label]['speed_range']
        py = y(tools[label]['schematic_y'])
        left, right = x(math.log10(lo)), x(math.log10(hi))
        if lo != hi:
            s.line(left, py, right, py, accent, 3.6, dash=dash)
            for px in (left, right):
                s.line(px, py - 6, px, py + 6, accent, 2)
        else:
            s.circle(left, py, 6, accent, '#FFFFFF')
        if lo == hi:
            s.text(left + 8, py - 22, label, 20, accent, weight=700)
        else:
            center(s, (left + right)/2, py - 27, label, 20, accent, 700)
        if lo != hi:
            center(s, (left + right)/2, py + 28, f'{lo:,}×–{hi:,}×', 17, accent)

    hmm = tools['HMMER3']
    hx, hy = x(hmm['schematic_log10_x']), y(hmm['schematic_y'])
    s.poly([(hx, hy-7), (hx+7, hy), (hx, hy+7), (hx-7, hy), (hx, hy)], GOLD, 2, fill=SAND)
    s.text(hx + 20, hy + 6, 'HMMER3', 20, INK, weight=700)
    s.text(hx + 20, hy + 32, 'Profile HMM · 位置示意', 17, MUTED)
    s.rect(1354, 365, 164, 270, SAND, r=12)
    for i, (py, label) in enumerate(((410, '全长检索'), (442, '用双向覆盖'), (472, '查询与目标'),
                                     (550, '局部域检索'), (582, '按需调整覆盖'))):
        center(s, 1436, py, label, 18, INK if i in (0, 3) else MUTED, 700 if i in (0, 3) else 400)
    s.line(1374, 505, 1498, 505, '#DDCFAE')
    s.text(849, 818, 'HMMER3 的横向位置仅示意「中快」。', 18, MUTED)
    s.text(849, 851, '速度与灵敏度随数据、计分体系及运行模式变化。', 18, MUTED)
    s.foot('左图固定有效查询长度 m 和比对得分。短局部域也可能有高 Bit-score，须结合检索目标解读覆盖度。')
    s.model(dict(evalue=dict(formula='E=K*m*n*exp(-lambda*S)', fixed=['K', 'm', 'lambda', 'S'],
                             databases=['small', 'nr'], n_relative=[row[0] for row in library],
                             E=[row[1] for row in library], bit_score_change=0),
                 substitution_matrices=dict(BLOSUM=dict(examples=[45, 62, 80], distant='lower'),
                                            PAM=dict(examples=[1, 250], distant='higher')),
                 search_tools=tools, sensitivity_axis='qualitative empirical reference',
                 speed_axis='relative_log10', speed_range_context='illustrative benchmark reference ranges',
                 coverage=dict(full_length='bidirectional (query and target)', local_domains='adjust as needed')))
    return s.save()


def orthology_msa():
    s = SVG('06-01-ortholog-paralog-and-msa.svg', '从同源关系到可信的密码子比对',
            '差异丢失会误导双向最佳命中。蛋白比对可以为 CDS 回映提供三联体坐标。', 1000)
    pair(s, 735, ('差异丢失如何制造假 RBH', '沿基因树找到最近共同祖先，辨认分化与复制事件'),
         ('直接比对 CDS 与蛋白指导回映', '同一对 CDS，空位摆放决定列能否按密码子解释'))

    s.text(86, 291, '古老复制', 18, MUTED, weight=700)
    s.text(315, 291, '物种分化', 18, MUTED, 'middle', 700)
    s.text(548, 291, '后代拷贝', 18, MUTED, 'middle', 700)
    s.line(86, 480, 155, 480, MUTED, 2)
    s.line(155, 375, 155, 585, MUTED, 2)
    for py, name, col, tint, branches in (
            (375, 'Alpha', TEAL, MINT, ((334, 'Alpha1', '物种 1', True), (416, 'Alpha2', '物种 2', False))),
            (585, 'Beta', BLUE, SKY, ((544, 'Beta1', '物种 1', False), (626, 'Beta2', '物种 2', True)))):
        s.line(155, py, 315, py, col, 2)
        s.text(187, py - 13, name, 20, col, weight=700)
        s.line(315, py - 41, 315, py + 41, col, 2)
        s.circle(315, py, 6, '#FFFFFF', col, 2)
        for ty, label, species, retained in branches:
            s.line(315, ty, 431, ty, col if retained else MUTED, 2, dash=None if retained else '5 5')
            s.rect(440, ty - 23, 206, 46, tint if retained else C['pale'], r=7)
            s.text(453, ty + 7, label, 20, col if retained else MUTED, weight=700)
            s.text(632, ty + 6, species if retained else f'{species} 丢失', 17, MUTED, 'end')
    s.rect(148, 473, 14, 14, INK, r=3)
    s.poly([(675, 334), (709, 334), (709, 451)], CORAL, 2.6, stroke_dasharray='7 5')
    s.poly([(709, 507), (709, 626), (675, 626)], CORAL, 2.6, stroke_dasharray='7 5')
    s.line(680, 334, 653, 334, CORAL, 2, arrow=True)
    s.line(680, 626, 653, 626, CORAL, 2, arrow=True)
    s.rect(667, 458, 84, 41, ROSE, r=7)
    center(s, 709, 486, 'RBH', 19, CORAL, 700)
    card(s, 85, 689, 666, 171, ROSE, 'Alpha1 ↔ Beta2 仍是 Out-paralog',
         ('二者分开于古老复制。可用 OrthoFinder 做基因树与物种树调和。',
          '物种分化产生 Ortholog，分化后的复制产生 In-paralog。',
          '图中两条虚线末枝表示差异丢失。'), CORAL)

    invalid = ('ATG-G--CCAAGTTT', 'ATGGGCGCCAAGTTT')
    valid = ('ATG---GCCAAGTTT', 'ATGGGCGCCAAGTTT')
    protein = ('M-AKF', 'MGAKF')
    s.text(849, 288, '直接比对 CDS  ·  示例错位', 22, CORAL, weight=700)
    s.text(849, 319, '单碱基与双碱基空位切入相邻三联体。', 18, MUTED)
    s.text(849, 531, 'MAFFT（L-INS-i） → PAL2NAL', 22, TEAL, weight=700)
    s.text(849, 559, '对齐氨基酸，再逐列回映原 CDS。', 18, MUTED)
    for top, labels, sequences, stride, accent, tint, affected in (
            (340, ('CDS 1', 'CDS 2'), invalid, 3, CORAL, ROSE, (1, 2)),
            (576, ('蛋白 1', '蛋白 2'), protein, 1, TEAL, MINT, (1,)),
            (697, ('CDS 1', 'CDS 2'), valid, 3, TEAL, MINT, (1,))):
        for i, (label, seq) in enumerate(zip(labels, sequences)):
            py = top + 50*i
            s.text(849, py + 27, label, 18, MUTED, weight=700)
            for j in range(5):
                px = 949 + j*112
                s.rect(px, py, 99, 41, tint if j in affected else SKY, r=7)
                center(s, px+49.5, py+27, seq[j*stride:(j+1)*stride].replace('-', '–'),
                       22, accent if j in affected else INK, 700)
    s.line(849, 460, 1496, 460, GRID)
    s.text(849, 841, '一个氨基酸空位回映为三个连续碱基空位，保持阅读框。', 18, TEAL, weight=700)
    s.foot('差异丢失为基因树示意。两种 CDS 对齐去除空位后得到同一对原始序列。')
    s.model(dict(duplication=dict(copies=['Alpha', 'Beta'], precedes_speciation=True,
                                  retained={'species_1': 'Alpha1', 'species_2': 'Beta2'},
                                  lost={'species_1': 'Beta1', 'species_2': 'Alpha2'},
                                  RBH=['Alpha1', 'Beta2'], relationship='out-paralog',
                                  reconciliation='OrthoFinder'),
                 msa=dict(cds=[seq.replace('-', '') for seq in valid], direct=invalid,
                          protein_alignment=protein, codon_alignment=valid,
                          tools=['MAFFT L-INS-i', 'PAL2NAL'])))
    return s.save()


def bwt_model(source, pattern):
    """Build F/L and zero-based inclusive FM-index intervals for the toy text."""
    order = sorted(range(len(source)), key=lambda i: source[i:] + source[:i])
    rows = [source[i:] + source[:i] for i in order]
    first = ''.join(row[0] for row in rows)
    last = ''.join(row[-1] for row in rows)
    starts = {base: first.index(base) for base in sorted(set(first))}
    lf = [starts[base] + last[:i].count(base) for i, base in enumerate(last)]
    lo, hi = 0, len(source) - 1
    intervals, steps = [], []
    for i, base in enumerate(reversed(pattern), 1):
        matching = [row for row in range(lo, hi + 1) if last[row] == base]
        ranks = [last[:row + 1].count(base) for row in matching]
        lo, hi = lf[matching[0]], lf[matching[-1]]
        intervals.append((lo, hi))
        steps.append(dict(base=base, suffix=pattern[-i:], rank=ranks, L_rows=matching, interval=(lo, hi)))
    return dict(text=source, pattern=pattern, rotations=rows, suffix_array=order, F=first, L=last,
                C=starts, LF=lf, index_base=0, interval_endpoints='inclusive',
                intervals=intervals, steps=steps, matching_rows=rows[lo:hi + 1],
                matching_positions=sorted(order[lo:hi + 1]))


def bwt_search():
    model = bwt_model('banana$', 'ana')
    s = SVG('06-02-bwt-fm-index-backward-search.svg', '从 BWT 排序矩阵反向检索 ana',
            '同一个字符在首列与尾列的出现秩一一对应，由此可逐字符向左扩展模式串。', 1000)
    pair(s, 735, ('banana$ 的七个循环移位与 LF 映射', '字典序 $ < a < b < n，行号从 0 开始'),
         ('FM-index 的三步区间搜索', '从模式最右端读入字符，区间包含两个端点'))
    s.text(88, 288, f"F = {model['F']}     L = {model['L']}", 23, INK, weight=700)
    top, height = 314, 45
    rows, ranks = [], Counter()
    for i, rotation in enumerate(model['rotations']):
        ranks[rotation[-1]] += 1
        left_rank = str(i) if i in (2, 3) else ''
        right_rank = str(ranks['a']) if i in (5, 6) else ''
        subscripts = str.maketrans('23', '₂₃')
        rows.append((i, rotation[0] + left_rank.translate(subscripts), rotation[1:-1],
                     rotation[-1] + right_rank.translate(subscripts)))
    table(s, (88, 139, 230, 572, 674), top, height,
          ('行', '首列 F', '中间字符', '尾列 L'), rows)
    for source_row, edge_left, edge_right, arc_y, accent in ((5, 145, 745, 715, TEAL),
                                                            (6, 159, 715, 689, BLUE)):
        target_row = model['LF'][source_row]
        sy = top + (source_row + 1.5)*height
        ty = top + (target_row + 1.5)*height
        s.rect(593, sy - 17, 60, 35, MINT if source_row == 5 else SKY, accent, r=6,
               fill_opacity=0)
        s.rect(167, ty - 17, 36, 35, MINT if source_row == 5 else SKY, accent, r=6,
               fill_opacity=0)
        s.poly([(656, sy), (edge_right, sy), (edge_right, arc_y), (edge_left, arc_y), (edge_left, ty)],
               accent, 2.1, stroke_dasharray=None if source_row == 5 else '6 4')
        s.line(edge_left, ty, 165, ty, accent, 2.1, arrow=True)
    card(s, 85, 756, 666, 110, MINT, '同字符、同出现秩',
         ('L[5] → F[2] 为第二个 a，L[6] → F[3] 为第三个 a。',))

    s.text(849, 287, 'C[$] = 0     C[a] = 1     C[b] = 4     C[n] = 5', 20, BLUE, weight=700)
    details = ('F 中的全部 a', 'L[1..3] 中的 n₁、n₂', 'L[5..6] 中的 a₂、a₃')
    for i, (step, detail) in enumerate(zip(model['steps'], details)):
        py = 318 + 139*i
        lo, hi = step['interval']
        s.rect(849, py, 666, 114, SKY if i < 2 else MINT, r=11)
        accent = BLUE if i < 2 else TEAL
        s.text(868, py + 32, f"{i+1}   {step['suffix']} → [{lo}, {hi}]", 24, accent, weight=700)
        s.text(868, py + 68, detail, 18, INK)
        for row in range(len(model['text'])):
            px = 1158 + 47*row
            active = lo <= row <= hi
            s.rect(px, py + 42, 40, 36, accent if active else '#FFFFFF',
                   None if active else GRID, r=5)
            center(s, px + 20, py + 67, row, 19, '#FFFFFF' if active else MUTED, 700 if active else 400)
        if i < 2:
            s.line(1179, py + 118, 1179, py + 136, MUTED, 1.7, arrow=True)
    card(s, 849, 746, 666, 121, MINT, '精确命中 2 处',
         ('第 2 行 ana$ban · 第 3 行 anana$b',
          '在 banana 中起始于下标 1 与 3。'))
    s.foot('a₂、a₃ 表示该列第二、第三次出现的 a。C 记录字符在 F 列块中的起始行。')
    s.model(model)
    return s.save()


def assembly_graphs():
    s = SVG('06-02-dbg-vs-olc-and-hifi-phasing.svg', '组装图中的重复与二倍体单倍型',
            '长读段用独特侧翼锚定重复。来自同一个体的 Hi-C 远程连接可帮助分开单倍型。', 1000)
    pair(s, 735, ('de Bruijn 图与 OLC / String Graph', '短读段依赖 k-mer 连通性，长读段利用整段重叠'),
         ('单倍型冗余与原生分相', '同一个杂合气泡，按单套输出与按两套输出的解释不同'))

    s.line(413, 273, 413, 716, GRID)
    s.text(85, 296, '短读段 · de Bruijn 图', 21, BLUE, weight=700)
    s.text(85, 346, 'k = 21 · 重复路径合并', 19, INK, weight=700)
    s.poly([(99, 379), (242, 431), (382, 490)], BLUE, 4)
    s.poly([(99, 490), (242, 431), (382, 379)], TEAL, 4)
    s.path('M 242,431 C 190,362 294,362 253,420', GOLD, 3, marker_end='url(#arrow)')
    for nx, ny, col in ((99, 379, BLUE), (99, 490, TEAL), (382, 490, BLUE), (382, 379, TEAL),
                        (242, 431, GOLD)):
        s.circle(nx, ny, 7, col, '#FFFFFF')
    center(s, 244, 476, '共享重复', 17, GOLD, 700)
    s.line(85, 521, 389, 521, GRID)

    s.text(85, 560, 'k = 81 · 低覆盖处断开', 19, INK, weight=700)
    for group in ((98, 139, 180), (288, 333, 379)):
        s.line(group[0], 616, group[-1], BLUE, 3)
        for px in group:
            s.circle(px, 616, 7, BLUE, '#FFFFFF')
    s.line(193, 616, 275, 616, CORAL, 1.6, dash='4 6')
    center(s, 234, 654, '缺少桥接 k-mer', 17, CORAL, 700)

    s.text(439, 296, 'HiFi / ONT · 长读段', 21, TEAL, weight=700)
    s.text(439, 346, '一条读段跨越整个 TE', 19, INK, weight=700)
    for px, width, label, fill in ((441, 86, '左侧翼', SKY), (528, 121, 'TE 重复', SAND),
                                   (650, 94, '右侧翼', SKY)):
        s.rect(px, 371, width, 44, fill, r=4)
        center(s, px + width/2, 400, label, 16, INK, 700)
    s.line(472, 424, 472, 481, MUTED, 1, dash='4 4')
    s.line(713, 424, 713, 481, MUTED, 1, dash='4 4')
    s.line(440, 448, 507, 448, BLUE, 5)
    s.line(466, 478, 718, 478, TEAL, 7)
    s.line(680, 508, 744, 508, BLUE, 5)
    s.text(439, 560, 'String Graph · 重叠路径', 19, INK, weight=700)
    for a, b in ((471, 577), (609, 714)):
        s.line(a, 616, b, 616, MUTED, 2, arrow=True)
    for px, col in ((454, BLUE), (593, TEAL), (731, BLUE)):
        s.circle(px, 616, 10, col, '#FFFFFF')
    center(s, 593, 654, '节点为读段，边为读段重叠', 16, MUTED)
    card(s, 85, 733, 666, 123, SAND, '能同时锚定两个侧翼，才有证据跨过重复',
         ('短读段的 k 值权衡连通性与重复歧义。',
          '跨越整段 TE 的长读段将两个独特侧翼连起来。'), GOLD)

    s.text(849, 287, '单套组装混入冗余 haplotig', 22, CORAL, weight=700)
    s.line(870, 367, 958, 367, MUTED, 3)
    s.path('M 958,367 C 1038,295 1108,295 1193,367', TEAL, 4)
    s.path('M 958,367 C 1038,439 1108,439 1193,367', BLUE, 4, stroke_dasharray='9 5')
    s.line(1193, 367, 1275, 367, MUTED, 3)
    s.circle(958, 367, 6, MUTED)
    s.circle(1193, 367, 6, MUTED)
    center(s, 1075, 374, '杂合气泡', 18, MUTED)
    s.line(1285, 367, 1324, 367, MUTED, 1.8, arrow=True)
    s.rect(1333, 318, 177, 98, ROSE, r=8)
    center(s, 1421.5, 344, '单套输出', 17, CORAL, 700)
    s.line(1352, 365, 1490, 365, TEAL, 5)
    s.line(1381, 390, 1461, 390, BLUE, 5, dash='9 5')
    card(s, 849, 448, 666, 118, ROSE, '次单倍型残留可推高 BUSCO Duplicated',
         ('教学情景中，单套组装总长度膨胀至 1.5×–2.0×，',
          'BUSCO Duplicated 可超过 40%。'), CORAL)
    s.line(849, 575, 1515, 575, GRID)
    s.text(849, 620, 'HiFi + Hi-C → hifiasm --h1/--h2', 22, TEAL, weight=700)
    s.text(849, 655, '远程连锁支持将同一套单倍型的片段连在一起。', 18, MUTED)
    for py, name, col, tint, dash in ((714, 'hap1', TEAL, MINT, None),
                                    (804, 'hap2', BLUE, SKY, '9 5')):
        s.rect(849, py-26, 666, 53, tint, r=8)
        s.text(871, py+8, name, 21, col, weight=700)
        s.line(972, py, 1488, py, col, 4, dash=dash)
        for px in (1028, 1210, 1402):
            s.circle(px, py, 6, col, '#FFFFFF')
        s.path(f'M 1028,{py-7} Q 1215,{py-37} 1402,{py-7}', col, 1.6, stroke_dasharray='4 4')
    s.foot('组装图和读段长度均为示意。BUSCO 重复还可来自真实基因复制，需结合覆盖度、频谱和组装目标判断。')
    s.model(dict(graphs=dict(DBG=[dict(k=21, failure='repeat collapse / ambiguous paths'),
                                 dict(k=81, failure='coverage gap')],
                            OLC=dict(reads=['HiFi', 'ONT'], repeat='TE', one_read_spans_repeat=True)),
                 phasing=dict(unpurged='haplotig duplication', example_type='teaching',
                              single_assembly_size_multiplier=[1.5, 2.0],
                              example_BUSCO_duplicated_percent_lower_bound=40,
                              technology=['HiFi', 'Hi-C'], assembler='hifiasm',
                              hic_input_options=['--h1', '--h2'], outputs=['hap1', 'hap2'])))
    return s.save()


def continuity(lengths):
    """N50 and L50 use the first cumulative length reaching half the total."""
    cumulative = list(accumulate(lengths))
    total = cumulative[-1]
    idx = next(i for i, value in enumerate(cumulative) if 2*value >= total)
    return dict(lengths=lengths, cumulative=cumulative, total=total, halfway=total/2,
                N50=lengths[idx], L50=idx + 1)


def assembly_qc():
    original = continuity([40, 30, 20, 10])
    misjoin = continuity([70, 20, 10])
    s = SVG('06-02-n50-busco-and-merqury-qv.svg', '组装连续性、完整性与碱基准确度',
            '相同总长度下，错接可以推高 N50。BUSCO 和 Merqury 分别检视基因空间与 k-mer 证据。', 1050)
    pair(s, 815, ('一处错接如何把 N50 从 30 提高到 70 Mb', '条长按 contig 长度绘制，依长度降序累计'),
         ('Merqury QV 与 k-mer 频谱', '用高准确度读段的 k-mer 评估碱基准确度和拷贝数'))

    left, scale = 91, 6.55
    midpoint = left + original['halfway']*scale
    s.text(90, 351, '原始 contig', 21, TEAL, weight=700)
    s.text(90, 490, '错接 40 与 30 Mb', 21, CORAL, weight=700)
    for row, (py, run, accent) in enumerate(((374, original, TEAL), (512, misjoin, CORAL))):
        start = 0
        for j, (length, end) in enumerate(zip(run['lengths'], run['cumulative'])):
            fill = (MINT, SKY, C['pale'], '#EDF1F5')[j] if row == 0 else (
                ROSE if j == 0 else C['pale'])
            s.rect(left + start*scale, py, length*scale - 3, 55, fill,
                   accent if j == run['L50'] - 1 else GRID, r=5)
            center(s, left + (start + length/2)*scale, py+36, length, 21, INK, 700)
            start = end
        end = left + run['cumulative'][run['L50'] - 1]*scale
        s.line(end-3, py+61, end-3, py+73, accent, 2)
        s.text(end-3, py+96, f"累计 {run['cumulative'][run['L50']-1]} Mb",
               17, accent, 'end', 700)
    for lo, hi in ((319, 447), (483, 579)):
        s.line(midpoint, lo, midpoint, hi, MUTED, 1.6, dash='5 4')
    center(s, midpoint, 307, '50 Mb 阈值', 18, MUTED, 700)
    join = left + 40*scale
    s.line(join, 512, join, 533, CORAL, 2.4, dash='3 3')
    s.line(join, 549, join, 567, CORAL, 2.4, dash='3 3')
    s.text(752, 635, '总长 100 Mb', 17, MUTED, 'end')
    card(s, 86, 665, 325, 103, MINT, 'N50 = 30 Mb · L50 = 2',
         ('40 + 30 = 70 ≥ 50 Mb',))
    card(s, 428, 665, 323, 103, ROSE, 'N50 = 70 Mb · L50 = 1',
         ('一条假嵌合 contig 即超过 50 Mb。',), CORAL)
    card(s, 86, 804, 665, 111, SKY, 'BUSCO 检视保守直系同源基因',
         ('完整（单拷贝 / 重复）、片段化、缺失。',), BLUE)

    pairs = [(qv, 10**(-qv/10)) for qv in (40, 50, 60)]
    x, y = axes(s, 928, 312, 541, 217, (), (30, 40, 50, 60),
                6.25, 63, 'Pₑᵣᵣ（对数刻度）', 'QV = −10 log₁₀(Pₑᵣᵣ)', xmin=2.8, ymin=28)
    for exponent, label in ((3, '10⁻³'), (4, '10⁻⁴'), (5, '10⁻⁵'), (6, '10⁻⁶')):
        px = x(exponent)
        s.line(px, 529, px, 535, MUTED, 1)
        center(s, px, 558, label, 17, MUTED)
    s.line(x(3), y(30), x(6), y(60), TEAL, 3.5)
    for qv, error in pairs:
        px, py = x(-math.log10(error)), y(qv)
        s.circle(px, py, 6.5, TEAL, '#FFFFFF', 2)
        s.text(px+11, py+24, f'QV {qv}', 17, TEAL, weight=700)

    s.line(849, 612, 1515, 612, GRID)
    s.text(849, 650, 'k-mer 频谱（示意）', 21, INK, weight=700)
    s.text(1092, 650, '颜色表示组装拷贝数', 17, MUTED, weight=700)
    s.text(896, 689, '不同 k-mer 的数量', 17, MUTED)
    copy_curves = (
        ('0-copy Read-only Missing', GOLD, '6 4', ((30, 3.7, 30),)),
        ('1-copy', TEAL, None, ((30, 4.7, 134),)),
        ('2-copy', BLUE, None, ((60, 6.4, 104), (30, 2.9, 58))),
    )
    bx, by = 896, 836
    s.line(bx, 704, bx, by, MUTED, 1.3)
    s.line(bx, by, 1490, by, MUTED, 1.3)
    for legend_x, (label, color, dash, peaks) in zip((849, 1152, 1280), copy_curves):
        pts = [(bx+i, by-sum(height*math.exp(-.5*((i/7-mode)/sigma)**2)
                             for mode, sigma, height in peaks)) for i in range(0, 595, 3)]
        s.poly(pts, color, 3, stroke_dasharray=dash)
        key(s, legend_x, 917, label, color, dash)
    s.line(bx, by, bx, 747, CORAL, 4)
    for value in (0, 30, 60):
        px = bx + 7*value
        s.line(px, by, px, by+5, MUTED)
        center(s, px, 862, value, 17, MUTED)
    center(s, 1200, 890, '读段 k-mer multiplicity（出现次数） →', 18, MUTED)
    key(s, 849, 944, 'Only-in-assembly（读段次数为 0）', CORAL)
    s.text(1210, 944, '2-copy 次峰可提示组装冗余', 17, BLUE)
    s.text(849, 969, '教学情景：单套组装膨胀至 1.5×–2.0×，BUSCO 重复比例可超过 40%。', 17, MUTED)
    s.foot('N50 衡量连续性。基因空间、碱基准确度与结构分别结合 BUSCO、Merqury 和 Hi-C 接触图评估。')
    s.model(dict(length_unit='Mb', original=original, misjoin=misjoin, misjoined_contigs=[40, 30],
                 BUSCO=dict(complete=['single-copy', 'duplicated'], other=['fragmented', 'missing']),
                 Merqury=dict(formula='QV=-10*log10(P_err)', points=[dict(QV=qv, P_err=e) for qv, e in pairs],
                              spectrum=dict(schematic=True, x_axis='read k-mer multiplicity',
                                            color_encodes='assembly copy number',
                                            read_multiplicity_only_in_assembly=0,
                                            abnormal='excess 2-copy near the 1-copy peak',
                                            copy_curves=[dict(assembly_copies=copies, label=label, color=color,
                                                              peaks=[dict(read_multiplicity=mode, sigma=sigma,
                                                                          height=height)
                                                                     for mode, sigma, height in peaks])
                                                         for copies, (label, color, _, peaks) in enumerate(copy_curves)]),
                              haplotig_example=dict(example_type='teaching', size_multiplier=[1.5, 2.0],
                                                    BUSCO_duplicated_percent_gt=40))))
    return s.save()


FIGURES = (dp_alignment, blast_search, orthology_msa, bwt_search, assembly_graphs, assembly_qc)


def audit(paths, report):
    from validate_popgen_figures import audit_svg

    preview_dir = Path(tempfile.mkdtemp(prefix='evo-g12-preview-'))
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
    parser.add_argument('--audit', type=Path, help='render and audit all six SVGs and write a JSON report')
    args = parser.parse_args()
    paths = [figure() for figure in FIGURES]
    if args.audit:
        return 0 if audit(paths, args.audit) else 1
    for path in paths:
        print(path.name)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
