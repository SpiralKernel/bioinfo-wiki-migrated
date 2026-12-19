#!/usr/bin/env python3
"""Build the six teaching SVGs for Molecular Evolution chapters 05–06.

    /usr/bin/python3 scripts/plot_evo_g56.py --audit /tmp/evo-g56-audit.json
"""
from argparse import ArgumentParser
from fractions import Fraction
import json
import math
from pathlib import Path
import tempfile
import xml.etree.ElementTree as ET

from plot_omics_g12 import C, ROOT, SVG as OmicsSVG, axes, card, center, key, pair, table

OUT = ROOT / '06-序列比对组装与分子演化/assets'
TEAL, BLUE, CORAL, GOLD = (C[name] for name in ('teal', 'blue', 'coral', 'gold'))
INK, MUTED, GRID = (C[name] for name in ('ink', 'muted', 'grid'))
MINT, SKY, ROSE, SAND = '#E8F3F0', '#EBF1F7', '#F7ECE8', '#F6F0E3'
GREEN = C['green']


class SVG(OmicsSVG):
    def __init__(self, name, title, subtitle, left, right):
        super().__init__(name, title, subtitle, 1010)
        pair(self, 752, left, right)

    def save(self):
        ET.indent(self.root, space='  ')
        path = OUT / self.name
        ET.ElementTree(self.root).write(path, encoding='utf-8', xml_declaration=True)
        return path


def heading(s, x, y, label, color=INK):
    s.text(x, y, label, 22, color, weight=700)


def tree(s, nodes, edges, *, colors=None, width=3):
    """Draw a left-to-right rectangular tree from parent-child edges."""
    colors = colors or {}
    for parent, child in edges:
        px, py = nodes[parent]
        x, y = nodes[child]
        s.line(px, py, px, y, MUTED, width)
        s.line(px, y, x, y, colors.get(child, INK), width)


def tips(s, nodes, labels, colors=None):
    colors = colors or {}
    for tip, label in labels.items():
        x, y = nodes[tip]
        s.text(x + 12, y + 7, label, 19, colors.get(tip, INK), weight=700)


AB_CD = (('root', 'AB'), ('root', 'CD'), ('AB', 'A'), ('AB', 'B'), ('CD', 'C'), ('CD', 'D'))


def upgma_nj():
    s = SVG('06-05-upgma-nj-and-lba-trap.svg', '不等速分枝如何误导系统发育推断',
            '同一棵树可同时暴露两种陷阱：原始距离错聚短枝，趋同位点让长枝假聚。',
            ('距离法｜UPGMA 与 Neighbor-Joining', '从可加距离出发，比较原始距离与 NJ 校正距离'),
            ('长枝吸引｜Felsenstein 区域', '非姐妹长枝 A、D 的平行突变可产生同形性'))
    taxa = tuple('ABCD')
    lengths = {'AB': .5, 'CD': .5, 'A': 4, 'B': 1, 'C': 1, 'D': 4}
    parents = {child: parent for parent, child in AB_CD}
    central_edge = lengths['AB'] + lengths['CD']
    newick_clades = [f'({a}:{lengths[a]:g},{b}:{lengths[b]:g}):{lengths[parents[a]]:g}'
                     for a, b in ('AB', 'CD')]
    newick = f"({','.join(newick_clades)});"
    root_distances = {'root': 0}
    for parent, child in AB_CD:
        root_distances[child] = root_distances[parent] + lengths[child]
    y_positions = dict(root=385, AB=333, CD=437, A=307, B=359, C=411, D=463)
    branch_scale = 55
    nodes = {node: (106 + branch_scale*root_distances[node], y) for node, y in y_positions.items()}
    color = dict(A=BLUE, B=TEAL, C=TEAL, D=BLUE)
    heading(s, 85, 279, '给定真树｜横向长度为枝长')
    heading(s, 451, 279, f'同一真树｜无根内枝长 {central_edge:g}')
    tree(s, nodes, AB_CD, colors=color)
    tips(s, nodes, dict(zip(taxa, taxa)), color)
    for parent, child in AB_CD:
        center(s, (nodes[parent][0]+nodes[child][0])/2, nodes[child][1]-10, lengths[child], 16, MUTED)
    s.line(104, 493, 104+branch_scale, 493, MUTED, 2)
    s.text(116+branch_scale, 499, '1 枝长单位', 16, MUTED)

    distance = tuple(
        tuple(0 if a == b else lengths[a] + lengths[b] + (central_edge if parents[a] != parents[b] else 0)
              for b in taxa)
        for a in taxa
    )
    sums = tuple(map(sum, distance))
    q = [[None if i == j else (len(taxa)-2)*d-sums[i]-sums[j] for j, d in enumerate(row)]
         for i, row in enumerate(distance)]
    ab, bc = distance[0][1], distance[1][2]
    q_pairs = {'AB': q[0][1], 'CD': q[2][3], 'BC': q[1][2]}
    for j, taxon in enumerate(taxa):
        center(s, 478 + 54*j, 319, taxon, 18, MUTED, 700)
        center(s, 425, 356 + 41*j, taxon, 18, MUTED, 700)
    center(s, 723, 319, 'Rᵢ', 18, MUTED, 700)
    for i, row in enumerate(distance):
        for j, value in enumerate(row):
            strong = value == 3
            fill = ROSE if strong else MINT if value == 5 else C['pale']
            s.rect(453 + 54*j, 331 + 41*i, 50, 38, fill, r=5)
            center(s, 478 + 54*j, 356 + 41*i, f'{value:g}', 20, CORAL if strong else INK, 700 if strong else 400)
        center(s, 723, 356 + 41*i, f'{sums[i]:g}', 19, BLUE, 700)
    s.text(451, 510, f'd(B,C) = {bc:g} ＜ d(A,B) = d(C,D) = {ab:g}', 17, CORAL, weight=700)

    s.line(84, 535, 752, 535, GRID)
    card(s, 84, 557, 319, 116, ROSE, 'UPGMA｜按 d 贪心',
         (f'首轮最小 d(B,C) = {bc:g}', '错把 B、C 聚成姐妹群。'), CORAL)
    card(s, 421, 557, 331, 116, MINT, 'NJ｜按 Q 选邻居',
         (f"Q(A,B) = Q(C,D) = {q_pairs['AB']:g}".replace('-', '−'),
          f"Q(B,C) = {q_pairs['BC']:g}，排在其后。".replace('-', '−')))
    wrong = {'root': (105, 770), 'ABC': (156, 740), 'BC': (208, 722),
             'B': (263, 704), 'C': (263, 740), 'A': (263, 776), 'D': (263, 813)}
    wrong_edges = (('root', 'ABC'), ('root', 'D'), ('ABC', 'BC'), ('ABC', 'A'), ('BC', 'B'), ('BC', 'C'))
    tree(s, wrong, wrong_edges, colors=dict(B=CORAL, C=CORAL, BC=CORAL))
    tips(s, wrong, dict(zip(taxa, taxa)), dict(B=CORAL, C=CORAL))
    recovered = {'root': (461, 758), 'AB': (516, 720), 'CD': (516, 796),
                 **{tip: (580, 701+38*i) for i, tip in enumerate(taxa)}}
    tree(s, recovered, AB_CD, colors={node: TEAL for node in recovered})
    tips(s, recovered, dict(zip(taxa, taxa)))
    s.text(89, 847, f'真树 Newick  {newick}', 18, MUTED)
    s.text(89, 879, 'Qᵢⱼ = (4 − 2)dᵢⱼ − Rᵢ − Rⱼ；Rᵢ 为该行距离和。', 19, MUTED)

    heading(s, 846, 282, '同一真树｜长枝位于树的两端')
    lba_y = dict(root=408, AB=350, CD=466, A=321, B=379, C=437, D=495)
    lba_true = {node: (877 + 88*root_distances[node], y) for node, y in lba_y.items()}
    lba_colors = dict(A=CORAL, D=CORAL)
    tree(s, lba_true, AB_CD, colors=lba_colors)
    tips(s, lba_true, dict(zip(taxa, taxa)), lba_colors)
    for y in (321, 495):
        for x in (1143, 1205):
            s.line(x, y-7, x, y+7, CORAL, 3)
    key(s, 1276, 410, '平行突变', CORAL)

    s.line(845, 530, 1517, 530, GRID)
    left, right = 845, 1192
    heading(s, left, 566, 'MP / 过简替换模型', CORAL)
    heading(s, right, 566, '异质性模型与近缘外群', TEAL)
    s.text(left, 598, '趋同信号把 A、D 拉成假单系。', 18, INK)
    s.text(right, 598, '本示意中恢复 A–B 与 C–D。', 18, INK)
    for x, order, stroke in ((left, 'ADBC', CORAL), (right, 'ABCD', TEAL)):
        ns = {'root': (x+22, 699), 'AB': (x+79, 660), 'CD': (x+79, 738),
              **{tip: (x+162, 642+38*i) for i, tip in enumerate(order)}}
        tree(s, ns, AB_CD, colors={tip: stroke for tip in order[:2]} | {'AB': stroke})
        tips(s, ns, dict(zip(order, order)))
        if x == right:
            # Attach a nearby outgroup at the root of the ingroup.
            s.line(x+9, 699, x+22, 699, MUTED, 2)
            s.line(x+9, 699, x+9, 790, MUTED, 2)
            s.line(x+9, 790, x+162, 790, MUTED, 2, dash='6 4')
            s.text(x+174, 797, '近缘外群', 17, MUTED)
    card(s, 845, 819, 672, 69, SKY, '位点异质性建模：核酸 GTR+F+G4；蛋白质 C60 混合模型', (), BLUE)
    s.foot('根两侧各长 0.5，压去根后内枝长为 1。UPGMA 次轮并列，本图先并 A。NJ 恢复无根分割 AB | CD。')
    s.model(dict(taxa=taxa, true_newick=newick, branch_lengths=lengths, central_edge_length=central_edge,
                 distance_matrix=distance, row_sums=sums, q_matrix=q,
                 q_formula='(n-2)*d_ij-R_i-R_j', q_pairs=q_pairs,
                 upgma=dict(first_merge='BC', minimum_distance=bc, next_tie=['A', 'D'],
                            illustrated_topology='(((B,C),A),D);'),
                 nj=dict(unrooted_split='AB|CD', displayed_topology='((A,B),(C,D));'),
                 lba=dict(long_branches=['A', 'D'], false_split='AD|BC', recovered_split='AB|CD',
                          nucleotide_model='GTR+F+G4', protein_mixture='C60', outgroup='nearby')))
    return s.save()


def ml_dating():
    s = SVG('06-05-ml-models-ufboot-and-dating.svg', '最大似然建树的模型、支持率与定年',
            '替换模型解释序列变异；支持率衡量分支证据；绝对年代还需化石校准。',
            ('IQ-TREE｜模型筛选与支持率', '先拟合替换模型，再按经验参考值解读分支支持率'),
            ('MCMCTree｜校准与有效先验', '同一节点的年龄边际密度，教学曲线'))
    models = ('JC69', 'K80', 'HKY85', 'GTR')
    features = ('等频等速', '转换 / 颠换', '不等碱基频率', '6 类可逆交换率')
    for i, (model, feature) in enumerate(zip(models, features)):
        x = 84 + 170*i
        s.rect(x, 265, 154, 84, MINT if i == 3 else SKY, r=10)
        center(s, x+77, 299, model, 23, TEAL if i == 3 else BLUE, 700)
        center(s, x+77, 328, feature, 17, INK)
        if i < 3:
            s.line(x+156, 307, x+166, 307, MUTED, 1.5, arrow=True)
    card(s, 84, 369, 670, 111, SKY, 'ModelFinder Plus（-m MFP，按 BIC）',
         ('+G4：Gamma 四档；+R：FreeRate；+I：不变位点。',
          '分区数据可分别挑选替换模型与速率异质性项。'), BLUE)

    heading(s, 84, 525, '支持率（%）')
    lo, hi = 60, 100
    x = lambda value: 276 + 457 * (value-lo)/(hi-lo)
    support_rows = (('传统 FBP', 588, 70, 80, GOLD, SAND),
                    ('UFBoot2', 662, 95, None, TEAL, MINT),
                    ('SH-aLRT', 736, 80, None, BLUE, SKY))
    for label, y, threshold, upper, color, pale in support_rows:
        s.text(85, y+7, label, 20, color, weight=700)
        s.rect(x(lo), y-8, x(hi)-x(lo), 16, C['pale'], r=3)
        end = x(upper if upper is not None else hi)
        s.rect(x(threshold), y-8, end-x(threshold), 16, color if upper else pale, r=3)
        s.line(x(threshold), y-10, x(threshold), y+10, color, 2)
        value = f'{threshold}–{upper} 常用参考' if upper else f'≥ {threshold} 经验参考'
        s.text(x(threshold)-4 if upper else x(hi), y-19, value, 17, color,
               'start' if upper else 'end', 700)
    for val in (60, 70, 80, 90, 100):
        s.line(x(val), 752, x(val), 758, MUTED)
        center(s, x(val), 780, val, 16, MUTED)
    s.circle(x(82), 662, 7, CORAL, '#FFFFFF', 2)
    s.text(x(82), 695, '82% 低于参考值', 17, CORAL, 'middle', 700)
    card(s, 84, 801, 670, 87, MINT, '经验参考 · UFBoot ≥ 95% 且 SH-aLRT ≥ 80%',
         ('IQ-TREE 2：-B 1000  --alrt 1000',))

    card(s, 845, 263, 672, 108, SAND, '枝长（替换 / 位点）＝ 速率 × 时间',
         ('化石校准提供最小 / 最大年代约束；弛豫钟估计绝对年龄。',
          'clock = 2：独立速率；clock = 3：自相关速率。'), GOLD)
    age_min, age_max = 20, 120
    xt, yt = axes(s, 910, 434, 575, 238, (20, 40, 60, 80, 100, 120), (0, .02, .04, .06),
                  age_max, .075, '节点年龄（Mya）', '密度（Mya⁻¹）', xmin=age_min)
    distributions = ((0, 62, 15, BLUE, '8 6'), (1, 66, 6, TEAL, None))
    for _, mu, sigma, col, dash in distributions:
        ages = [age_min+(age_max-age_min)*i/300 for i in range(301)]
        s.poly([(xt(age), yt(math.exp(-.5*((age-mu)/sigma)**2)/(sigma*math.sqrt(2*math.pi))))
                for age in ages], col, 3.5, stroke_dasharray=dash)
    key(s, 860, 775, 'usedata = 0  有效先验', BLUE, '8 6')
    key(s, 1152, 775, 'usedata = 1  精确似然后验示例', TEAL)
    card(s, 845, 801, 672, 87, SAND, '近乎重合时，检查序列对该节点的增量信息',
         ('有效先验由化石约束、拓扑及其他先验共同决定。',), GOLD)
    s.foot('传统自举和两个 IQ-TREE 指标均标示经验参考值。右图为正态密度示意，年龄与宽度均为教学设定。')
    s.model(dict(nucleotide_model_order=models, rate_models={'G4': 4, 'R': 'FreeRate', 'I': 'invariant sites'},
                 model_finder=dict(option='-m MFP', criterion='BIC', partitions_supported=True),
                 support_percent=dict(FBP_reference=[70, 80], UFBoot_reference_gte=95, SH_aLRT_reference_gte=80,
                                      reference_type='empirical',
                                      UFBoot_example=82, UFBoot_replicates=1000, SH_aLRT_replicates=1000),
                 dating=dict(program='MCMCTree', branch_length='rate*time', calibration='fossil age bounds',
                             clock={'2': 'independent', '3': 'autocorrelated'},
                             age_axis_Mya=[age_min, age_max], visual_model='normal density, schematic',
                             distributions=[dict(usedata=mode, mean_Mya=mu, sd_Mya=sigma,
                                                 likelihood='off' if mode == 0 else 'exact')
                                            for mode, mu, sigma, _, _ in distributions])))
    return s.save()


def ils_astral():
    s = SVG('06-05-ils-concatenation-vs-astral.svg', '短内枝、基因树冲突与物种树推断',
            '快速辐射使许多谱系在祖先种群中才共祖；自举支持率与基因树一致性回答不同问题。',
            ('三物种 MSC｜基因树理论概率', 't = ΔT / (2Nₑ)；ΔT 以世代计，Nₑ 为祖先有效群体大小'),
            ('四物种以上｜独立教学例', '同一分支的三种支持量，分别使用各自的分母或重采样单位'))
    # Draw population tubes first, followed by a possible deep genealogy inside them.
    pop = ('M 102 372 H 223 V 326 H 300 V 304 H 401',
           'M 300 326 V 350 H 401', 'M 223 372 V 430 H 401')
    for part in pop:
        s.path(part, '#C7DEDF', 42)
    for part in pop:
        s.path(part, SKY, 36)
    s.path('M 119 372 H 175 C 197 372 203 317 248 317 C 290 317 300 304 321 304 H 401', TEAL, 3.5)
    s.path('M 175 372 C 197 372 199 426 233 426 H 401', TEAL, 3.5)
    # B joins the already coalesced AC lineage deeper in the ancestral population.
    s.path('M 143 372 C 176 371 181 334 210 334 H 263 Q 284 334 303 349 H 401', CORAL, 3.5)
    for x in (143, 175):
        s.circle(x, 372, 4, INK)
    for y, tip in ((304, 'A'), (350, 'B'), (430, 'C')):
        s.text(430, y+7, tip, 20, INK, weight=700)
    s.text(87, 278, '物种树 ((A,B),C)', 21, BLUE, weight=700)
    s.line(223, 383, 223, 474, MUTED, 1.5, dash='4 5')
    s.line(300, 375, 300, 474, MUTED, 1.5, dash='4 5')
    s.line(223, 474, 300, 474, MUTED, 1.5)
    center(s, 261, 505, '短内枝 ΔT', 17, MUTED)
    s.text(86, 524, '彩线示意一棵冲突基因树 (AC)B', 16, MUTED)
    t = math.log(40/39)
    discordant = math.exp(-t)/3
    prob = (1-2*discordant, discordant, discordant)
    topologies = ('((A,B),C)', '((A,C),B)', '((B,C),A)')
    for i, (topology, p, col) in enumerate(zip(topologies, prob, (TEAL, CORAL, CORAL))):
        y = 305 + i*62
        s.text(469, y, topology, 18, col, weight=700)
        s.rect(567, y-15, p*353, 17, col, r=3)
        s.text(701, y+1, f'{100*p:g}%', 19, col, weight=700)
    s.text(469, 487, 'P(匹配) = 1 − ⅔e⁻ᵗ', 19, TEAL)
    s.text(469, 517, 'P(各冲突) = ⅓e⁻ᵗ', 19, CORAL)

    s.line(84, 546, 753, 546, GRID)
    card(s, 84, 562, 669, 124, ROSE, '四物种以上可出现异常区',
         ('以四物种不对称树为例，深内枝 x、浅内枝 y 满足 y < a(x)。',
          '异常区内，有根冲突基因树可比匹配树更常见。'), CORAL)
    card(s, 84, 704, 669, 127, MINT, 'ASTRAL → 汇总基因树中的无根四分体',
         ('加第四个类群 O：比较 AB | CO、AC | BO、BC | AO。',
          '在多物种共祖模型下，以全局四分体得分估计物种树。'))
    s.text(85, 872, f'三物种示例 t ≈ {t:.4f}。内枝越短，三个理论概率越接近 ⅓。', 18, MUTED)

    s.text(846, 285, '本例 gCF = 35%，与左图 35% 同数纯属巧合。', 20, CORAL, weight=700)
    measures = (('UFBoot', 100, BLUE, '自举重采样中恢复该分支的频率'),
                ('gCF', 35, TEAL, '可判定基因树中支持该分支的比例'),
                ('sCF', 38, GOLD, '抽样四分体中可判定位点的一致性'))
    x0, bar_width = 1001, 448
    for i, (label, value, color, explanation) in enumerate(measures):
        y = 320+i*104
        s.text(846, y+7, label, 22, color, weight=700)
        s.rect(x0, y-11, bar_width, 22, C['pale'], r=4)
        s.rect(x0, y-11, bar_width*value/100, 22, color, r=4)
        s.text(1515, y+7, f'{value}%', 20, color, 'end', 700)
        s.text(x0, y+39, explanation, 18, MUTED)
    for value in (0, 25, 50, 75, 100):
        xp = x0 + bar_width*value/100
        s.line(xp, 581, xp, 587, MUTED)
        center(s, xp, 612, value, 16, MUTED)
    card(s, 845, 642, 672, 109, SAND, '高自举、低一致性：检查快速辐射与 ILS',
         ('同时检查基因树估计误差与其他冲突来源。', 'sCF ≈ ⅓ 表示对三种分割的位点支持接近均分。'), GOLD)
    card(s, 845, 773, 672, 114, SKY, 'ASTRAL 输入前先折叠极低支持分支',
         ('示例阈值：单基因树自举支持 ≤ 10%。',
          '保留多分叉，再汇总跨基因的四分体信号。'), BLUE)
    s.foot('三物种 MSC 中，t > 0 时匹配树概率最高。某些多物种情形下，串联也可能给错误拓扑很高的自举支持。')
    s.model(dict(three_taxa=dict(species_tree='((A,B),C);', genealogies=topologies, probabilities=prob,
                                coalescent_length=t, coalescent_units='generations/(2*Ne)',
                                matching_probability='1-(2/3)*exp(-t)',
                                each_discordant_probability='exp(-t)/3', anomaly_zone=False),
                 anomaly_zone=dict(minimum_taxa=4, four_taxon_species_tree='(((A,B),C),D);',
                                   four_taxon_condition='y < a(x)',
                                   x='deeper internode', y='shallower internode',
                                   definition='a discordant rooted gene tree is more probable than the matching tree'),
                 astral=dict(quartets=['AB|CO', 'AC|BO', 'BC|AO'], expected_split='AB|CO',
                             collapse_bootstrap_lte_percent=10),
                 branch_example_percent=dict(UFBoot=100, gCF=35, sCF=38),
                 branch_example_context=dict(minimum_taxa=4, teaching=True, independent_of_three_taxon_msc=True,
                                             equal_35_percent_values_are_coincidental=True)))
    return s.save()


def dnds():
    s = SVG('06-06-dnds-nei-gojobori-and-omega.svg', '从密码子简并性到 dN/dS',
            '先按邻近突变求同义 / 非同义位点，再校正物种间差率并解释选择压力。',
            ('Nei–Gojobori｜同义位点计数', '逐位枚举 3 个单碱基替换；绿色为同义，灰色为非同义'),
            ('ω 的解读｜选择方向与尺度', '物种间固定差异；全基因与少数位点可处于不同选择压力下'))
    # Each tuple lists the three alternatives at one position, with synonymous
    # neighbors first. All nine alternatives are sense codons for these examples.
    neighbors = {
        'ATG': (('CTG', 'GTG', 'TTG'), ('AAG', 'ACG', 'AGG'), ('ATA', 'ATC', 'ATT')),
        'TTT': (('ATT', 'CTT', 'GTT'), ('TAT', 'TCT', 'TGT'), ('TTC', 'TTA', 'TTG')),
        'CTG': (('TTG', 'ATG', 'GTG'), ('CAG', 'CCG', 'CGG'), ('CTA', 'CTC', 'CTT')),
    }
    amino_acids = dict(ATG='Met', TTT='Phe', CTG='Leu')
    synonyms = dict(ATG=set(), TTT={'TTC'}, CTG={'TTG', 'CTA', 'CTC', 'CTT'})
    codons = {}
    for j, label in enumerate(('密码子', '第 1 位', '第 2 位', '第 3 位', 'S / N')):
        center(s, (135, 259, 398, 537, 682)[j], 282, label, 18, MUTED, 700)
    for i, (codon, by_position) in enumerate(neighbors.items()):
        y = 299+i*82
        s.rect(84, y, 670, 74, '#F2F6F7' if i % 2 == 0 else '#FAFCFC', r=7)
        center(s, 135, y+31, codon, 23, BLUE, 700)
        center(s, 135, y+57, amino_acids[codon], 17, MUTED)
        contributions = []
        for j, alternatives in enumerate(by_position):
            col_start = 218+139*j
            synonymous_count = 0
            for k, alt in enumerate(alternatives):
                synonymous = alt in synonyms[codon]
                synonymous_count += synonymous
                if synonymous:
                    s.rect(col_start+40*k-1, y+9, 40, 27, MINT, r=4)
                center(s, col_start+19+40*k, y+29, alt, 15, TEAL if synonymous else MUTED,
                       700 if synonymous else 400)
            contributions.append(Fraction(synonymous_count, 3))
            center(s, col_start+59, y+59, f'{synonymous_count}/3', 17, TEAL if synonymous_count else MUTED)
        ss, ns = sum(contributions), 3 - sum(contributions)
        center(s, 682, y+45, f'{ss} / {ns}', 20, TEAL, 700)
        codons[codon] = dict(amino_acid=amino_acids[codon], neighbors=by_position,
                             synonymous_neighbors=sorted(synonyms[codon]),
                             S_by_position=list(map(str, contributions)), S=str(ss), N=str(ns))

    heading(s, 85, 580, '全序列算例｜Jukes–Cantor 多重命中校正')
    s.text(85, 614, '对 S、N 分别应用  d = −¾ ln(1 − 4p/3)', 20, MUTED)
    sites, differences = (200, 700), (40, 14)
    p = tuple(d / n for d, n in zip(differences, sites))
    ds, dn = corrected = tuple(-.75*math.log1p(-4*value/3) for value in p)
    omega = dn/ds
    table(s, (84, 189, 335, 456, 604, 754), 639, 45,
          ('类别', '有效位点', '观察差数', '表观差率 p', '校正距离 d'),
          [(label, n, d, f'{value:.2f}', f'{correction:.4f}')
           for label, n, d, value, correction in zip(('S', 'N'), sites, differences, p, corrected)])
    card(s, 84, 798, 670, 89, MINT, f'ω = dN / dS = {omega:.4f}｜强纯化选择',
         ('比值用未舍入的校正距离计算。',))

    heading(s, 846, 281, '物种间 ω 的三个区间')
    x0, x1, x2 = 864, 1174, 1484
    s.rect(x0, 329, x1-x0, 13, TEAL, r=1)
    s.rect(x1, 329, x2-x1, 13, CORAL, r=1)
    s.line(x2, 335.5, 1500, 335.5, CORAL, 2, arrow=True)
    s.line(x1, 312, x1, 356, BLUE, 3)
    s.circle(x1, 335.5, 7, BLUE, '#FFFFFF', 2)
    for pos, formula, label, color in ((1019, 'ω < 1', '纯化选择', TEAL),
                                      (1174, 'ω = 1', '中性演化', BLUE),
                                      (1329, 'ω > 1', '正选择', CORAL)):
        center(s, pos, 385, formula, 22, color, 700)
        center(s, pos, 417, label, 19, INK)
    s.text(864, 319, '0', 16, MUTED)

    heading(s, 846, 478, '500 aa 中少数位点的信号可被全长均值掩盖')
    # Equal-weight mean of site omegas for the teaching example, not an ML fit.
    partitions = ((495, .05), (5, 5))
    weighted = sum(n*value for n, value in partitions)/sum(n for n, _ in partitions)
    for x, count, rate, fill, color in ((846, 495, .05, MINT, TEAL), (1184, 5, 5, ROSE, CORAL)):
        s.rect(x, 497, 330, 56, fill, r=8)
        center(s, x+165, 532, f'{count} 位点｜ω = {rate:g}', 20, color, 700)
    s.text(847, 595, f'位点 ω 的算术均值 ≈ {weighted:.2f}；枝–位点模型可检验少数位点。', 18, MUTED)

    card(s, 845, 644, 672, 219, ROSE, '群内 SNP 与种间固定分歧使用不同统计量',
         ('群内 SNP 仍在分离，直接套用种间 dN/dS > 1 会误导。',
          'Kryazhimskiy & Plotkin (2008)：群内比例与选择强度可非单调。',
          'Tajima’s D 检查群内频谱；McDonald–Kreitman 检验',
          '联合比较群内多态与物种间固定差异。'), CORAL)
    s.foot('密码子算例采用标准遗传密码。右侧算术均值用于说明稀释效应，与似然模型拟合的全长 ω 属于不同统计量。')
    s.model(dict(genetic_code='standard', codons=codons, S_sites=sites[0], N_sites=sites[1],
                 S_d=differences[0], N_d=differences[1], pS=p[0], pN=p[1],
                 correction='-0.75*ln(1-4*p/3)', dS=round(ds, 4), dN=round(dn, 4), omega=round(omega, 4),
                 unrounded=dict(dS=ds, dN=dn, omega=omega),
                 selection_threshold=1, regimes={'lt': 'purifying', 'eq': 'neutral', 'gt': 'positive'},
                 site_average_example=dict(site_counts=[n for n, _ in partitions],
                                           site_omega=[value for _, value in partitions], arithmetic_mean=weighted),
                 population_boundary=dict(reference='Kryazhimskiy & Plotkin (2008)',
                                          alternatives=['Tajima’s D', 'McDonald–Kreitman'])))
    return s.save()


def branch_site():
    s = SVG('06-06-paml-branch-site-and-msa-trap.svg', '枝–位点检验的正选择信号与比对假象',
            '同一前景枝做零模型与备择模型对照；候选位点的解释取决于密码子同源性。',
            ('PAML codeml｜枝–位点 Model A', 'model = 2，NSsites = 2；#1 标记目标前景枝'),
            ('MSA 错位｜一个 gap，七处假替换', '两种对齐使用相同的未加 gap 序列；按密码子列比较'))
    nodes = {'root': (105, 400), 'AB': (183, 345), 'A': (338, 310), 'B': (338, 380), 'C': (338, 451)}
    edges = (('root', 'AB'), ('root', 'C'), ('AB', 'A'), ('AB', 'B'))
    tree(s, nodes, edges, colors=dict(A=TEAL), width=4)
    tips(s, nodes, dict(A='A #1', B='B', C='C'), dict(A=TEAL))
    key(s, 92, 493, '前景枝 #1', TEAL)
    key(s, 254, 493, '背景枝', INK)
    card(s, 448, 266, 305, 104, SKY, 'H₀｜零模型', ('fix_omega = 1，omega = 1', '前景目标位点类 ω₂ 固定为 1。'), BLUE)
    card(s, 448, 388, 305, 104, MINT, 'H₁｜备择模型', ('fix_omega = 0', '前景目标位点类估计 ω₂ ≥ 1。'))
    table(s, (84, 208, 345, 524, 753), 518, 36,
          ('位点类', '0 / 1', '2a', '2b'),
          [('背景', 'ω₀ / 1', 'ω₀', '1'), ('前景 #1', 'ω₀ / 1', 'ω₂', 'ω₂')])
    card(s, 84, 646, 669, 111, SKY, '边界 LRT：2Δℓ = 2[ℓ(H₁) − ℓ(H₀)]',
         ('零分布：0.5 χ²₀ + 0.5 χ²₁；全基因扫描做 BH-FDR。',
          '如 q < 0.05，再审阅 BEB 后验 > 0.95 的候选位点。'), BLUE)
    card(s, 84, 777, 669, 109, SAND, '分支均值 ω₁ = 0.45 ＞ ω₀ = 0.12：提示约束放松',
         ('两者均低于 1；用 HyPhy RELAX 检验 K < 1（放松）。',
          'K > 1 表示选择强度增强。'), GOLD)

    ref = 'ATG GAC TTC CCA AAG GTT ACT CAA GGC TAC TGG'.split()
    gap = '---'
    shifted_column, corrected_column = 9, 2
    query_ungapped = ref[:1] + ref[2:]
    shifted = query_ungapped[:shifted_column-1] + [gap] + query_ungapped[shifted_column-1:]
    corrected = query_ungapped[:corrected_column-1] + [gap] + query_ungapped[corrected_column-1:]
    false_columns = [i for i, (a, b) in enumerate(zip(ref, shifted), 1) if b != gap and a != b]
    cell_x, step = 952, 50
    for y, title, query, error in ((279, '① 错放 gap｜同源密码子错开一列', shifted, True),
                                    (508, '② 蛋白指导回映｜gap 放回缺失列', corrected, False)):
        heading(s, 845, y, title, CORAL if error else TEAL)
        for i in range(len(ref)):
            center(s, cell_x+step*i+23, y+41, i+1, 15, MUTED)
        for row, (label, sequence) in enumerate((('参考', ref), ('查询', query))):
            top = y+55+48*row
            s.text(847, top+26, label, 19, MUTED)
            for i, codon in enumerate(sequence, 1):
                x = cell_x+step*(i-1)
                color = CORAL if error and i in false_columns else (
                    GOLD if query[i-1] == gap else TEAL if not error else MUTED)
                fill = {CORAL: ROSE, GOLD: SAND, TEAL: MINT, MUTED: SKY}[color]
                s.rect(x, top, 46, 39, fill, r=5)
                center(s, x+23, top+26, codon, 17, color, 700)
        if error:
            first, last = false_columns[0], false_columns[-1]
            start, end = cell_x+(first-1)*step, cell_x+(last-1)*step+46
            s.line(start, y+151, end, y+151, CORAL, 1.5)
            for x in (start, end):
                s.line(x, y+146, x, y+151, CORAL, 1.5)
            center(s, (start+end)/2, y+180,
                   f'第 {first}–{last} 列：{len(false_columns)} 个假非同义差异', 18, CORAL, 700)
        else:
            s.text(847, y+181, '校正后，其余 10 个可比密码子在本例中全部一致。', 19, TEAL)
    card(s, 845, 728, 672, 156, ROSE, '错位可推高 ω（正文例 8.0）并制造 BEB 假阳性',
         ('先用 MAFFT 对齐蛋白，再用 PAL2NAL 回映密码子。',
          '目视审阅 gap、移码、内部终止和预测截断。',
          'BEB 后验依赖输入比对与所拟合的模型。'), CORAL)
    s.foot('片段示意中只有 gap 位置变动。ω = 8.0 是错位风险示例值，来自独立教学情景。')
    s.model(dict(codeml=dict(model=2, NSsites=2, foreground='A #1',
                             null=dict(fix_omega=1, omega=1), alternative=dict(fix_omega=0, omega2_min=1),
                             site_classes={'0': ['omega0', 'omega0'], '1': [1, 1],
                                           '2a': ['omega0', 'omega2'], '2b': [1, 'omega2']},
                             LRT='2*(ell_alt-ell_null)', boundary_chisq_weights={'0': .5, '1': .5},
                             correction='BH-FDR', q_threshold=.05, BEB_example_threshold=.95),
                 relax=dict(background_omega=.12, foreground_omega=.45, relaxation_K_lt=1,
                            intensification_K_gt=1),
                 alignment=dict(reference=ref, shifted=shifted, corrected=corrected,
                                shifted_gap_column=shifted_column, corrected_gap_column=corrected_column,
                                false_nonsynonymous_columns=false_columns,
                                false_nonsynonymous_count=len(false_columns),
                                illustrative_artifact_omega=8.0, omega_estimated_from_fragment=False,
                                protein_guided_workflow=['MAFFT', 'PAL2NAL', 'manual review'])))
    return s.save()


def cafe():
    s = SVG('06-06-cafe5-gene-family-evolution.svg', 'CAFE5 用定年树推断基因家族生灭',
            '沿时间尺度估计家族拷贝数变化；异常家族与观测误差都可能改变显著性判断。',
            ('超度量树｜重建祖先拷贝数', '教学家族：所有现生叶尖同为 0 Mya；枝长以百万年计'),
            ('估计 λ｜过滤异常家族与建模漏注', '输入为直系同源组的物种拷贝数表，以及定年物种树'))
    age = dict(root=60, AB=36, CD=24, A=0, B=0, C=0, D=0)
    count = dict(root=8, AB=8, CD=8, A=16, B=8, C=3, D=8)
    axis_start, axis_end = 125, 630
    at_age = lambda value: axis_start+(axis_end-axis_start)*(60-value)/60
    y = dict(root=472, AB=369, CD=575, A=318, B=420, C=524, D=626)
    nodes = {node: (at_age(value), y[node]) for node, value in age.items()}
    tree(s, nodes, AB_CD, colors=dict(A=GREEN, C=CORAL), width=4)
    for name, label in (('root', '根部'), ('AB', '祖先 AB'), ('CD', '祖先 CD')):
        x, yy = nodes[name]
        s.circle(x, yy, 7, BLUE, '#FFFFFF', 2)
        s.text(x+14, yy+7, f'{label} · {count[name]}', 19, BLUE, weight=700)
    for tip in 'ABCD':
        color = {'A': GREEN, 'C': CORAL}.get(tip, INK)
        xp, yp = nodes[tip]
        s.circle(xp, yp, 6, color, '#FFFFFF', 2)
        s.text(xp+18, yp+7, f'{tip} · {count[tip]}', 20, color, weight=700)
    changes = {tip: count[tip]-count[parent] for parent, tip in (('AB', 'A'), ('CD', 'C'))}
    for tip, x, color, label in (('A', 485, GREEN, '显著扩张'), ('C', 485, CORAL, '显著收缩')):
        delta = f'{changes[tip]:+d}'.replace('-', '−')
        s.text(x, y[tip]-20, f'{label} {delta}*', 22, color, weight=700)
    for value in (60, 45, 30, 15, 0):
        x = at_age(value)
        s.line(x, 688, x, 696, MUTED, 1.5)
        center(s, x, 721, value, 17, MUTED)
    s.line(axis_start, 688, axis_end, 688, MUTED, 1.5)
    center(s, 377.5, 754, '距今时间（Mya）', 19, MUTED)
    card(s, 84, 787, 670, 115, SKY, '定年树提供生灭过程的时间尺度',
         ('ML 树的替换枝长须先校准为时间，并检验超度量性。',
          '* 在图示定年树与假设拷贝数下，示意分支检验判为显著。'), BLUE)

    card(s, 845, 263, 672, 108, SKY, 'λ 量化基因获得 / 丢失的背景速率',
         ('-k 3：用 3 个离散 Gamma 速率档拟合家族间异质性。',
          '先用质控后的家族估背景速率，再评估候选家族。'), BLUE)
    table(s, (845, 1081, 1184, 1294, 1404, 1517), 396, 41,
          ('示例拷贝数', 'A', 'B', 'C', 'D'),
          [('基础家族', 16, 8, 3, 8), ('极端家族', 120, 0, 0, 0)])
    s.rect(845, 538, 327, 118, ROSE, r=11)
    s.rect(1190, 538, 327, 118, MINT, r=11)
    heading(s, 864, 571, '未过滤｜带入 120 拷贝', CORAL)
    s.text(864, 601, '极端转移可拉偏背景 λ，', 18, INK)
    s.text(864, 629, '并使全局家族 P 值失真。', 18, INK)
    heading(s, 1209, 571, '过滤后｜估计背景 λ', TEAL)
    max_copy_cutoff = 100
    exclusion_rule = f'max_copy > {max_copy_cutoff}'
    s.text(1209, 601, f'剔除条件  {exclusion_rule}', 18, INK)
    s.text(1209, 629, '单独核查极端家族的质量。', 18, INK)
    card(s, 845, 675, 672, 71, SAND, '-e｜引入拷贝数观测误差模型 ε', (), GOLD)
    for x, value, note, fill, color in ((845, '8 拷贝', '潜在真实数', SKY, BLUE),
                                       (1086, '漏注 1', '草图组装示意', SAND, GOLD),
                                       (1327, '7 拷贝', '输入观测数', ROSE, CORAL)):
        s.rect(x, 758, 190, 74, fill, r=8)
        center(s, x+95, 789, value, 22, color, 700)
        center(s, x+95, 815, note, 16, MUTED)
        if x < 1327:
            s.line(x+196, 795, x+234, 795, MUTED, 1.5, arrow=True)
    s.text(845, 875, '在似然中允许少量计数偏差，降低把漏注判为收缩的风险。', 19, INK)
    s.foot('显著性还取决于拟合的生灭模型和检验。max_copy 为家族在各物种中的最大拷贝数，剔除条件用于本例估计背景速率。')
    s.model(dict(time_tree_newick='((A:36,B:36):24,(C:24,D:24):36);', time_unit='Mya',
                 age_Mya=age, copies=count, edges=AB_CD, root_to_tip_Mya=60,
                 branch_length_Myr={child: age[parent]-age[child] for parent, child in AB_CD},
                 significant_branches={tip: dict(change=delta, illustrative=True)
                                       for tip, delta in changes.items()},
                 significance_context='hypothetical test outcomes under the illustrated dated tree and copy counts',
                 lambda_model='birth and death rate', gamma=dict(flag='-k', categories=3),
                 filtering=dict(stage='background lambda estimation', exclusion_rule=exclusion_rule,
                                max_copy_definition='maximum copy count across species',
                                extreme_family=dict(A=120, B=0, C=0, D=0)),
                 error_model=dict(flag='-e', parameter='epsilon', observation_example=dict(
                     true_count=8, missing_count=1, observed_count=7))))
    return s.save()


FIGURES = (upgma_nj, ml_dating, ils_astral, dnds, branch_site, cafe)
ISSUES = ('text_collisions', 'text_graphic_collisions', 'outside_canvas', 'graphics_outside_canvas')


def audit(paths, report):
    from validate_popgen_figures import audit_svg

    preview_dir = Path(tempfile.mkdtemp(prefix='evo-g56-preview-'))
    results = [audit_svg(path, ET.parse(path).getroot(), preview_dir=preview_dir) for path in paths]
    payload = dict(render_engine='librsvg / Pango', preview_dir=str(preview_dir), figures=results)
    report.write_text(json.dumps(payload, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    for result in results:
        counts = ' '.join(f'{name}={len(result[name])}' for name in ISSUES)
        print(f"{result['file']} xml_valid={result['xml_valid']} {counts}")
    return all(result['xml_valid'] and not any(result[name] for name in ISSUES) for result in results)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--audit', type=Path, help='render and audit all six SVGs, writing a JSON report')
    args = parser.parse_args()
    paths = [plot() for plot in FIGURES]
    if args.audit:
        return 0 if audit(paths, args.audit) else 1
    for path in paths:
        print(path.name)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
