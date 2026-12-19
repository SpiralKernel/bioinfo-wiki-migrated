#!/usr/bin/env python3
"""Build the six teaching SVGs for regulation and causal inference chapters 05–06.

Run and render the geometry audit with:
    /usr/bin/python3 scripts/plot_reg_g56.py --audit /tmp/reg-g56-audit.json
"""
from argparse import ArgumentParser
from fractions import Fraction
import json
import math
from pathlib import Path
import tempfile
import xml.etree.ElementTree as ET

from plot_omics_g12 import C, ROOT, SVG as OmicsSVG, axes, card, center, key, pair, table

OUT = ROOT / '07-转录调控网络剪接与因果推断/assets'
TEAL, BLUE, PURPLE, CORAL, GOLD, GREEN = (C[name] for name in
                                        ('teal', 'blue', 'purple', 'coral', 'gold', 'green'))
INK, MUTED, GRID = (C[name] for name in ('ink', 'muted', 'grid'))
MINT, SKY, LILAC, ROSE, SAND = '#E8F3F0', '#EBF1F7', '#F2EDF6', '#F7ECE8', '#F6F0E3'
WHITE = '#FFFFFF'


class SVG(OmicsSVG):
    def save(self):
        ET.indent(self.root, space='  ')
        path = OUT / self.name
        ET.ElementTree(self.root).write(path, encoding='utf-8', xml_declaration=True)
        return path


def box(s, x, y, width, height, label, fill, color=INK, *, size=20, stroke=None):
    """Draw a single-line node with a centered label."""
    s.rect(x, y, width, height, fill, stroke, r=9)
    center(s, x + width / 2, y + height / 2 + size * .33, label, size, color, 700)


def arrow(s, points, color=MUTED, *, width=2.5, dash=None):
    marker = {TEAL: 'arrTeal', CORAL: 'arrCoral'}.get(color, 'arrow')
    s.poly(points, color, width, stroke_dasharray=dash, marker_end=f'url(#{marker})')


def grn_chain(s, x, y, *, candidates):
    """Track the same toy edges before and after motif pruning."""
    node_x = [x + step for step in (0, 155, 310)]
    for left, right in zip(node_x, node_x[1:]):
        arrow(s, ((left + 114, y + 22), (right - 6, y + 22)), TEAL, width=2)
    for left, label in zip(node_x, ('TF1', 'TF2', 'Target')):
        box(s, left, y, 110, 44, label, WHITE, TEAL, stroke=TEAL)
    if candidates:
        s.path(f'M {x+56} {y-3} Q {x+211} {y-64} {x+360} {y-4}',
               CORAL, 2, stroke_dasharray='6 5', marker_end='url(#arrCoral)')
        for offset in (0, 155):
            arrow(s, ((x + 55 + offset, y + 48), (x + 100 + offset, y + 65)), CORAL,
                  width=1.8, dash='4 4')
            s.circle(x + 107 + offset, y + 68, 4, CORAL)
        key(s, x + 96, y + 92, '间接共表达候选边', CORAL, '6 5')
    else:
        key(s, x + 42, y + 75, '顺式基序支持的候选边', TEAL)


def scenic_pipeline():
    s = SVG('07-05-grnboost2-cistarget-scenic-pipeline.svg', 'pySCENIC 从共表达到细胞特异调控子',
            '先提取候选边，再用物种匹配的顺式基序剪枝，最后按细胞计算调控子活性。', 1015)
    box(s, 110, 152, 1380, 58, '输入  ·  scRNA 原始计数或温和过滤后的表达矩阵', C['pale'], size=22)
    for y1, y2 in ((215, 239), (429, 456), (655, 683)):
        arrow(s, ((800, y1), (800, y2)))

    card(s, 146, 245, 1308, 178, SKY, '01  GRNBoost2  ·  梯度提升决策树',
         ('用候选 TF 表达预测各靶基因的表达量。',
          '输出 TF → 靶基因的候选边及重要性权重。',
          '候选边包含级联引起的间接共表达。'), BLUE)
    grn_chain(s, 949, 319, candidates=True)

    card(s, 192, 462, 1216, 187, SAND, '02  cisTarget  ·  顺式基序剪枝',
         ('用同物种 Feather 排名库，搜索窗口与建库一致。',
          '窗口示例：TSS ±10 kb，或上游 500 bp / 下游 100 bp。',
          '按 NES > 3.0 筛选富集基序，优先保留 leading-edge 候选基因。'), GOLD)
    grn_chain(s, 901, 518, candidates=False)
    center(s, 1111, 622, '产出 Regulon（TF + 基序支持的靶基因）', 18, TEAL, 700)

    card(s, 239, 689, 1122, 207, MINT, '03  AUCell  ·  按单细胞计算活性',
         ('按每个细胞内的基因表达排序，',
          '用顶部排名恢复曲线对 Regulon 打分。',
          '用 RSS 跨细胞类型筛选特异调控子。'))
    for x, label, color in ((712, 'Regulon', TEAL), (908, 'AUCell', BLUE), (1104, 'RSS', PURPLE)):
        box(s, x, 760, 155, 53, label, WHITE, color)
    for x in (872, 1068):
        arrow(s, ((x, 786), (x + 31, 786)))
    center(s, 985, 855, '靶基因集 → 细胞活性矩阵 → 亚群特异性', 18, MUTED)

    s.foot('基序支持用于优先筛选候选直接靶基因；位点占据和功能效应仍需验证。')
    s.model(dict(schematic=True, method='pySCENIC', input='scRNA raw or gently filtered counts',
                 stages=[
                     dict(method='GRNBoost2', model='gradient boosted trees',
                          motif_supported_example=[['TF1', 'TF2'], ['TF2', 'Target']],
                          indirect_candidate=['TF1', 'Target'], output='TF–target importance'),
                     dict(method='cisTarget', database='species-matched Feather rankings',
                          tss_flank_kb=10, promoter_example_bp=dict(upstream=500, downstream=100),
                          window_matches_database=True, NES=dict(operator='>', threshold=3.0),
                          prioritized_targets='leading-edge genes for enriched motifs',
                          removed_without_motif_support=[['TF1', 'Target']], output='Regulon'),
                     dict(method='AUCell', scoring='within-cell rank recovery',
                          output='cell by regulon activity matrix', downstream='RSS')],
                 validation='motif support prioritizes candidate direct targets'))
    return s.save()


def scenic_plus():
    s = SVG('07-05-scenic-plus-enhancer-driven-grn.svg', 'SCENIC+ 用增强子关联 TF 与靶基因',
            '联合 RNA 表达、染色质可及性和顺式基序，将远端区域纳入候选调控网络。', 990)
    pair(s, 737, ('pySCENIC  ·  固定 TSS 窗口', '纯 scRNA 输入  ·  表达共变与近端基序'),
         ('SCENIC+  ·  增强子驱动的 eRegulon', '同细胞 10x Multiome  ·  scRNA + scATAC'))

    # Distance is schematic, with a distinct window and an enhancer outside it.
    s.text(86, 285, '基因组上的顺式搜索范围', 22, weight=700)
    s.rect(512, 331, 156, 113, SKY, r=7)
    center(s, 590, 357, 'TSS ±10 kb', 19, BLUE, 700)
    s.path('M 180 408 C 221 303 498 303 590 405', PURPLE, 2.4, stroke_dasharray='7 6')
    center(s, 371, 313, '染色质成环  ·  距离示意 50–500 kb', 18, PURPLE, 700)
    s.line(91, 409, 747, 409, MUTED, 2)
    s.rect(150, 397, 60, 24, LILAC, PURPLE, r=4)
    s.line(590, 380, 590, 435, BLUE, 3)
    arrow(s, ((592, 381), (626, 381)))
    center(s, 180, 452, '远端增强子', 18, PURPLE, 700)
    center(s, 590, 480, '靶基因 TSS', 18, BLUE, 700)
    card(s, 85, 526, 666, 130, SKY, '固定窗口内｜按基序为表达候选边排序',
         ('顺式排名库聚焦 TSS 周边的搜索区域。',
          'RNA 表达提供 TF 与候选靶基因的共变信息。'), BLUE)
    card(s, 85, 683, 666, 153, ROSE, '窗口外｜远端调控可能漏检',
         ('增强子可经染色质成环跨越示意窗口。',
          '纯 RNA 数据无法直接判定该峰在当前细胞中是否开放。'), CORAL)

    positions = (844, 1078, 1312)
    for x, title, label, fill, color in zip(
            positions, ('TF 表达量', '开放增强子峰', '靶基因表达'),
            ('scRNA', 'scATAC + TF 基序', 'scRNA'), (SKY, LILAC, MINT), (BLUE, PURPLE, TEAL)):
        s.rect(x, 295, 206, 82, fill, r=10)
        center(s, x + 103, 329, title, 21, color, 700)
        center(s, x + 103, 358, label, 18, MUTED)
    for x in (1053, 1287):
        arrow(s, ((x, 334), (x + 21, 334)), width=2)

    # Joint evidence links the TF motif, distal accessible region, and gene.
    s.poly(((947, 385), (947, 401), (1415, 401), (1415, 385)), MUTED, 1.8)
    arrow(s, ((1181, 385), (1181, 463)), width=2)
    center(s, 1007, 432, 'TF 基序匹配', 18, PURPLE, 700)
    center(s, 1351, 432, '区域–基因重要性与相关性', 18, TEAL, 700)
    box(s, 927, 472, 508, 61, 'eRegulon  ·  TF → Region → Gene', MINT, TEAL, size=23)

    s.line(845, 565, 1518, 565, GRID)
    s.text(848, 605, '独立的模拟工具  ·  CellOracle', 22, weight=700)
    s.text(848, 643, 'in silico TF 敲除', 20, BLUE, weight=700)
    s.text(848, 676, '比较扰动前后的预测状态转移。', 18, MUTED)

    # Both trajectories start in the same illustrative cell state.
    origin = (1190, 764)
    arrow(s, (origin, (1275, 732), (1372, 670), (1483, 638)), TEAL, width=3.3)
    arrow(s, (origin, (1283, 777), (1392, 799), (1483, 776)), CORAL, width=3.3, dash='8 6')
    s.circle(*origin, 7, INK)
    center(s, 1188, 805, '起始状态', 17, MUTED)
    s.text(1504, 684, '基线轨迹', 18, TEAL, 'end', 700)
    s.text(1504, 839, '敲除后的预测轨迹', 18, CORAL, 'end', 700)

    s.foot('SCENIC+ 可推断候选网络并模拟扰动。CellOracle 也可独立推断网络和模拟扰动。成环距离与轨迹为示意。')
    s.model(dict(schematic=True,
                 pySCENIC=dict(input=['scRNA'], tss_flank_kb=10),
                 SCENIC_plus=dict(input=['scRNA', 'scATAC'], assay='10x Multiome',
                                  alternative_pairing='matched metacells',
                                  eRegulon=['TF', 'Region', 'Gene'],
                                  evidence=['TF expression', 'open enhancer with matching TF motif',
                                            'region-to-gene importance from accessibility predicting expression',
                                            'region-to-gene correlation'],
                                  output='candidate network', in_silico_perturbation=True,
                                  schematic_loop_distance_kb=[50, 500]),
                 independent_simulation=dict(method='CellOracle', input='independently inferred GRN',
                                             perturbation='in silico TF knockout',
                                             output='predicted cell-state transition vectors')))
    return s.save()


def aucell_and_grn():
    genes, cutoff, hits = 10, 5, (1, 2, 4)
    recovery = [sum(hit <= rank for hit in hits) for rank in range(1, cutoff + 1)]
    area = sum(recovery)
    rectangle = cutoff * len(hits)
    attainable = [min(rank, len(hits)) for rank in range(1, cutoff + 1)]
    score = area / rectangle
    # The software integrals stop before the endpoint shown in the teaching sum.
    software_area = sum(recovery[:-1])
    r_normalizer = sum(attainable[:-1])
    tf_count, target_count = 500, 5_000
    prevalence, auprc = (.01, .02), .05

    s = SVG('07-05-aucell-sparsity-and-auprc-eval.svg', 'AUCell 的排序得分与稀疏 GRN 的评测指标',
            '左图衡量单细胞内调控子活性，右图衡量预测连边的识别能力。', 1030)
    pair(s, 777, ('AUCell  ·  离散恢复曲线', '10 个基因，Top 50%（m = 5），3 个等权靶基因'),
         ('GRN  ·  稀疏评估示意', '全基因组教学示例，假设 1–2% 的候选对是真调控边'))
    px, py, width, height = 150, 329, 580, 266
    x, y = axes(s, px, py, width, height, (), (0, 1, 2, 3), cutoff, 3.35,
                '细胞内表达排名 k', '累计命中的靶基因数')
    s.path(f'M {x(0)} {y(3)} H {x(cutoff)} V {y(0)}', GOLD, 2, stroke_dasharray='8 5')
    steps = [(x(0), y(0))]
    for rank, count in enumerate(recovery, 1):
        left, right = x(rank - 1), x(rank)
        middle = (left + right) / 2
        s.rect(left, y(count), right - left, y(0) - y(count), MINT, r=0)
        if rank > 1:
            s.line(left, y(0), left, y(min(count, recovery[rank-2])), WHITE, 2)
        center(s, middle, y(count) + 27, count, 20, TEAL, 700)
        s.line(middle, y(0), middle, y(0) + 6, MUTED)
        center(s, middle, y(0) + 29, rank, 17, MUTED)
        if rank in hits:
            s.circle(middle, y(count), 6, TEAL, WHITE, 1.5)
        steps.extend(((left, y(count)), (right, y(count))))
    s.poly(steps, TEAL, 3)
    s.line(x(0), y(0), x(cutoff), y(0), MUTED)
    s.text(117, 282, '命中排名 {1, 2, 4}', 20, TEAL, weight=700)
    key(s, 470, 282, '归一化矩形 5 × 3 = 15', GOLD, '8 5')
    card(s, 85, 697, 666, 86, MINT, f'含端点教学求和  {area}/{rectangle} = {score:.4f}',
         (f'面积 = 1 + 2 + 2 + 3 + 3。按可达上限归一化 {area}/{sum(attainable)} = {area/sum(attainable):.4f}。',))
    card(s, 85, 794, 666, 122, SKY, '软件口径  ·  pySCENIC 0.12.1 / ctxcore 0.2.0',
         (f'积分不含末位，面积为 {software_area}，得分 {software_area}/{rectangle} = {software_area/rectangle:.4f}。',
          f'R AUCell 默认按可达上限归一化，{software_area}/{r_normalizer} = {software_area/r_normalizer:.4f}。'), BLUE)

    s.text(846, 290, f'{tf_count:,} × {target_count:,} = {tf_count*target_count/1e6:g}M 候选对', 29, INK, weight=700)
    bar_x, bar_width = 846, 670
    s.rect(bar_x, 317, bar_width, 21, GRID, r=0)
    s.rect(bar_x, 317, bar_width * prevalence[0], 21, TEAL, r=0)
    s.rect(bar_x + bar_width * prevalence[0], 317, bar_width * (prevalence[1]-prevalence[0]),
           21, '#91B9B6', r=0)
    s.text(bar_x, 373, '真边 1–2%', 19, TEAL, weight=700)
    s.text(bar_x + bar_width, 373, '其余为负样本', 19, MUTED, 'end')
    card(s, 846, 406, 325, 156, SKY, 'AUROC 示意值', ('随机排序基线 0.50',), BLUE)
    card(s, 1190, 406, 326, 156, MINT, 'AUPRC 示意值', ('随机排序基线约 0.01–0.02',))
    s.text(868, 535, '0.80+', 37, BLUE, weight=700)
    s.text(1212, 535, f'{auprc:.2f}', 37, TEAL, weight=700)
    card(s, 846, 587, 670, 117, SAND, '主评测  ·  AUPRC + Early Precision@k',
         ('AUPRC 跨阈值汇总；Early Precision@k 衡量前 k 条的精确率。',), GOLD)
    card(s, 846, 728, 670, 148, SKY, '验证候选网络',
         ('Perturb-seq / CRISPRi 检查扰动后的靶基因响应。',
          'ChIP-seq / CUT&Tag 验证物理结合。'), BLUE)

    s.foot('AUCell 按排名计分，测序掉落可改变排序。右图的 0.80+ 和 0.05 为稀疏评估示意值，随机排序基线见各卡。')
    s.model(dict(aucell=dict(gene_count=genes, top_fraction=cutoff/genes, m=cutoff, n=len(hits),
                             hit_ranks=hits, weights='equal', cumulative_hits=recovery,
                             endpoint_inclusive_example=dict(area=area, rectangle_area=rectangle,
                                                             rectangle_normalized_score=score,
                                                             attainable_max_area=sum(attainable),
                                                             attainable_normalized_score=area/sum(attainable)),
                             software=dict(area=software_area, endpoint_included=False,
                                           pySCENIC='0.12.1', ctxcore='0.2.0',
                                           python_normalizer=rectangle, python_auc=software_area/rectangle,
                                           r_AUCell=dict(normAUC=True, attainable_max_area=r_normalizer,
                                                         auc=software_area/r_normalizer))),
                 grn=dict(illustrative=True, TF_count=tf_count, target_count=target_count,
                          candidate_edges=tf_count*target_count, positive_fraction=prevalence,
                          AUROC=dict(display='0.80+', chance=.50),
                          AUPRC=dict(example=auprc, chance=prevalence),
                          complementary_metric='Early Precision@k',
                          validation=['Perturb-seq', 'CRISPRi', 'ChIP-seq', 'CUT&Tag'])))
    return s.save()


def mr_dag():
    s = SVG('07-06-mr-three-assumptions-and-dag.svg', '孟德尔随机化的三条工具变量假设',
            '用遗传工具 Z 锚定暴露 X 的效应，并区分全基因组工具整合与单基因座核查。', 1095)
    pair(s, 847, ('因果 DAG  ·  合法路径与假设违背', '实线为主模型；红色虚线表示需排除的水平多效旁路。'),
         ('Two-sample MR 与单基因座方法', '前者汇总独立工具，后者检验局部信号是否共享变体。'))

    box(s, 319, 268, 184, 53, 'U  混杂因素', SAND, INK)
    box(s, 85, 424, 165, 60, 'Z  遗传工具', SKY, BLUE)
    box(s, 330, 424, 165, 60, 'X  暴露', MINT, TEAL)
    box(s, 575, 424, 165, 60, 'Y  结局', MINT, TEAL)
    arrow(s, ((411, 324), (411, 419)))
    arrow(s, ((490, 325), (641, 418)))
    arrow(s, ((255, 454), (325, 454)), TEAL, width=3)
    arrow(s, ((499, 454), (570, 454)), TEAL, width=3)
    center(s, 288, 403, 'IV1', 19, TEAL, 700)
    center(s, 532, 403, '垂直介导', 17, TEAL, 700)
    s.text(94, 340, 'IV2   Z ⟂ U', 21, BLUE, weight=700)
    s.path('M 167 490 V 529 H 659 V 490', CORAL, 2.5,
           stroke_dasharray='8 6', marker_end='url(#arrCoral)')
    center(s, 412, 561, 'IV3   排除 Z → Y 水平多效', 20, CORAL, 700)

    card(s, 85, 589, 666, 103, SKY, 'IV1  相关性｜工具与暴露相关',
         ('F ≈ (β̂_ZX / SE_ZX)²，F > 10 是弱工具的经验诊断阈值。',), BLUE)
    card(s, 85, 709, 666, 109, SAND, 'IV2  独立性｜工具独立于混杂因素',
         ('检查群体分层、选型交配和王朝遗传效应。',), GOLD)
    card(s, 85, 835, 666, 125, ROSE, 'IV3  排他性｜Z 只能通过 X 影响 Y',
         ('垂直介导路径为 Z → X → Y。',
          '另查反向因果 Y → X；用 Steiger 核对方向。'), CORAL)

    card(s, 845, 268, 671, 321, SKY, 'Two-sample MR  ·  跨基因座估计暴露效应',
         ('从暴露 GWAS 构建多个独立、非连锁 SNP 工具。',
          '结合结局 GWAS 效应，以 IVW 等方法汇总。'), BLUE)
    for x, label in ((936, 'SNP 1'), (1116, 'SNP 2'), (1296, 'SNP 3…')):
        box(s, x, 398, 128, 43, label, WHITE, BLUE, size=18)
        s.line(x + 64, 446, x + 64, 466, MUTED, 1.8)
    s.line(1000, 466, 1360, 466, MUTED, 1.8)
    arrow(s, ((1180, 466), (1180, 488)), width=1.8)
    box(s, 987, 496, 386, 54, '聚合独立工具  →  暴露效应', WHITE, BLUE)

    card(s, 845, 614, 671, 346, MINT, 'SMR + HEIDI / coloc  ·  单基因座核查',
         ('配对同一 cis 区域的分子 QTL 和结局 GWAS。',
          '用 HEIDI 检查 LD 连锁解释；用 coloc 评估共享变体。'))
    for x, label in ((877, 'cis-eQTL'), (1307, '结局 GWAS')):
        box(s, x, 753, 175, 48, label, WHITE, TEAL, size=18)
    s.line(1059, 777, 1300, 777, MUTED, 2)
    for x in (1090, 1140, 1180, 1230, 1270):
        s.line(x, 769, x, 785, TEAL if x == 1180 else MUTED, 4 if x == 1180 else 2)
    center(s, 1180, 833, '位点核查  ·  同一变体 vs 相邻连锁信号', 19, TEAL, 700)
    center(s, 1180, 900, '同一 cis 区域内的相关 SNP 需显式处理 LD。', 18, MUTED)

    s.foot('共享变体支持两个关联信号来自同一位点；因果解释还依赖工具假设与敏感性分析。')
    s.model(dict(schematic=True, nodes=dict(Z='genetic instrument', X='exposure', Y='outcome', U='confounders'),
                 dag_edges=[['Z', 'X'], ['X', 'Y'], ['U', 'X'], ['U', 'Y']],
                 assumptions=dict(
                     IV1=dict(name='relevance', edge=['Z', 'X'],
                              F=dict(operator='>', threshold=10, role='diagnostic rule of thumb'),
                              F_approximation='(beta_ZX / SE_ZX)^2'),
                     IV2=dict(name='independence', independent=['Z', 'U'],
                              threats=['population stratification', 'assortative mating', 'dynastic effects']),
                     IV3=dict(name='exclusion restriction', permitted_path=['Z', 'X', 'Y'],
                              excluded_horizontal_pleiotropy=['Z', 'Y'])),
                 alternative_direction=['Y', 'X'],
                 method_scope={'Two-sample MR': 'multiple independent SNPs, exposure effect',
                               'SMR + HEIDI': 'cis locus, test for heterogeneity compatible with LD linkage',
                               'coloc': 'cis locus, posterior support for a shared causal variant'}))
    return s.save()


def mr_estimators():
    # Exact rational input keeps reported slopes and line geometry in agreement.
    bx = tuple(Fraction(value, 100) for value in (20, 30, 40))
    truth, se_y, alpha = Fraction(1, 2), Fraction(5, 100), Fraction(1, 10)
    valid = tuple((x, truth*x) for x in bx)
    outlier = (Fraction(1, 10), Fraction(3, 10))
    case_a = (*valid, outlier)
    case_b = tuple((x, y + alpha) for x, y in valid)
    weights_a = tuple(int((x/se_y)**2) for x, _ in case_a)
    weights_b = weights_a[:-1]
    ratios_a = tuple(y/x for x, y in case_a)
    ratios_b = tuple(y/x for x, y in case_b)
    numerator_a = sum(w * ratio for w, ratio in zip(weights_a, ratios_a))
    numerator_b = sum(w * ratio for w, ratio in zip(weights_b, ratios_b))
    ivw_a, ivw_b = numerator_a / sum(weights_a), numerator_b / sum(weights_b)
    se_fixed_a = 1 / math.sqrt(sum(weights_a))
    se_fixed_clean = 1 / math.sqrt(sum(weights_b))
    q_a = sum(w * (ratio - ivw_a)**2 for ratio, w in zip(ratios_a, weights_a))
    se_mre_a = se_fixed_a * math.sqrt(max(1, q_a / (len(case_a) - 1)))
    valid_share = sum(weights_b) / sum(weights_a)
    outlier_share = weights_a[-1] / sum(weights_a)
    cumulative_weight = 0
    for ratio, weight in sorted(zip(ratios_a, weights_a)):
        cumulative_weight += weight
        if 2 * cumulative_weight > sum(weights_a):
            weighted_median = ratio
            break
    # All three observed points lie exactly on the same line.
    egger_slope = (case_b[-1][1] - case_b[0][1]) / (case_b[-1][0] - case_b[0][0])
    egger_intercept = case_b[0][1] - egger_slope * case_b[0][0]

    s = SVG('07-06-wald-ivw-egger-and-weighted-median.svg', '两类水平多效如何改变 MR 斜率',
            '两组教学算例的真实因果斜率均为 0.50。Wald 比值 = β̂Y / β̂X，权重 w ≈ (β̂X / SEY)²。', 1220)
    pair(s, 970, ('孤立强多效离群点', '3 个有效 SNP + 1 个离群 SNP，结局标准误均为 0.05'),
         ('统一方向性多效偏移', '三个点的结局效应统一上移 α = +0.10'))

    x_ticks = (0, .1, .2, .3, .4)
    y_ticks = (0, .1, .2, .3, .4)
    xlim, ylim = .44, .41
    for left, points, ratios, weights, ivw, alt, intercept, alt_label in (
            (145, case_a, ratios_a, weights_a, ivw_a, weighted_median, 0, 'Weighted Median 对应斜率'),
            (909, case_b, ratios_b, weights_b, ivw_b, egger_slope, egger_intercept, 'MR-Egger（自由截距）')):
        x, y = axes(s, left, 342, 577, 278, x_ticks, y_ticks, xlim, ylim, '暴露效应 β̂X', '结局效应 β̂Y')
        key(s, left-56, 283, 'IVW（过原点）', CORAL, '8 5')
        key(s, left+219, 283, alt_label, TEAL)
        s.line(x(0), y(0), x(xlim), y(float(ivw)*xlim), CORAL, 3, dash='8 5')
        s.line(x(0), y(float(intercept)), x(xlim), y(float(intercept)+float(alt)*xlim), TEAL, 3)
        for i, (a, b) in enumerate(points):
            xx, yy = x(a), y(b)
            if (a, b) == outlier:
                s.path(f'M {xx} {yy-9} L {xx+9} {yy} L {xx} {yy+9} L {xx-9} {yy} Z',
                       WHITE, 1.5, fill=CORAL)
                s.text(xx + 16, yy - 10, 'SNP 4', 17, CORAL, weight=700)
            else:
                s.circle(xx, yy, 7, BLUE, WHITE, 1.5)
                label_y = yy - 14 if intercept else yy + 22
                s.text(xx - 13, label_y, i+1, 17, BLUE, 'end', 700)
        table(s, (left-60, left+45, left+159, left+286, left+472, left+606),
              708, 32, ('SNP', 'β̂X', 'β̂Y', 'Wald 比值', '权重 w'),
              [(i, f'{float(a):.2f}', f'{float(b):.2f}', f'{float(ratio):.4f}', w)
               for i, ((a, b), ratio, w) in enumerate(zip(points, ratios, weights), 1)],
              highlights=(3,) if left == 145 else ())

    card(s, 85, 882, 666, 111, ROSE,
         f'IVW  {numerator_a} / {sum(weights_a)} = {float(ivw_a):.4f}',
         (f'一阶固定效应 SE：无离群 {se_fixed_clean:.4f}，含离群 {se_fixed_a:.4f}。',
          f'含离群的乘法随机效应 IVW-MRE SE ≈ {se_mre_a:.4f}。'), CORAL)
    card(s, 85, 1008, 666, 111, MINT,
         f'Weighted Median  {float(weighted_median):.4f}',
         (f'要求严格超过 50% 的权重来自有效工具，本例为 {valid_share:.1%}。',
          f'离群 SNP 的 Wald 比值为 3.00，占 {outlier_share:.1%} 权重。'))
    card(s, 849, 882, 666, 111, ROSE,
         f'IVW  {numerator_b} / {sum(weights_b)} = {float(ivw_b):.4f}',
         (f'强制过原点，较真实斜率高约 +{(float(ivw_b/truth)-1):.0%}。',), CORAL)
    card(s, 849, 1008, 666, 111, MINT,
         f'MR-Egger  {float(egger_slope):.4f}（截距 α̂ = {float(egger_intercept):+.2f}）',
         ('自由截距吸收共同偏移；实际分析还需检查 InSIDE 与 I²_GX > 0.90。',))

    s.foot('左图实线是加权中位数估计对应的过原点参照。所有点估计均为教学示例，未进行统计显著性检验。')
    s.model(dict(true_causal_slope=float(truth), outcome_SE=float(se_y), significance_tested=False,
                 plot_limits=dict(beta_X=[0, xlim], beta_Y=[0, ylim]),
                 case_a=dict(points=[[float(x), float(y)] for x, y in case_a], outlier_index=4,
                             wald_ratios=list(map(float, ratios_a)), weights=weights_a,
                             outlier_weight_fraction=outlier_share, valid_weight_fraction=valid_share,
                             ivw_exact=str(ivw_a), ivw=float(ivw_a), ivw_display=round(float(ivw_a), 4),
                             first_order_fixed_ivw_SE=se_fixed_a, clean_ivw=float(truth),
                             clean_first_order_fixed_ivw_SE=se_fixed_clean, cochran_Q=float(q_a),
                             multiplicative_random_effects_ivw_SE=se_mre_a,
                             weighted_median=float(weighted_median),
                             weighted_median_valid_weight_requirement='> 50%'),
                 case_b=dict(points=[[float(x), float(y)] for x, y in case_b],
                             wald_ratios=list(map(float, ratios_b)), weights=weights_b,
                             common_offset=float(alpha), ivw_exact=str(ivw_b), ivw=float(ivw_b),
                             ivw_relative_bias=float(ivw_b/truth - 1), egger_slope=float(egger_slope),
                             egger_intercept=float(egger_intercept),
                             assumptions=['InSIDE', 'adequate instrument strength variation'],
                             I2_GX_reference=.90)))
    return s.save()


def mr_quality_control():
    eaf, ambiguous = .48, (.42, .58)
    flipped_eaf = 1 - eaf
    effect = .40
    s = SVG('07-06-mr-harmonization-steiger-and-mvmr.svg', '双样本 MR 的四步质控与敏感性分析',
            '从独立强工具、效应等位对齐，走到方向校验、重叠风险和多暴露条件效应。', 1120)

    s.panel(48, 155, 1504, 131, 'A', '构建独立强工具')
    s.text(75, 254, '暴露 GWAS  ·  P < 5 × 10⁻⁸', 20, BLUE, weight=700)
    arrow(s, ((376, 248), (420, 248)))
    s.text(455, 254, 'LD Clumping  ·  r² < 0.001  ·  10,000 kb', 20, BLUE, weight=700)
    arrow(s, ((928, 248), (972, 248)))
    s.text(1007, 254, '工具强度诊断参考  F > 10', 20, TEAL, weight=700)
    arrow(s, ((800, 292), (800, 315)))

    s.panel(48, 322, 1504, 335, 'B', 'Harmonisation  ·  将效应量对齐到同一效应等位',
            '非回文位点可借助碱基配对核对链方向；回文 A/T、C/G 遇到中等频率时容易歧义。')
    s.text(83, 443, 'A/T 回文例  ·  EAF 0.48 → 0.52', 22, weight=700)
    s.text(83, 481, '交换效应等位时，β 变为 −β，EAF 变为 1 − EAF。', 18, MUTED)
    table(s, (83, 287, 405, 523, 632, 742), 502, 43,
          ('效应方向', '效应等位', '另一等位', 'β', 'EAF'),
          (('原报效应方向', 'A', 'T', f'+{effect:.2f}', f'{eaf:.2f}'),
           ('交换效应等位', 'T', 'A', f'−{effect:.2f}', f'{flipped_eaf:.2f}')), highlights=(0,))
    s.line(778, 430, 778, 628, GRID)

    s.text(817, 443, '回文位点的效应等位频率 EAF', 22, weight=700)
    eaf_x = lambda value: 839 + value * 638
    s.rect(eaf_x(ambiguous[0]), 470, eaf_x(ambiguous[1])-eaf_x(ambiguous[0]), 47, ROSE, r=0)
    s.line(eaf_x(0), 506, eaf_x(1), 506, MUTED, 2)
    for value, label in ((0, '0'), (ambiguous[0], '0.42'), (ambiguous[1], '0.58'), (1, '1')):
        px = eaf_x(value)
        s.line(px, 500, px, 518, MUTED)
        center(s, px, 542, label, 17, MUTED)
    for value in (eaf, flipped_eaf):
        px = eaf_x(value)
        s.path(f'M {px-7} 483 H {px+7} L {px} 495 Z', CORAL, 0, fill=CORAL)
    center(s, eaf_x(.5), 567, '翻转前后均处于歧义区间', 18, CORAL, 700)
    box(s, 817, 586, 661, 46, 'action = 2  →  剔除歧义回文位点', ROSE, CORAL, size=20)

    arrow(s, ((800, 663), (800, 674), (418, 674), (418, 690)))
    s.panel(48, 696, 740, 320, 'C', 'Steiger  ·  检查工具关联的方向',
            '过滤只比对单个工具对暴露和结局所解释的方差。')
    box(s, 85, 803, 666, 63, 'R²_exp > R²_out  →  通过方向过滤', MINT, TEAL, size=25)
    s.text(86, 908, '总体方向性检验 directionality_test 在过滤前执行。', 19, BLUE, weight=700)
    s.text(86, 954, '结合性状测量质量解读方向检验结果。', 18, MUTED)
    arrow(s, ((791, 845), (809, 845)), width=2)

    s.panel(812, 696, 740, 320, 'D', '稳健性复核与 MVMR',
            '偏倚排查和共线暴露的条件直接效应。')
    card(s, 846, 797, 670, 96, ROSE, '队列  ·  样本重叠与 Winner’s curse',
         ('核查重叠；工具发现与效应估计尽量使用独立样本。',), CORAL)
    card(s, 846, 908, 670, 83, MINT, 'MVMR  ·  LDL / HDL / TG 同时入模',
         ('估计条件直接效应，conditional F > 10 为工具强度诊断参考。',))

    s.foot('完成方向检查后，联合 IVW、Weighted Median、MR-Egger、MR-PRESSO、Cochran’s Q 和 Leave-one-out。')
    s.model(dict(schematic=True, method='Two-sample MR',
                 stages=[
                     dict(step='instrument selection', exposure_P_upper=5e-8, LD_r2_upper=.001,
                          clumping_window_kb=10_000, F_diagnostic_reference=10),
                     dict(step='Harmonisation', action=2, palindromic_pairs=['A/T', 'C/G'],
                          ambiguous_eaf_interval=ambiguous, example=dict(alleles='A/T', EAF=eaf,
                                                                        flipped_EAF=flipped_eaf,
                                                                        beta=effect, flipped_beta=-effect,
                                                                        disposition='exclude')),
                     dict(step='Steiger', retain_direction='R2_exp > R2_out',
                          aggregate_test='directionality_test', aggregate_test_stage='before Steiger filtering'),
                     dict(step='sensitivity and MVMR',
                          risks=['sample overlap', "Winner's curse"],
                          exposures=['LDL', 'HDL', 'TG'], estimand='conditional direct effects',
                          conditional_F_diagnostic_reference=10)],
                 related_sensitivity_methods=['IVW', 'Weighted Median', 'MR-Egger', 'MR-PRESSO',
                                              "Cochran's Q", 'Leave-one-out']))
    return s.save()


FIGURES = (scenic_pipeline, scenic_plus, aucell_and_grn, mr_dag, mr_estimators, mr_quality_control)
ISSUES = ('text_collisions', 'text_graphic_collisions', 'outside_canvas', 'graphics_outside_canvas')


def audit(paths, report):
    from validate_popgen_figures import audit_svg

    preview_dir = Path(tempfile.mkdtemp(prefix='reg-g56-preview-'))
    results = [audit_svg(path, ET.parse(path).getroot(), preview_dir=preview_dir) for path in paths]
    payload = dict(render_engine='librsvg / Pango', preview_dir=str(preview_dir), figures=results)
    report.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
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
