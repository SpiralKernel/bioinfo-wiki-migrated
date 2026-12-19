#!/usr/bin/env python3
"""Generate the six microbiome teaching SVGs for chapters 05–06.

Run with --audit /tmp/meta-g56-audit.json to render and verify the SVGs.
"""
from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations, product
import json
import math
from pathlib import Path
from statistics import correlation
import tempfile
import xml.etree.ElementTree as ET

from plot_meta_g12 import normalize_description
from plot_struct_g56 import (
    BLUE, C, CORAL, GOLD, GRID, INK, LILAC, MINT, MUTED, PURPLE,
    ROSE, ROOT, SAND, SKY, SVG as StructSVG, TEAL, WHITE,
    arrow, axes, box, card, center, key, pair,
)

OUT = ROOT / '09-宏基因组与微生物组全流程/assets'
ISSUES = ('text_collisions', 'text_graphic_collisions', 'outside_canvas', 'graphics_outside_canvas')


class SVG(StructSVG):
    def __init__(self, name, title, subtitle, height=920):
        super().__init__(name, title, subtitle, height)

    def save(self, model):
        self.model(model)
        normalize_description(self.root)
        ET.indent(self.root, space='  ')
        path = OUT / self.name
        ET.ElementTree(self.root).write(path, encoding='utf-8', xml_declaration=True)
        return path


def strain_ani():
    compared_bp, flipped_sites, threshold_pct = 100_000, 5, 99.999
    unchanged_sites = compared_bp - flipped_sites
    frequencies_pct = {'donor': {'A': 60, 'C': 40}, 'recipient': {'A': 45, 'C': 55}}
    shared_alleles = sorted(frequencies_pct['donor'].keys() & frequencies_pct['recipient'].keys())
    consensus = {sample: max(freq, key=freq.get) for sample, freq in frequencies_pct.items()}
    comparisons = {
        'conANI': dict(matching_sites=unchanged_sites, different_sites=flipped_sites),
        'popANI': dict(matching_sites=compared_bp, different_sites=0),
    }
    for result in comparisons.values():
        pct = 100 * result['matching_sites'] / compared_bp
        result.update(percent=pct, display_percent=f'{pct:.3f}%', exceeds_threshold=pct > threshold_pct)

    s = SVG('09-05-strainphlan-vs-instrain-popani-vs-conani.svg',
            '菌株追踪｜主等位翻转如何改变 ANI 判定',
            'StrainPhlAn4 比较标记基因共识谱系；inStrain 可在共有覆盖位点保留群体等位信息。')
    pair(s, 663, ('StrainPhlAn4｜标记基因共识树', '从 MetaPhlAn4 单拷贝核心标记基因得到每个样本的共识序列'),
         ('inStrain｜全基因组群体等位', '读段回贴 dRep 代表 MAG；共有深度 ≥ 5×，比较广度示例 ≥ 50%'))
    for top, title, detail, fill, color in (
        (265, '提取核心标记', '深度约 2–5× 仅供参考；还需足量的共有高质量标记。', SKY, BLUE),
        (359, '每个位点取主等位', '拼接共识序列并构建多序列比对（MSA）。', SKY, BLUE),
    ):
        card(s, 84, top, 668, 79, fill, title, (detail,), color)
        arrow(s, ((418, top + 81), (418, top + 90)), width=1.6)

    s.text(105, 487, '最大似然树 · 分支长度示意', 20, BLUE, weight=700)
    s.poly(((125, 572), (206, 572), (206, 537), (364, 537)), BLUE, 2.5)
    s.poly(((206, 572), (206, 614), (364, 614)), BLUE, 2.5)
    s.poly(((285, 537), (285, 573), (364, 573)), TEAL, 2.5)
    for y, label, color in ((537, 'FMT 供体', BLUE), (573, 'FMT 受体', TEAL), (614, '同种参照株', MUTED)):
        s.circle(367, y, 4, color, WHITE)
        s.text(392, y + 7, label, 19, color)
    card(s, 84, 656, 668, 126, SAND, '按标记树的标准化遗传距离（nGD）判读',
         ('按物种、标记覆盖和建树流程，用可比种内样本校准门槛。',
          '示例参考：nGD < 0.03–0.05，或种内距离的第 5 百分位。'), GOLD)

    s.text(848, 280, f'{compared_bp:,} bp 中 {unchanged_sites:,} 位点一致，{flipped_sites} 个双等位位点翻转',
           21, BLUE, weight=700)
    for top, label, sample in ((308, '供体', 'donor'), (374, '受体', 'recipient')):
        s.text(848, top + 31, label, 20, weight=700)
        left = 928
        for allele, color in (('A', BLUE), ('C', TEAL)):
            pct = frequencies_pct[sample][allele]
            width = 4.35 * pct
            s.rect(left, top, width, 45, color, r=0)
            center(s, left + width / 2, top + 30, f'{pct}% {allele}', 20, WHITE, 700)
            left += width
        s.text(1381, top + 31, f'主等位 {consensus[sample]}', 19, MUTED)
    s.text(848, 451, f'翻转位点仍共享 {shared_alleles[0]} 与 {shared_alleles[1]}。'
           f'研究示例判据：ANI > {threshold_pct:.3f}%。', 18, MUTED)

    ani_rows = (
        ('conANI', '主等位 A 与 C 不同', ROSE, CORAL, '<'),
        ('popANI', '有效等位集合有交集', MINT, TEAL, '>'),
    )
    for index, (metric, rule, fill, color, sign) in enumerate(ani_rows):
        result = comparisons[metric]
        top = 477 + 104 * index
        card(s, 846, top, 672, 91, fill, f'{metric}  ·  {rule}',
             (f"{result['matching_sites']:,} / {compared_bp:,}  =  {result['display_percent']}"
              f"  {sign}  {threshold_pct:.3f}%",), color)
        s.text(1498, top + 65, f"{result['different_sites']} 处差异", 18, color, 'end', 700)
    card(s, 846, 684, 672, 98, LILAC, 'π 与 pN/pS 看种内，dN/dS 看固定分歧',
         ('π 衡量样本内微多样性；pN/pS 比较种内非同义与同义多态。',), PURPLE)

    s.foot('ANI 高于示例阈值支持供受体菌株共享。判断传播方向还需结合受体基线、时间顺序与覆盖质量。')
    return s.save(dict(
        schematic=True,
        strainphlan4=dict(input='MetaPhlAn4 single-copy core markers', consensus='major allele',
                          tree='maximum likelihood', marker_coverage_x_approx=[2, 5], metric='nGD',
                          marker_coverage_is_illustrative=True, requires_shared_high_quality_markers=True,
                          ngd_calibration='comparable within-species samples with comparable marker coverage and tree workflow',
                          example_nGD_lt_range=[0.03, 0.05], alternative_within_species_percentile=5),
        instrain=dict(reference='dRep representative MAGs', minimum_shared_depth_x=5,
                      example_minimum_comparison_breadth_pct=50, compared_bp=compared_bp,
                      invariant_matching_sites=unchanged_sites, flipped_biallelic_sites=flipped_sites,
                      allele_frequency_pct_at_each_flipped_site=frequencies_pct,
                      major_allele_at_each_flipped_site=consensus, shared_alleles=shared_alleles,
                      same_strain_threshold_pct=threshold_pct, comparison_operator='>',
                      threshold_context='illustrative study criterion',
                      conANI=comparisons['conANI'], popANI=comparisons['popANI']),
        chapter_species_ani_reference_pct=95,
        microdiversity={'π': 'within-sample nucleotide diversity',
                        'pN/pS': 'within-species nonsynonymous-to-synonymous polymorphism',
                        'dN/dS': 'between-lineage nonsynonymous-to-synonymous fixed divergence'}))


def cooccurrence():
    taxa = tuple('ABCDE')
    levels = ((60, 300),) + ((9, 11),) * 4
    absolute = list(product(*levels))
    relative = [tuple(value / sum(row) for value in row) for row in absolute]
    absolute_by_taxon = tuple(zip(*absolute))
    relative_by_taxon = tuple(zip(*relative))
    r_cutoff = -.5
    pearson = [
        dict(taxa=[taxa[i], taxa[j]],
             absolute_r=correlation(absolute_by_taxon[i], absolute_by_taxon[j]),
             relative_r=correlation(relative_by_taxon[i], relative_by_taxon[j]))
        for i, j in combinations(range(len(taxa)), 2)
    ]
    negative_edges = [edge for edge in pearson if edge['relative_r'] < r_cutoff]
    non_a_r = next(edge['relative_r'] for edge in pearson if 'A' not in edge['taxa'])
    positions = dict(zip(taxa, ((418, 416), (225, 353), (611, 353), (225, 479), (611, 479))))
    s = SVG('09-05-cooccurrence-pearson-trap-vs-spieceasi.svg',
            '共现网络｜总和约束如何制造 Pearson 假边',
            '五种菌的绝对量完全独立。换成每个样本内的比例后，优势菌的变化会挤压其他种的份额。')
    pair(s, 663, ('相对丰度上的 Pearson', '每个样本归一化至总和 1，再计算成对相关'),
         ('构造数据的网络真值', '展示预设的独立结构，右图没有运行 SpiecEasi 拟合'))
    key(s, 92, 282, f"比例 Pearson  r < {r_cutoff:g}  ·  {len(negative_edges)} 条假负边".replace('-', '−'), CORAL)
    s.text(852, 282, '本例绝对量的真实图｜所有物种均独立', 18, TEAL, weight=700)
    for edge in negative_edges:
        source, target = edge['taxa']
        x, y = positions[source]
        u, v = positions[target]
        length = math.hypot(u - x, v - y)
        dx, dy = (u - x) / length, (v - y) / length
        s.line(x + 32 * dx, y + 32 * dy, u - 32 * dx, v - 32 * dy, CORAL, 3)
    for offset in (0, 764):
        for taxon, (x, y) in positions.items():
            dominant = taxon == 'A'
            box(s, x + offset - 25, y - 21, 50, 42, taxon,
                SKY if dominant else WHITE, BLUE if dominant else MUTED,
                stroke=BLUE if dominant else GRID)

    a_low = (levels[0][0], *(low for low, _ in levels[1:]))
    a_high = (levels[0][1], *a_low[1:])
    lab_low, lab_high = (row[1] / sum(row) for row in (a_low, a_high))
    card(s, 84, 542, 668, 126, ROSE, 'B 的绝对量保持 9，相对比例却下降',
         (f'A 从 {a_low[0]} 升到 {a_high[0]}，B–E 均保持在 9。',
          f'B 的分母从 {sum(a_low)} 增至 {sum(a_high)}，比例从 {lab_low:.2%} 降到 {lab_high:.2%}。'), CORAL)
    r_ab = pearson[0]['relative_r']
    card(s, 84, 689, 668, 119, SKY, f'A–B：绝对量 r = 0，比例 r = {r_ab:.3f}'.replace('-', '−'),
         (f'B–E 之间的任意配对：比例 r = {non_a_r:+.4f}，不在负边图中。',
          f'五种菌各取两个水平的全组合，共 {len(absolute)} 个等权样本。'), BLUE)
    card(s, 848, 542, 668, 125, MINT, 'SpiecEasi｜估计稀疏条件关联',
         ('CLR 后用 glasso 估计稀疏逆协方差，或用 MB 估计邻域。',
          '条件边表示控制其他菌后的统计关联。'), TEAL)
    card(s, 848, 689, 668, 106, LILAC, 'SparCC｜估计成分间边际相关',
         ('利用对数比方差估计相关，可用重抽样评估边的支持。',), PURPLE)
    s.foot('右图给出构造数据的已知独立结构。推断出的统计关联仍需额外实验来验证互喂或拮抗。')
    return s.save(dict(
        schematic=True, taxa=taxa, absolute_levels=dict(zip(taxa, levels)),
        design='equally weighted Cartesian product of two levels per taxon',
        absolute_abundance=absolute, relative_abundance=relative, sample_count=len(absolute),
        relative_row_sum=1, population_absolute_r=0, ground_truth_edges=[],
        pearson_pairwise=pearson, plotted_relative_r_lt=r_cutoff,
        non_a_pair_relative_r=non_a_r, non_a_pairs_plotted=False,
        plotted_spurious_negative_edges=negative_edges,
        chapter_example_screen=dict(r_lt=r_cutoff, p_lt=.01, applied_to_this_figure=False),
        fixed_B_to_E_example=dict(absolute_before=a_low, absolute_after=a_high,
                                 B_fraction_before=lab_low, B_fraction_after=lab_high),
        methods=dict(SpiecEasi=dict(transform='CLR', estimators=['glasso', 'MB neighborhood selection'],
                                    glasso_target='sparse inverse covariance (precision matrix)',
                                    quantity='sparse conditional association'),
                     SparCC=dict(input='log-ratio variances', quantity='marginal correlation',
                                 optional_support='resampling')),
        right_panel='constructed ground-truth network', inferred_network_displayed=False))


def longitudinal():
    group_size, visits = 5, 8
    patient_count = 2 * group_size
    sample_count = patient_count * visits
    weeks = tuple(range(visits))
    high_subject = 'P03'
    shared_strains = (0, 11, 14, 14, 13, 13, 12, 12)
    traceable_strains = 20
    shared_detection_pct = [100 * count / traceable_strains for count in shared_strains]
    s = SVG('09-05-longitudinal-mixed-effects-and-fmt-tracking.svg',
            '纵向微生物组｜按患者建模，沿时间追踪供体菌株',
            '同一患者的多次采样共享基线。FMT 随访同时观察供体同株检出比例与群落距离。', 975)
    pair(s, 709, (f'{patient_count} 位患者 × {visits} 个时间点 = {sample_count} 份样本', '每行是一个受试者，每个圆点是一次采样'),
         ('FMT｜供体同株检出轨迹', '示意一位受体与固定的一组可追踪供体菌株随访'))
    for label, x, fill, color in (('应答组 · 5 人', 84, SKY, BLUE), ('不应答组 · 5 人', 418, MINT, TEAL)):
        box(s, x, 266, 323, 42, label, fill, color, size=18)
    subjects = []
    for i in range(patient_count):
        within_group = i % group_size
        left = 84 if i < group_size else 418
        color = BLUE if i < group_size else TEAL
        label = f'P{i + 1:02d}'
        y = 376 + 43 * within_group
        if label == high_subject:
            color = CORAL
            s.rect(left, y - 17, 323, 34, ROSE, r=5)
        s.text(left + 13, y + 6, label, 17, color, weight=700)
        s.line(left + 87, y, left + 297, y, GRID, 2)
        for week in weeks:
            s.circle(left + 87 + week * 30, y, 5.5, color, WHITE, 1)
        subjects.append(dict(id=label, group='responder' if i < group_size else 'nonresponder',
                             observed_weeks=weeks, example_high_baseline=(label == high_subject)))
    for left in (84, 418):
        for week in weeks:
            center(s, left + 87 + week * 30, 341, week, 16, MUTED)
    s.text(85, 586, '周 0 为基线；红色标出一个持续高丰度的个体。', 18, MUTED)

    card(s, 84, 607, 667, 99, ROSE, f'混池检验误把样本当成 n = {group_size * visits} vs {group_size * visits}',
         ('忽略个体内相关性，会把个体高基线误读为组间差异。',), CORAL)
    card(s, 84, 729, 667, 113, MINT, 'MaAsLin2 / LinDA｜(1 | Subject)',
         ('独立单位为患者（5 vs 5）；保留受试者随机截距。',
          'Group * Timepoint 同时纳入两项主效应与交互项。'), TEAL)

    x, y = axes(s, 931, 335, 544, 226, weeks, (0, 25, 50, 75, 100), weeks[-1], 100,
                'FMT 随访周（0 = 移植前基线）', '检出的供体同株 / 可比较供体菌株（%）')
    s.poly([(x(week), y(pct)) for week, pct in zip(weeks, shared_detection_pct)], TEAL, 3.5)
    for week, pct in zip(weeks, shared_detection_pct):
        s.circle(x(week), y(pct), 6, TEAL, WHITE)
    for week in (2, 7):
        s.text(x(week), y(shared_detection_pct[week]) - 19,
               f'{shared_strains[week]} / {traceable_strains}', 18, TEAL, 'middle', 700)
    card(s, 848, 644, 667, 112, SKY, '同株追踪｜inStrain / StrainPhlAn4',
         ('移植前已共享的菌株需另记；判定新定植时排除。',
          '覆盖不足、不可比较的时间点记作缺失，不能计为 0%。'), BLUE)
    card(s, 848, 770, 667, 76, LILAC, '群落轨迹｜Bray–Curtis / Aitchison',
         ('比较随访样本与自身基线 t = 0 或供体的群落距离。',), PURPLE)

    s.foot('右图为教学轨迹。实际定植判读需审查受体移植前的菌株检出、后续持续性及每次比较的覆盖。')
    return s.save(dict(
        schematic=True, cohort=dict(patients=patient_count, responders=group_size, nonresponders=group_size,
                                    samples_per_patient=visits, timepoints=visits, total_samples=sample_count,
                                    visit_interval_weeks=1, subjects=subjects),
        pseudoreplication=dict(naive_n_per_group=group_size * visits, independent_patients_per_group=group_size,
                               high_baseline_subjects=1, example_high_subject=high_subject,
                               p_value_computed=False,
                               separate_chapter_example=dict(repeat_samples_from_one_subject=6,
                                                             naive_test='pooled Wilcoxon')),
        mixed_model=dict(methods=['MaAsLin2', 'LinDA'], random_effects=['Subject_ID'],
                         random_intercept='(1 | Subject)', fixed_effects=['Group', 'Timepoint', 'Age', 'BMI'],
                         demonstrated_interaction='Group:Timepoint',
                         formula='Group * Timepoint + Age + BMI + (1 | Subject)'),
        other_followup_example=dict(mother_infant_days=[0, 7, 30, 180]),
        fmt=dict(schematic=True, weeks=weeks, baseline_week=0, comparable_donor_strains=traceable_strains,
                 donor_strains_detected=shared_strains, shared_strain_detection_pct=shared_detection_pct,
                 preexisting_shared_strains='report separately and exclude from newly engrafted counts',
                 non_comparable_timepoints='missing, excluded from rate calculation',
                 strain_methods=['inStrain', 'StrainPhlAn4'],
                 community_distances=['Bray–Curtis', 'Aitchison'], distance_references=['baseline', 'donor'])))


def qmp_reversal():
    stages = ('干预前', '干预后')
    load = (10_000_000_000, 2_000_000_000)
    fold_drop = load[0] // load[1]
    taxa = (
        ('Bacteroides', '拟杆菌属', (40, 60), BLUE),
        ('Clostridium', '梭菌属', (40, 20), TEAL),
        ('other', '其余菌', (20, 20), '#BECBD4'),
    )
    absolute = {name: tuple(total * pct // 100 for total, pct in zip(load, proportions))
                for name, _, proportions, _ in taxa}
    superscript = str.maketrans('0123456789', '⁰¹²³⁴⁵⁶⁷⁸⁹')

    def cell_count(value):
        mantissa, exponent = f'{value:.1e}'.split('e')
        return f'{mantissa} × 10{str(int(exponent)).translate(superscript)}'

    def change_pct(values):
        before, after = values
        return float(100 * Fraction(after - before, before))

    s = SVG('09-06-relative-vs-qmp-absolute-load-reversal.svg',
            '绝对定量｜拟杆菌占比上升，实际载量下降',
            '用粪便总菌负荷对测序比例做 QMP 校准，重算同一患者用药前后的菌群数量。')
    pair(s, 663, ('相对丰度｜每条等长为 100%', '组成分母为该样本内计入比例的全部微生物丰度之和'),
         ('绝对丰度｜柱长按实际总载量缩放', '绝对丰度 = 相对丰度 × 流式细胞计数（FCM）总菌负荷'))
    for x, (_, label, _, color) in zip((85, 245, 410), taxa):
        s.rect(x, 269, 22, 15, color, r=3)
        s.text(x + 32, 284, label, 19, INK, weight=700)

    bar_width = 563
    for index, stage in enumerate(stages):
        top = 344 + index * 139
        s.text(84, top + 33, stage, 19, weight=700)
        s.text(846, top + 33, stage, 19, weight=700)
        relative_left, absolute_left = 179, 942
        for name, _, values, color in taxa:
            width = bar_width * values[index] / 100
            s.rect(relative_left, top, width, 52, color, r=0)
            center(s, relative_left + width / 2, top + 34, f'{values[index]}%', 19,
                   INK if name == 'other' else WHITE, 700)
            relative_left += width
            width = bar_width * absolute[name][index] / load[0]
            s.rect(absolute_left, top, width, 52, color, r=0)
            absolute_left += width
        s.text(942, top - 16, f'{cell_count(load[index])} cells/g', 22, INK, weight=700)
    s.text(942, 572, f'干预后总菌数为基线的 1/{fold_drop}', 21, CORAL, weight=700)
    s.text(85, 572, '也可按已知量的外源 Spike-in 与目标读段之比估算绝对量。', 18, MUTED)

    model_taxa = {}
    for index, (name, label, proportions, color) in enumerate(taxa):
        values = absolute[name]
        relative_change = change_pct(proportions)
        absolute_change = change_pct(values)
        model_taxa[name] = dict(relative_abundance_pct=proportions, relative_change_pct=relative_change,
                               absolute_cells_per_g=values, absolute_change_pct=absolute_change)
        if name == 'other':
            continue
        top = 609 + 101 * index
        card(s, 84, top, 669, 83, SKY if index == 0 else MINT, f'{label} {name}',
             (f'{proportions[0]}% → {proportions[1]}%    （相对变化 {relative_change:+g}%）'.replace('-', '−'),),
             color)
        card(s, 846, top, 669, 83, SKY if index == 0 else MINT, f'{label} {name}',
             (f'{cell_count(values[0])} → {cell_count(values[1])} cells/g    （{absolute_change:+g}%）'.replace('-', '−'),),
             color)
    s.foot('算例假定各菌、各时间点裂解与提取回收率相同，测序比例可代表细胞占比，且与流式计数覆盖同一群体。')
    return s.save(dict(
        schematic=True, stages=['before intervention', 'after intervention'], unit='cells/g',
        qmp=dict(load_measurement='flow cytometry (FCM)', total_load_cells_per_g=load,
                 fold_drop=fold_drop, absolute_formula='(relative_abundance_pct / 100) * total_load',
                 relative_abundance_denominator='sum of all included microbial abundances within each sample',
                 assumptions=['equal lysis and extraction recovery across taxa and timepoints',
                              'relative measurements represent cell fractions',
                              'profiling and flow cytometry cover the same microbial population']),
        taxa=model_taxa, spike_in=dict(formula='added_spike_cells_per_g * target_reads / spike_reads',
                                     separate_code_example_cells_per_g=100_000_000,
                                     example_reference='Salinibacter ruber',
                                     pre_extraction=True)))


def ride_mock():
    mock_minimum = 1
    theoretical_recovery_pct = 100
    half_recovery_pct = theoretical_recovery_pct // 2
    gram_positive_taxa = ['Bacillus subtilis', 'Listeria monocytogenes', 'Enterococcus faecalis',
                          'Staphylococcus aureus', 'Lactobacillus fermentum']
    s = SVG('09-06-low-biomass-ride-and-mock-qc.svg',
            '低生物量质控｜用空白查污染，用 Mock 查破壁偏差',
            '当样本 DNA 与试剂背景接近时，采样、提取、建库和测序串扰需要分别排查。')
    pair(s, 663, ('RIDE｜三类阴性空白与测序串扰检查', '低生物量示例：血浆、胎盘、肺泡灌洗液与肿瘤微环境切片'),
         ('ZymoBIOMICS Mock｜已知组成阳性对照', '逐批对照理论组成，观察厚肽聚糖细胞壁成员的回收偏差'))
    controls = (
        ('采样环境 / 棉签空白', '检查环境、采样器具及操作引入的 DNA。', SKY, BLUE),
        ('无样本 DNA 提取空白', '随样本一起提取，检查 Kitome 试剂盒背景。', SKY, BLUE),
        ('无模板 PCR / 建库空白（NTC）', '检查扩增或建库阶段引入的 DNA。', SKY, BLUE),
        ('测序串扰检查｜UDI 与 Index hopping',
         '使用唯一双索引（UDI），跨批平衡分配样本并检查索引错配。', ROSE, CORAL),
    )
    for index, (title, detail, fill, color) in enumerate(controls):
        card(s, 84, 266 + index * 109, 669, 89, fill, title, (detail,), color)
    card(s, 84, 708, 669, 85, SAND, '统一采集与保存',
         ('及时 −80 °C 速冻，或统一使用经验证的保存液（如 OMNIgene-GUT）。',), GOLD)

    card(s, 848, 266, 669, 95, MINT, f'每个测序批次至少 {mock_minimum} 份 Mock',
         ('ZymoBIOMICS Microbial Community Standard（D6300）',), TEAL)
    s.text(848, 408, '革兰氏阳性菌检出比例 / 理论比例', 21, INK, weight=700)
    ruler_x, ruler_w, ruler_y = 906, 540, 482
    midpoint = ruler_x + ruler_w * half_recovery_pct / theoretical_recovery_pct
    s.rect(ruler_x, ruler_y, midpoint - ruler_x, 27, ROSE, r=0)
    s.rect(midpoint, ruler_y, ruler_x + ruler_w - midpoint, 27, C['pale'], r=0)
    s.line(ruler_x, ruler_y + 27, ruler_x + ruler_w, ruler_y + 27, MUTED, 1.5)
    for x, tick in ((ruler_x, 0), (midpoint, half_recovery_pct), (ruler_x + ruler_w, theoretical_recovery_pct)):
        s.line(x, ruler_y + 27, x, ruler_y + 35, MUTED, 1.5)
        center(s, x, ruler_y + 60, f'{tick}%', 17, MUTED)
    s.line(midpoint, 467, midpoint, 508, CORAL, 2, dash='4 4')
    s.line(ruler_x + ruler_w, 467, ruler_x + ruler_w, 508, TEAL, 2)
    s.text(ruler_x + 10, 459, '可能低于理论值一半', 18, CORAL, weight=700)
    s.text(ruler_x + ruler_w + 34, 459, '理论比例基准', 18, TEAL, 'end', 700)

    card(s, 848, 588, 669, 143, ROSE, '仅温和酶解时，厚壁成员易低估',
         ('用珠磨与已知组成的 Mock 检查提取偏差。',
          '、'.join(gram_positive_taxa[:3]),
          '、'.join(gram_positive_taxa[3:])), CORAL)
    card(s, 848, 747, 669, 53, SKY, '按批次核查实测与预期组成', (), BLUE)

    s.foot('左侧前三项是物理空白，第四项是测序设计与诊断。右侧刻度表示正文中的低回收情形与理论基准。')
    return s.save(dict(
        schematic=True, RIDE=dict(reference='Eisenhofer et al. (2019)',
                                  low_biomass_examples=['plasma', 'placenta', 'BALF', 'tumor tissue'],
                                  negative_blanks=[dict(stage='sampling', type='environment or swab blank'),
                                                   dict(stage='extraction', type='sample-free extraction blank',
                                                        checks='Kitome'),
                                                   dict(stage='PCR or library preparation', type='no-template control',
                                                        abbreviation='NTC')],
                                  index_hopping_check=dict(stage='sequencing',
                                                           design='unique dual indexes (UDI) and balanced batches',
                                                           diagnostic='check unexpected index combinations',
                                                           physical_blank=False, risk='high-biomass library carryover'),
                                  checkpoint_count=len(controls), negative_blank_count=3),
        preservation=dict(immediate_freezing_C=-80, validated_preservative_example='OMNIgene-GUT'),
        mock=dict(product='ZymoBIOMICS Microbial Community Standard', catalog_number='D6300', positive_control=True,
                  minimum_per_sequencing_batch=mock_minimum,
                  bias='under-recovery of Gram-positive members with mild enzymatic lysis alone',
                  extraction_check='mechanical bead beating compared with expected mock composition',
                  examples=gram_positive_taxa,
                  quantity='observed proportion / expected proportion',
                  theoretical_reference_pct=theoretical_recovery_pct,
                  chapter_under_recovery_lt_pct_of_expected=half_recovery_pct,
                  measured_product_values=False)))


def functional_validation():
    s = SVG('09-06-picrust2-vs-shotgun-and-causal-validation.svg',
            '微生物组功能｜从参考预测到代谢因果验证',
            '16S 提供预测线索，鸟枪法用样本 DNA 估计功能潜力，干预与质谱检验候选机制。', 950)
    pair(s, 416, ('PICRUSt2｜用参考基因组预测功能', '16S ASV 只有标记序列，基因家族通过参考树推演'),
         ('HUMAnN3｜从鸟枪法读段定量', '依据样本自身宏基因组 DNA 与读段注释估计功能潜力'))
    for left, labels, fill, color in (
        (84, ('16S ASV', '放入参考树', '隐藏状态预测'), LILAC, PURPLE),
        (848, ('鸟枪法读段', '参考比对与注释', '基因 / 通路丰度'), MINT, TEAL),
    ):
        for index, label in enumerate(labels):
            x = left + index * 234
            box(s, x, 268, 201, 55, label, fill, color, size=21)
            if index < len(labels) - 1:
                arrow(s, ((x + 207, 296), (x + 225, 296)), width=1.9)
    card(s, 84, 343, 669, 116, LILAC, '隐藏状态预测基因家族和 16S 拷贝数（GCN）',
         ('用预测的 16S GCN 归一化 ASV 丰度，再加权汇总基因家族。',
          '由预测的基因家族丰度进一步推断通路。'), PURPLE)
    card(s, 84, 469, 669, 103, LILAC, '参考覆盖与菌株分辨率限制预测',
         ('同种菌株可有不同质粒、水平转移基因或代谢酶。',
          '缺乏近缘参考的未培养分支，预测不确定性更高。'), PURPLE)
    card(s, 848, 348, 669, 116, MINT, '读段覆盖和注释支持基因潜力定量',
         ('可见的功能基因取决于读段覆盖、参考与注释质量。',
          '代谢物浓度与活性需另行测定。'), TEAL)
    s.text(849, 513, '输出用途｜比较基因及通路的 DNA 丰度', 19, TEAL, weight=700)

    s.panel(48, 585, 1504, 269, 'C', '从候选关联到机制检验',
            '多队列先检查批次与表型交叉，再用 MMUPHin 做批次校正与 Meta 合并。')
    s.text(85, 699, '独立留出验证（LODO）：每轮留出一个队列，其余队列拟合，再在留出队列评估。', 18, MUTED)
    stages = (
        ('多组学筛出候选', ('鸟枪法 + QMP + 血清 / 粪便代谢组', '联系菌株、功能基因和代谢物。'), SKY, BLUE),
        ('对照定植与回补', ('无菌小鼠或抗生素清扫定植模型', '对照比较单菌、突变株或回补株。'), SAND, GOLD),
        ('靶向质谱定量', ('SCFA、次级胆汁酸、色氨酸吲哚衍生物', '比较干预后读数能否重现或恢复。'), MINT, TEAL),
    )
    for index, (title, detail, fill, color) in enumerate(stages):
        x = 84 + index * 490
        card(s, x, 718, 455, 117, fill, title, detail, color)
        if index < len(stages) - 1:
            arrow(s, ((x + 461, 776), (x + 480, 776)), width=2.1)
    s.foot('若中心 A 全是病例、中心 B 全是对照，中心与表型完全混杂，无法从该设计中分离两种效应。')
    return s.save(dict(
        schematic=True, PICRUSt2=dict(input='16S ASVs', steps=['reference phylogenetic placement',
                                                              'hidden-state prediction of gene-family and 16S copy numbers',
                                                              'normalize ASV abundance by predicted 16S gene copy number',
                                                              'aggregate gene-family abundance and infer pathways'],
                                     evidence='exploratory functional prediction',
                                     blind_spots=['strain-specific genes', 'plasmids and horizontal transfer',
                                                  'poorly represented uncultivated lineages']),
        HUMAnN3=dict(input='shotgun metagenomic DNA reads', steps=['map and annotate sample reads',
                                                                 'quantify gene families and pathways'],
                     evidence='DNA-level functional potential',
                     measured_metabolite_concentration=False, measured_activity=False),
        cross_cohort=dict(method='MMUPHin', alternative='ConQuR', tasks=['batch correction', 'meta-analysis'],
                          validation='leave-one-dataset-out (LODO)',
                          validation_design='hold out one dataset at a time and evaluate after fitting on the others',
                          example_confounders=['age', 'BMI', 'diet', 'region'],
                          complete_confounding_example={'center A': 'cases only', 'center B': 'controls only'}),
        causal_validation=dict(
            stages=['multi-omics association', 'controlled colonization and add-back', 'targeted mass spectrometry'],
            association_inputs=['shotgun metagenomics', 'QMP', 'serum or fecal metabolomics'],
            models=['germ-free mouse', 'antibiotic-depleted colonization model'],
            comparisons=['cultured isolate', 'gene-knockout mutant', 'add-back or complementation'],
            targeted_metabolites=['short-chain fatty acids (SCFA)', 'secondary bile acids',
                                  'tryptophan-derived indoles'])))


FIGURES = (strain_ani, cooccurrence, longitudinal, qmp_reversal, ride_mock, functional_validation)


def audit(paths, report):
    from geometry import audit_svg

    preview_dir = Path(tempfile.mkdtemp(prefix='meta-g56-preview-'))
    results = []
    for path in paths:
        root = ET.parse(path).getroot()
        result = audit_svg(path, root, preview_dir=preview_dir)
        result['model_valid'] = isinstance(json.loads(root.attrib['data-model']), dict)
        results.append(result)
        counts = ' '.join(f'{name}={len(result[name])}' for name in ISSUES)
        print(f"{path.name} xml_valid={result['xml_valid']} {counts}")
    payload = dict(render_engine='librsvg / Pango', preview_dir=str(preview_dir), figures=results)
    report.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    print(f'PNG previews: {preview_dir}')
    return all(result['xml_valid'] and result['model_valid'] and result['width'] == 1600
               and not any(result[name] for name in ISSUES) for result in results)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--audit', type=Path, help='render PNG previews and write the SVG geometry report')
    args = parser.parse_args()
    paths = [plot() for plot in FIGURES]
    if args.audit:
        return 0 if audit(paths, args.audit) else 1
    for path in paths:
        print(path.name)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
