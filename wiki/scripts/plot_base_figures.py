#!/usr/bin/env python3
"""Build the five public-foundation teaching SVGs with editable text."""
from fractions import Fraction
from math import log10, sqrt
from statistics import mean, median, stdev
import xml.etree.ElementTree as ET

from plot_gs_g12 import C, ROOT, SVG, axes, card, center, key, pair, table

OUT = ROOT / '00-公共基座/assets'
TEAL, BLUE, CORAL, GOLD = (C[name] for name in ('teal', 'blue', 'coral', 'gold'))
INK, MUTED, GRID = (C[name] for name in ('ink', 'muted', 'grid'))
MINT, SKY, ROSE, SAND = '#E8F3F0', '#EBF1F7', '#F7ECE8', '#F6F0E3'
WHITE = '#FFFFFF'
LEFT, RIGHT, WIDTH = 85, 845, 670


def save(s, model):
    s.model(model)
    ET.indent(s.root, space='  ')
    path = OUT / s.name
    ET.ElementTree(s.root).write(path, encoding='utf-8', xml_declaration=True)
    return path


def coordinate_ruler(s, first, last, x, y, step):
    for index in range(first, last + 1):
        start = x + (index - first) * step
        emphasized = index == 10
        fill = TEAL if emphasized else SKY if index >= 8 else WHITE
        s.rect(start, y, step, 44, fill, GRID, r=0)
        center(s, start + step / 2, y + 29, index, 19, WHITE if emphasized else INK, 700)
    for gap in range(first - 1, last + 1):
        position = x + (gap - first + 1) * step
        s.line(position, y + 44, position, y + 53, MUTED)
        center(s, position, y + 76, gap, 17, TEAL if gap in (9, 10) else MUTED)


def coordinates():
    s = SVG('00-coordinate-0based-vs-1based.svg', '基因组坐标、负链拼接与 CDS phase',
            '同一段物理序列可以用格子或缝隙计数；负链的转录顺序由链方向决定。', 850)
    pair(s, 575, ('两套坐标｜格子与缝隙', '1-based [start, end] 计格子；0-based [start, end) 计缝隙'),
         ('负链顺序与跨段密码子', '外显子坐标按基因组递增书写；CDS phase 按转录方向计算'))

    s.text(LEFT, 282, '全尺｜12 个物理碱基', 21, INK, weight=700)
    coordinate_ruler(s, 1, 12, 110, 302, 51)
    s.text(LEFT, 420, '局部放大｜第 8–13 格（向右延伸 1 格）', 21, INK, weight=700)
    coordinate_ruler(s, 8, 13, 110, 440, 102)
    table(s, (85, 318, 542, 755), 544, 35,
          ('坐标体系', '第 10 格（1 bp）', '第 11–20 格（10 bp）'),
          [('1-based 闭合', '[10, 10]', '[11, 20]'),
           ('0-based 半开', '[9, 10)', '[10, 20)')], highlights=(1,))
    card(s, LEFT, 660, WIDTH, 53, MINT, 'GFF/GTF → BED：start − 1，end 不变', ())

    s.text(RIGHT, 282, '负链两外显子', 21, INK, weight=700)
    s.text(1190, 282, 'CDS phase 算例', 21, INK, weight=700)
    s.line(1171, 266, 1171, 586, GRID)
    s.line(857, 321, 1145, 321, MUTED, 1.7, arrow=True)
    center(s, 1001, 309, '基因组坐标递增', 17, MUTED)
    s.line(988, 372, 1017, 372, MUTED, 1.7)
    exons = {'E1': [100, 150], 'E2': [300, 350]}
    for x, (exon, (start, end)), fill, color in zip((854, 1017), exons.items(), (SKY, MINT), (BLUE, TEAL)):
        s.rect(x, 347, 134, 50, fill, GRID, r=7)
        center(s, x + 67, 378, f'{exon} [{start}, {end}]', 17, color, 700)
    s.line(1148, 431, 857, 431, MUTED, 2, arrow=True)
    center(s, 1002, 465, '转录方向  350 → 100', 19, INK, 700)
    s.text(RIGHT, 523, '成熟序列', 18, MUTED)
    s.text(RIGHT, 557, 'revcomp(E2) + revcomp(E1)', 20, TEAL, weight=700)

    phases = []
    for y, length, fill, color in ((305, 100, SAND, GOLD), (450, 102, MINT, TEAL)):
        remainder = length % 3
        phase = (3 - remainder) % 3
        phases.append(dict(upstream_cds_bp=length, remainder=remainder, phase=phase))
        card(s, 1189, y, 326, 126, fill, f'上游累计 {length} bp',
             (f'余 {remainder} bp，下一段补 {phase} bp' if remainder else '余 0 bp，下一段从整码开始',
              f'phase = (3 − {remainder}) mod 3 = {phase}' if remainder else 'phase = 0'), color)
    card(s, RIGHT, 611, WIDTH, 102, SKY, 'phase 由上游累计 CDS 长度决定',
         ('下一段跨过的碱基数由阅读框决定，与内含子长短无关。',), BLUE)
    s.foot('上方编号标记格子中心，下方编号标记格子间边界。外显子图不按基因组距离等比例绘制。')
    return save(s, dict(physical_base_indices=list(range(1, 13)), gap_indices=list(range(13)),
                        zoom_physical_base_indices=list(range(8, 14)), zoom_gap_indices=list(range(7, 14)),
                        intervals=[dict(one_based_closed=[10, 10], zero_based_half_open=[9, 10], length_bp=1),
                                   dict(one_based_closed=[11, 20], zero_based_half_open=[10, 20], length_bp=10)],
                        gff_gtf_to_bed=dict(start_offset=-1, end_offset=0), strand='-', exons=exons,
                        transcription_direction=[350, 100], transcript_order=['E2', 'E1'],
                        mature_sequence='revcomp(E2) + revcomp(E1)', phases=phases))


# From R stats::power.t.test(n=n, delta=1, sd=1.2, sig.level=.05, type="two.sample").
# The fixed teaching series keeps figure generation independent of R.
POWER_N = (*range(2, 24, 2), 23, *range(24, 49, 2))
POWER = (
    .076082293918, .168213932085, .256879731334, .341981089406, .422295852596,
    .496762569337, .564735061457, .625949972157, .680443063582, .728465504787,
    .770412471554, .789256211543, .806766148173, .838052130912, .864807312804,
    .887557173446, .906800532836, .923000070795, .936577183802, .947910012296,
    .957333707386, .965142210018, .971590987084, .976900309446, .981258769745,
)


def replication_and_power():
    s = SVG('00-design-replication-and-power.svg', '实验设计｜独立重复、配对与功效',
            '配对利用同一供体的处理差值；有效样本量取决于独立实验单元。', 910)
    pair(s, 635, ('同一处理效应，两种标准误', '供体 A / B / C 同时有对照与处理记录；平均差为 +1.0000'),
         ('功效曲线与设计陷阱', '两独立组 t 检验（双侧）；α = 0.05，目标差 Δ = 1.0，组内 SD = 1.2'))

    donors = ('A', 'B', 'C')
    control, treatment = (2.0, 6.0, 10.0), (2.8, 7.0, 11.2)
    diffs = tuple(float(Fraction(str(b)) - Fraction(str(a))) for a, b in zip(control, treatment))
    sd_ctrl, sd_trt, sd_diff = map(stdev, (control, treatment, diffs))
    se_unpaired = sqrt((sd_ctrl**2 + sd_trt**2) / len(donors))
    se_paired = sd_diff / sqrt(len(donors))
    change = mean(diffs)
    t_unpaired, t_paired = change / se_unpaired, change / se_paired
    _, yval = axes(s, 132, 307, 315, 207, (), (0, 3, 6, 9, 12), 1, 12, '条件', '表达量')
    for donor, before, after, color in zip(donors, control, treatment, (BLUE, TEAL, GOLD)):
        s.line(222, yval(before), 340, yval(after), color, 2.5)
        s.circle(222, yval(before), 6.5, color, WHITE)
        s.circle(340, yval(after), 6.5, color, WHITE)
        before_offset = 23 if donor == 'B' else 6
        after_offset = 23 if donor == 'A' else 6
        s.text(203, yval(before) + before_offset, f'{donor}  {before:.1f}', 18, color, 'end', 700)
        s.text(357, yval(after) + after_offset, f'{after:.1f}', 18, color, weight=700)
    center(s, 222, 544, '对照', 18, MUTED)
    center(s, 340, 544, '处理', 18, MUTED)

    table(s, (476, 548, 660, 755), 301, 42, ('供体', '处理 − 对照', '差值'),
          [(donor, f'{b:.1f} − {a:.1f}', f'{diff:+.1f}')
           for donor, a, b, diff in zip(donors, control, treatment, diffs)])
    s.text(476, 500, f'对照 SD = {sd_ctrl:.4f}', 18, INK)
    s.text(476, 529, f'处理 SD = {sd_trt:.4f}', 18, INK)
    s.text(476, 558, f'差值 SD = {sd_diff:.4f}', 18, TEAL, weight=700)
    card(s, LEFT, 632, 324, 123, ROSE, '非配对｜混入基线差异',
         (f'SE_unpaired = {se_unpaired:.4f}', f't = {t_unpaired:.4f}'), CORAL)
    card(s, 429, 632, 326, 123, MINT, '配对｜比较供体内差值',
         (f'SE_paired = {se_paired:.4f}', f't = {t_paired:.4f}'))

    xval, yval = axes(s, 901, 318, 288, 220, (10, 20, 30, 40), (0, .2, .4, .6, .8, 1),
                      48, 1, '每组样本量 n', '统计功效（1 − β）')
    target = .80
    s.line(901, yval(target), 1189, yval(target), CORAL, 2.2, dash='7 5')
    s.poly([(xval(n), yval(p)) for n, p in zip(POWER_N, POWER)], TEAL, 3)
    n_first = next(n for n, power in zip(POWER_N, POWER) if power >= target)
    s.circle(xval(n_first), yval(POWER[POWER_N.index(n_first)]), 6, TEAL, WHITE)
    key(s, RIGHT, 641, '目标功效 0.80', CORAL, '7 5')
    s.text(RIGHT, 676, f'达到 0.80 需约 {n_first} 个 / 组', 19, TEAL, weight=700)

    card(s, 1210, 278, 305, 140, SAND, '伪重复',
         ('单供体取 500 个细胞。', '独立实验单元仍只有 1 个。'), GOLD)
    card(s, 1210, 432, 305, 163, ROSE, '处理与批次完全混杂',
         ('Batch 1：全对照（5 只）', 'Batch 2：全处理（5 只）',
          '处理效应与批次效应无法拆分。'), CORAL)
    card(s, 1210, 609, 305, 146, SKY, '低功效下的显著结果',
         ('正文示例功效仅 10%–20%。', 'Type M：效应量夸大', 'Type S：效应符号反转'), BLUE)
    s.foot('功效曲线使用正文两独立组参数，按 R stats::power.t.test 默认双侧设置计算。')
    return save(s, dict(donors=donors, control=control, treatment=treatment, paired_differences=diffs,
                        mean_difference=change, sample_SD=dict(control=sd_ctrl, treatment=sd_trt, differences=sd_diff),
                        SE_unpaired=se_unpaired, t_unpaired=t_unpaired, SE_paired=se_paired, t_paired=t_paired,
                        display=dict(SD=['4.0000', '4.2000', '0.2000'], SE_unpaired='3.3486', t_unpaired='0.2986',
                                     SE_paired='0.1155', t_paired='8.6603'),
                        power=dict(test='two.sample t', alternative='two.sided', strict=False, alpha=.05,
                                   delta=1.0, sd=1.2, target=target, n_per_group=POWER_N, values=POWER,
                                   first_integer_n_at_target=n_first),
                        pseudoreplication=dict(donors=1, cells=500),
                        batches={'Batch 1': dict(control=5, treatment=0), 'Batch 2': dict(control=0, treatment=5)},
                        batch_design_rank_deficiency=1,
                        low_power_example_range=[.10, .20],
                        low_power_errors={'Type M': 'magnitude exaggeration', 'Type S': 'sign reversal'}))


def histogram(s, x, y, heights, color, tail=()):
    for index, amount in enumerate(heights):
        fill = CORAL if index in tail else color
        s.rect(x + 15 * index, y - 6 * amount, 12, 6 * amount, fill, r=0)
    s.line(x - 4, y, x + 15 * len(heights), y, MUTED)


def testing_and_resampling():
    s = SVG('00-testing-fdr-and-resampling.svg', '假设检验｜多重比较与重采样',
            '多重比较改变拒绝阈值；重采样方式由检验或区间估计的目标决定。', 935)
    pair(s, 660, ('五基因算例｜Bonferroni 与 BH-FDR', '原始 P 与各阶位阈值绘于同一对数轴；调整结果见下表'),
         ('Permutation (+1) 与整块 Bootstrap', '打乱标签构造零分布；整块有放回重抽估计区间'))

    q = Fraction('.05')
    pvals = [Fraction(p) for p in ('0.004', '0.012', '0.030', '0.200', '0.800')]
    m = len(pvals)
    ranks = tuple(range(1, m + 1))
    bonf_cutoff = q / m
    bh_cutoffs = [rank * q / m for rank in ranks]
    bonf_adjusted = [min(1, m * p) for p in pvals]
    ratios = [min(1, m * p / rank) for p, rank in zip(pvals, ranks)]
    bh_adjusted = [min(ratios[i:]) for i in range(m)]
    bonf_passing = [rank for rank, p in zip(ranks, pvals) if p <= bonf_cutoff]
    bh_last = max(rank for rank, p, cutoff in zip(ranks, pvals, bh_cutoffs) if p <= cutoff)
    bh_passing = list(range(1, bh_last + 1))

    xval, log_y = axes(s, 148, 317, 577, 217, ranks, (), 5.5, 0,
                       '原始 P 排名 k', '原始 P 与拒绝阈值（log₁₀ 刻度）', xmin=.5, ymin=log10(.003))
    for value in (.004, .01, .05, .2, 1):
        py = log_y(log10(value))
        s.line(148, py, 725, py, GRID)
        s.text(134, py + 5, f'{value:g}', 16, MUTED, 'end')
    s.line(148, log_y(log10(float(bonf_cutoff))), 725, log_y(log10(float(bonf_cutoff))), CORAL, 2, dash='7 5')
    # Each horizontal step is centered on its integer rank.
    steps = [(xval(rank + edge), log_y(log10(float(cutoff))))
             for rank, cutoff in zip(ranks, bh_cutoffs) for edge in (-.5, .5)]
    s.poly(steps, TEAL, 2.5)
    for rank, p in zip(ranks, pvals):
        s.circle(xval(rank), log_y(log10(float(p))), 6.5, INK, WHITE)
    s.circle(94, 618, 5, INK)
    s.text(108, 625, '原始 P', 18, INK)
    key(s, 222, 625, 'Bonferroni 0.010', CORAL, '7 5')
    key(s, 465, 625, 'BH (k/5) × 0.05', TEAL)

    table(s, (85, 158, 302, 458, 620, 755), 643, 25,
          ('k', '原始 P', 'BH 阈值', 'Bonf. padj', 'BH padj'),
          [(rank, f'{p:.3f}', f'{cutoff:.3f}', f'{bonf:.3f}', f'{bh:.3f}')
           for rank, p, cutoff, bonf, bh in zip(ranks, pvals, bh_cutoffs, bonf_adjusted, bh_adjusted)],
          highlights=(0, 1, 2))
    s.text(LEFT, 810, 'Bonferroni 通过 1 个（0.020）；BH 通过 3 个（0.020 / 0.030 / 0.050）',
           18, TEAL, weight=700)

    perm_heights = (1, 2, 3, 5, 7, 9, 10, 9, 7, 5, 3, 2, 1)
    boot_heights = (1, 2, 4, 6, 8, 10, 9, 8, 5, 4, 2, 2, 1)
    s.rect(RIGHT, 274, WIDTH, 252, SKY, r=12)
    s.text(866, 309, 'Permutation｜检验 H₀', 22, BLUE, weight=700)
    s.text(866, 357, '无放回打乱标签；配对时区组内洗牌。', 18, INK)
    s.text(866, 400, 'P = (1 + k)/(B + 1)', 24, BLUE, weight=700)
    s.text(866, 435, 'k 为 |T| 至少与观测值一样大的次数。', 18, INK)
    s.text(866, 485, 'B = 1000，k = 0 → P = 1/1001', 19, BLUE, weight=700)
    histogram(s, 1293, 429, perm_heights, BLUE, tail=(0, 1, 11, 12))
    center(s, 1389, 460, 'H₀ 零分布（示意）', 17, MUTED)

    s.rect(RIGHT, 547, WIDTH, 250, MINT, r=12)
    s.text(866, 582, 'Bootstrap｜估计 95% CI', 22, TEAL, weight=700)
    s.text(866, 630, '有放回抽完整供体 / 区组，保持样本量。', 18, INK)
    s.text(866, 668, '原样本 A、B、C → 某次重抽 B、B、A', 18, INK)
    s.text(866, 710, '每次带走供体内的全部细胞或配对记录。', 18, INK)
    s.text(866, 757, '百分位区间：重抽统计量的 2.5%–97.5%', 19, TEAL, weight=700)
    histogram(s, 1293, 687, boot_heights, TEAL)
    for x in (1312, 1470):
        s.line(x, 696, x, 711, TEAL, 2)
    s.line(1312, 705, 1470, 705, TEAL, 2)
    center(s, 1391, 738, '重抽分布（示意）', 17, MUTED)
    s.foot('左图使用原始 P 绘图，括号内列的是调整后 P；右图直方条仅表示分布与统计用途。')
    return save(s, dict(m=m, ranks=ranks, alpha=float(q), fdr_target=float(q), p_raw=list(map(float, pvals)),
                        bonferroni_threshold=float(bonf_cutoff), bonferroni_adjusted=list(map(float, bonf_adjusted)),
                        bonferroni_rejected_ranks=bonf_passing, bh_thresholds=list(map(float, bh_cutoffs)),
                        bh_ratios=list(map(float, ratios)), bh_adjusted=list(map(float, bh_adjusted)),
                        bh_last_passing_rank=bh_last, bh_rejected_ranks=bh_passing,
                        permutation=dict(label_replacement=False, paired_shuffle='within block', formula='(1+k)/(B+1)',
                                         B=1000, k=0, p_exact='1/1001', p=1 / 1001,
                                         schematic_bin_heights=perm_heights),
                        bootstrap=dict(replacement=True, unit='whole donor or block', CI_level=.95,
                                       percentile_bounds=[.025, .975], example_original=['A', 'B', 'C'],
                                       example_resample=['B', 'B', 'A'], schematic_bin_heights=boot_heights)))


def glm_roc_pr():
    s = SVG('00-glm-roc-pr-and-leakage.svg', '分类评估｜稀有阳性与嵌套验证',
            '阳性与阴性为 1:99；同一阈值下，ROC 和 PR 回答不同的评估问题。', 955)
    pair(s, 680, ('同一个阈值｜ROC 与 Precision–Recall', '10 阳性 + 990 阴性；实际阳性率为 0.01'),
         ('嵌套交叉验证与协变量因果方向', '每次只用训练折拟合预处理、筛选特征与选择模型'))

    tp, fp, fn, tn = 9, 41, 1, 949
    positives, negatives, flagged = tp + fn, tn + fp, tp + fp
    tpr, fpr, specificity = tp / positives, fp / negatives, tn / negatives
    precision, false_alerts = tp / flagged, fp / flagged
    prevalence = positives / (positives + negatives)

    table(s, (85, 305, 525, 755), 270, 33, ('预测结果', '实际阳性（10）', '实际阴性（990）'),
          [('阳性预警（50）', f'TP = {tp}', f'FP = {fp}'),
           ('未预警（950）', f'FN = {fn}', f'TN = {tn}')], highlights=(0,))
    a_x, a_y = axes(s, 132, 432, 248, 151, (0, .5, 1), (0, .5, 1), 1, 1, 'FPR', 'ROC · TPR')
    b_x, b_y = axes(s, 493, 432, 248, 151, (0, .5, 1), (0, .5, 1), 1, 1, 'Recall（TPR）', 'PR · Precision')
    s.line(a_x(0), a_y(0), a_x(1), a_y(1), MUTED, 1.5, dash='6 5')
    s.line(b_x(0), b_y(prevalence), b_x(1), b_y(prevalence), MUTED, 1.5, dash='6 5')
    s.circle(a_x(fpr), a_y(tpr), 7, BLUE, WHITE)
    s.circle(b_x(tpr), b_y(precision), 7, TEAL, WHITE)
    s.text(85, 679, f'TPR = {tpr:.1%}，FPR = {fpr:.2%}', 19, BLUE, weight=700)
    s.text(85, 710, f'Specificity = {specificity:.2%}', 18, INK)
    s.text(85, 741, 'ROC 随机 AUC = 0.50', 18, MUTED)
    s.text(451, 679, f'Precision = {tp}/{flagged} = {precision:.1%}', 19, TEAL, weight=700)
    s.text(451, 710, f'PR 随机基线 = {prevalence:.2f}', 18, MUTED)
    s.rect(451, 731, 288 * precision, 17, TEAL, r=0)
    s.rect(451 + 288 * precision, 731, 288 * false_alerts, 17, CORAL, r=0)
    s.text(451, 778, f'{tp} 个真阳性', 17, TEAL, weight=700)
    s.text(739, 778, f'{fp}/{flagged} = {false_alerts:.0%} 假警报', 17, CORAL, 'end', 700)

    card(s, RIGHT, 270, WIDTH, 89, ROSE, '全集先筛 Top K / 缩放 → CV',
         ('评估折的信息提前进入特征选择或预处理，造成数据泄漏。',), CORAL)
    s.rect(RIGHT, 380, WIDTH, 277, MINT, r=12)
    s.text(865, 415, 'Outer Fold｜每次划分外层训练折与测试折', 22, TEAL, weight=700)
    s.rect(865, 436, 438, 99, WHITE, GRID, r=8)
    s.text(882, 465, '外层训练折  →  Inner CV 调参', 19, TEAL, weight=700)
    pipeline = ('Impute', 'Scale', 'Select', 'Model')
    for index, step in enumerate(pipeline):
        x = 881 + index * 105
        s.rect(x, 484, 84, 35, MINT, r=7)
        center(s, x + 42, 507, step, 16, TEAL, 700)
        if index < len(pipeline) - 1:
            center(s, x + 94, 507, '→', 16, MUTED)
    s.rect(1324, 436, 171, 99, SKY, GRID, r=8)
    center(s, 1409.5, 475, '外层测试折', 19, BLUE, 700)
    center(s, 1409.5, 508, '留待最终评估', 16, BLUE)
    s.line(1084, 536, 1084, 556, MUTED, 1.5, arrow=True)
    s.line(1409, 536, 1409, 556, MUTED, 1.5, arrow=True)
    s.rect(865, 560, 438, 49, WHITE, GRID, r=8)
    center(s, 1084, 590, '用最佳参数在整个外层训练折重拟合', 18, TEAL, 700)
    s.line(1305, 584, 1322, 584, MUTED, 1.5, arrow=True)
    s.rect(1324, 560, 171, 49, BLUE, r=8)
    center(s, 1409.5, 590, '预测与评估', 18, WHITE, 700)
    s.text(867, 638, '每个内层验证折只应用其对应训练折拟合的流水线。', 17, INK)

    card(s, RIGHT, 681, 326, 123, SKY, 'Confounder｜混杂因子',
         ('X ← Z → Y', '控制 Z，阻断混杂路径。'), BLUE)
    card(s, 1189, 681, 326, 123, SAND, 'Collider｜对撞因子',
         ('X → C ← Y', '控制 C 会引入虚假相关。'), GOLD)
    s.foot('散点对应一个阈值。虚线是随机基线；曲线面积需要全阈值预测结果。')
    return save(s, dict(total=positives + negatives, positives=positives, negatives=negatives,
                        positives_to_negatives=[1, 99], prevalence=prevalence, flagged=flagged,
                        confusion_matrix=dict(TP=tp, FP=fp, FN=fn, TN=tn), TPR=tpr, recall=tpr, FPR=fpr,
                        specificity=specificity, precision=precision, false_alert_fraction=false_alerts,
                        roc_point=[fpr, tpr], pr_point=[tpr, precision], roc_random_auc=.50, pr_random_auc=prevalence,
                        display=dict(TPR='90.0%', FPR='4.14%', specificity='95.86%', precision='18.0%',
                                     false_alerts='82%'),
                        nested_cv=dict(leakage='full-data feature selection or scaling before CV',
                                       pipeline=pipeline, tune_on='inner CV within outer training fold',
                                       refit_on='outer training fold', evaluate_on='outer test fold'),
                        covariates=dict(confounder=dict(edges=[['Z', 'X'], ['Z', 'Y']], adjust='Z'),
                                        collider=dict(edges=[['X', 'C'], ['Y', 'C']], avoid_adjusting='C'))))


def boxplot(s, x, yval, values, color, fill):
    ordered = sorted(values)
    half = len(ordered) // 2
    q1, q2, q3 = median(ordered[:half]), median(ordered), median(ordered[half:])
    iqr = q3 - q1
    inliers = [value for value in ordered if q1 - 1.5 * iqr <= value <= q3 + 1.5 * iqr]
    low, high = min(inliers), max(inliers)
    s.line(x, yval(low), x, yval(high), color, 2)
    for value in (low, high):
        s.line(x - 13, yval(value), x + 13, yval(value), color, 2)
    s.rect(x - 22, yval(q3), 44, yval(q1) - yval(q3), fill, color, r=0, stroke_width=1.7)
    s.line(x - 22, yval(q2), x + 22, yval(q2), color, 2)
    return dict(q1=q1, median=q2, q3=q3, lower_whisker=low, upper_whisker=high)


def gradient(s, name, colors):
    fill = ET.SubElement(s.root.find('defs'), 'linearGradient',
                         id=name, x1='0%', x2='100%', y1='0%', y2='0%')
    for index, color in enumerate(colors):
        ET.SubElement(fill, 'stop', offset=f'{index / (len(colors) - 1):.8f}', attrib={'stop-color': color})
    return f'url(#{name})'


def visualization():
    s = SVG('00-visualization-encoding-and-traps.svg', '可视化｜显示分布，保留零基线',
            '同样的均值和 SD 可以来自不同的分布；基线与色阶会改变读者看到的差异。', 925)
    pair(s, 650, ('均值 ± SD 相同，分布各异', '三组构造示例，每组 n = 8；共同纵轴范围 0–10'),
         ('截断基线与误导性色阶', '柱长依赖基线；连续数值色阶需要有序的感知亮度'))

    # Construct points with the chapter's distribution shapes and exact sample moments.
    n, target_mean, target_sd = 8, 5.0, 2.0
    target_ss = (n - 1) * target_sd**2
    a_offsets = (-3.2, -1.6, -1, -.45, .45, 1, 1.6, 3.2)
    a = [target_mean + offset * sqrt(target_ss / sum(v**2 for v in a_offsets)) for offset in a_offsets]
    b_offsets = (1.72, 1.82, 1.92)
    b_offsets = (*b_offsets, sqrt(target_ss / 2 - sum(v**2 for v in b_offsets)))
    b = [target_mean + sign * offset for sign in (-1, 1) for offset in b_offsets]
    outlier = 9.9
    c_center = (n * target_mean - outlier) / (n - 1)
    c_offsets = range(-3, 4)
    c_ss = target_ss - (outlier - target_mean)**2 - (n - 1) * (c_center - target_mean)**2
    c = [c_center + offset * sqrt(c_ss / sum(v**2 for v in c_offsets)) for offset in c_offsets] + [outlier]
    groups = dict(A=a, B=b, C=c)
    s.text(LEFT, 282, 'Dynamite 柱图', 22, INK, weight=700)
    s.text(402, 282, '原始点（构造）＋箱线', 22, INK, weight=700)
    xa, ya = axes(s, 130, 330, 203, 244, (), (0, 2, 4, 6, 8, 10),
                  3.5, 10, '均值 ± SD', '观测值', xmin=.5)
    xb, yb = axes(s, 431, 330, 287, 244, (), (0, 2, 4, 6, 8, 10),
                  3.5, 10, '构造观测值与箱线', '观测值', xmin=.5)
    boxes = {}
    for index, ((group, values), (color, fill)) in enumerate(zip(groups.items(), ((BLUE, SKY), (TEAL, MINT), (CORAL, ROSE))), 1):
        # Identical moments are intentional, so the three summary bars share a fill.
        avg, sd = mean(values), stdev(values)
        px, py = xa(index), ya(avg)
        s.rect(px - 18, py, 36, ya(0) - py, BLUE, r=0)
        s.line(px, ya(avg - sd), px, ya(avg + sd), INK, 1.7)
        for bound in (avg - sd, avg + sd):
            s.line(px - 11, ya(bound), px + 11, ya(bound), INK, 1.7)

        px = xb(index)
        boxes[group] = boxplot(s, px - 11, yb, values, color, fill)
        for jitter, value in zip((5, 19, 9, 27, 9, 23, 11, 25), values):
            s.circle(px + jitter, yb(value), 5, color, WHITE, 1.25)
        center(s, xa(index), 604, group, 18, INK, 700)
        center(s, px, 604, group, 18, color, 700)
    s.text(748, yb(outlier) - 10, '9.9', 17, CORAL, 'end', 700)
    card(s, LEFT, 669, WIDTH, 110, SKY, '每组均为 5.0 ± 2.0（均值 ± SD）',
         ('A：单峰，集中在 5 附近；B：双峰，集中在 3 和 7 附近。',
          'C：7 点聚在 4.3 附近，1 点位于 9.9。'), BLUE)

    comparison = (.81, .84)
    full_base, truncated_base = 0, .80
    relative_difference = (Fraction('.84') - Fraction('.81')) / Fraction('.81')
    length_ratio = (Fraction('.84') - Fraction('.80')) / (Fraction('.81') - Fraction('.80'))
    s.text(RIGHT, 280, '同一组数值，两种柱长', 21, INK, weight=700)
    for x, xmin, ymax, ticks, title, color in (
        (912, full_base, 1, (0, .25, .5, .75, 1), '从 0 起画', TEAL),
        (1247, truncated_base, .85, (.80, .82, .84), '从 0.80 截断', CORAL),
    ):
        xval, yval = axes(s, x, 339, 237, 141, (), ticks, 2.5, ymax, title, '数值', xmin=.5, ymin=xmin)
        for index, value in enumerate(comparison, 1):
            px, py = xval(index), yval(value)
            s.rect(px - 23, py, 46, yval(xmin) - py, color, r=0)
            center(s, px, 511, f'{value:.2f}', 18, color, 700)
    s.text(RIGHT, 575, f'实际相对差 = {float(relative_difference):.1%}', 19, TEAL, weight=700)
    s.text(1190, 575, f'截断后柱长比 = {length_ratio}×', 19, CORAL, weight=700)
    s.line(RIGHT, 600, 1515, 600, GRID)

    jet = ('#000080', '#0000FF', '#0080FF', '#00FFFF', '#80FF80', '#FFFF00', '#FF8000', '#FF0000', '#800000')
    viridis = ('#440154', '#472D7B', '#3B528B', '#2C728E', '#21918C', '#28AE80', '#5EC962', '#ADDC30', '#FDE725')
    okabe_ito = ('#000000', '#E69F00', '#56B4E9', '#009E73', '#F0E442', '#0072B2', '#D55E00', '#CC79A7')
    for y, label, note, colors, grad_id in (
        (621, 'Rainbow / Jet', '亮带制造伪边界', jet, 'jet'),
        (674, 'Viridis', '亮度均匀递增', viridis, 'viridis'),
    ):
        s.text(RIGHT, y + 11, label, 18, INK, weight=700)
        s.text(RIGHT, y + 32, note, 15, MUTED)
        s.rect(1020, y, 494, 25, gradient(s, grad_id, colors), r=0)
    s.text(RIGHT, 749, 'Okabe–Ito', 18, INK, weight=700)
    for index, fill in enumerate(okabe_ito):
        s.rect(1020 + 63 * index, 729, 53, 25, fill, r=0)
    s.text(1020, 780, '连续色阶从低到高；分类色块无数值顺序。', 17, MUTED)
    s.foot('散点为构造数据；箱线为中位数、四分位数与 1.5 × IQR 须。截断视图仅用于演示柱长失真。')
    return save(s, dict(n_per_group=n, mean=target_mean, sample_SD=target_sd, error_bars='mean ± sample SD',
                        data_kind='constructed teaching examples matching chapter shapes and moments',
                        groups=groups, exposed_points=24, B_clusters_near=[3, 7], C_cluster_size=7,
                        C_cluster_mean=c_center, C_outlier=outlier, boxplot_whisker_IQR=1.5,
                        boxplot_quartile_method='median of each half', boxplots=boxes,
                        bar_comparison=dict(values=comparison, zero_baseline=full_base, zero_axis_max=1,
                                            truncated_baseline=truncated_base, truncated_axis_max=.85,
                                            truncated_bar_heights=[.01, .04], relative_difference=float(relative_difference),
                                            relative_difference_exact='1/27', relative_difference_display='3.7%',
                                            truncated_height_ratio=int(length_ratio)),
                        palettes=dict(jet=jet, viridis=viridis, okabe_ito=okabe_ito)))


import plot_base_ext

FIGURES = (coordinates, replication_and_power, testing_and_resampling, glm_roc_pr, visualization, *plot_base_ext.FIGURES)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    for build in FIGURES:
        print(build().name)


if __name__ == '__main__':
    main()
