#!/usr/bin/env python3
"""Generate the three chapter 02-06 teaching figures using the shared SVG style.

Run from any directory with Python 3.10+; generation uses the standard library.
The SVG data-model attributes record the illustrated values and assumptions.
"""

import math

from plot_popgen_figures import C, SVG, axes


TEAL = C['teal']
BLUE = C['blue']
CORAL = C['coral']
MUTED = C['muted']
TEAL_TINT = '#E7F2EF'
BLUE_TINT = '#E9F0F7'
CORAL_TINT = '#F8EEEA'
WARNING = '#A65043'


def line_key(svg, x, y, label, color, dash=None):
    svg.line(x, y - 7, x + 28, y - 7, color, 3.5, dash=dash)
    svg.text(x + 39, y, label, 18)


def ehh_decay():
    svg = SVG(
        '02-06-ehh-ihs-and-xpehh-decay.svg',
        '长单倍型扫描｜从 EHH 衰减到频率窗口',
        'iHS 比较同一群体的祖先与衍生等位；XP-EHH 比较两个群体的整合延伸信号',
        850,
    )
    svg.panel(48, 158, 740, 600, 'A', '核心 SNP 两侧的延伸与积分',
              '从核心向左右积分，各自止于 EHH = 0.05')
    svg.panel(812, 158, 740, 600, 'B', '从中高频到固定的功效互补',
              '相对功效为机制示意，随参考群体、选择历史和样本而变')

    x, y = axes(svg, 128, 329, 600, 240, [-0.03, -0.02, -0.01, 0, 0.01, 0.02, 0.03],
                [0, 0.25, 0.5, 0.75, 1], 0.03, 1,
                '距核心 SNP 的遗传距离（M）', 'EHH', xmin=-0.03)
    cutoff = 0.05
    steps = 100
    heights = [cutoff ** (i / steps) for i in range(steps + 1)]
    unit_area = sum((a + b) / 2 for a, b in zip(heights, heights[1:])) / steps
    svg.line(x(0), y(1), x(0), y(0), '#A3B2BC', 1.5, dash='4 5')
    svg.text(x(0), 301, '核心 SNP', 18, MUTED, 'middle')
    svg.line(x(-0.03), y(cutoff), x(0.03), y(cutoff), '#899AA8', 1.4, dash='4 5')
    svg.text(x(0.03) - 10, y(cutoff) - 8, '0.05 截点', 16, MUTED, 'end')

    curves = {}
    for allele, target, color, fill, dash in (
        ('D', 0.015, TEAL, '#D6EBE6', None),
        ('A', 0.010, BLUE, '#C9DCEF', '8 5'),
    ):
        # Scale the actual piecewise-linear curve so its trapezoids sum to the target.
        stop = target / (2 * unit_area)
        samples = [(stop * i / steps, heights[abs(i)]) for i in range(-steps, steps + 1)]
        points = [(x(distance), y(ehh)) for distance, ehh in samples]
        svg.poly([(points[0][0], y(0)), *points, (points[-1][0], y(0))],
                 color, 0, fill=fill, opacity=0.92)
        svg.poly(points, color, 3.5, stroke_dasharray=dash)
        for side in (-1, 1):
            svg.circle(x(side * stop), y(cutoff), 4.2, color, 'white', 1.5)
        curves[allele] = dict(ihh=target, cutoff_distance_M=stop, samples=samples)

    line_key(svg, 128, 272, '衍生 D · iHH = 0.015 M', TEAL)
    line_key(svg, 426, 272, '祖先 A · iHH = 0.010 M', BLUE, '8 5')
    ancestral = curves['A']['ihh']
    derived = curves['D']['ihh']
    ihs = math.log(ancestral / derived)
    selscan_ihs = math.log10(derived / ancestral)
    svg.rect(88, 649, 660, 98, TEAL_TINT, r=11)
    svg.text(111, 675, '未标准化 iHS（0 = A，1 = D）', 18, TEAL, weight=700)
    svg.text(111, 705, f'Voight  ln({ancestral:.3f}/{derived:.3f}) ≈ {ihs:.4f}'.replace('-', '−'),
             22, TEAL, weight=700)
    svg.text(111, 735, f'selscan 默认  log₁₀({derived:.3f}/{ancestral:.3f}) ≈ {selscan_ihs:+.4f}',
             22, TEAL, weight=700)

    plot_left, plot_top, plot_width, plot_height = 896, 329, 590, 240
    near_fixation = plot_left + plot_width * (0.85 - 0.1) / 0.9
    svg.rect(near_fixation, plot_top, plot_left + plot_width - near_fixation,
             plot_height, CORAL_TINT, r=0)
    x, y = axes(svg, plot_left, plot_top, plot_width, plot_height,
                [0.1, 0.2, 0.4, 0.6, 0.8, 0.9, 1.0], [], 1, 1,
                '目标群体衍生等位频率（DAF）', '相对检出功效（示意）', xmin=0.1)
    for level in (0.25, 0.5, 0.75, 1):
        svg.line(x(0.1), y(level), x(1), y(level))
    svg.line(x(0.85), y(1), x(0.85), y(0), CORAL, 1.5, dash='4 5')
    svg.text(x(0.85) + 5, 314, '近固定（示意）', 16, WARNING)
    svg.text(x(1) + 11, y(1) + 5, '高', 15, MUTED)
    svg.text(x(1) + 11, y(0) + 5, '低', 15, MUTED)

    def sigmoid(value):
        return 1 / (1 + math.exp(-value))

    frequencies = [i / 1000 for i in range(100, 1001, 5)]
    # Drop the iHS curve before fixation, where an A-versus-D contrast is undefined.
    ihs_power = [(p, 0.88 * sigmoid((p - 0.28) / 0.067) * sigmoid((0.885 - p) / 0.023))
                 for p in frequencies if p <= 0.98]
    xp_power = [(p, 0.05 + 0.90 * sigmoid((p - 0.835) / 0.062)) for p in frequencies]
    for samples, color, dash in ((ihs_power, TEAL, None), (xp_power, CORAL, '9 5')):
        svg.poly([(x(p), y(power)) for p, power in samples], color, 4,
                 stroke_dasharray=dash)
    line_key(svg, 896, 272, 'iHS · 群体内比较', TEAL)
    line_key(svg, 1175, 272, 'XP-EHH · 跨群体比较', CORAL, '9 5')
    svg.rect(852, 656, 660, 66, CORAL_TINT, r=11)
    svg.text(875, 685, '接近固定时祖先等位稀少，固定时 iHS 无法定义。', 19, WARNING, weight=700)
    svg.text(875, 711, '目标群体固定后，XP-EHH 仍可利用群体间延伸差异。', 17)
    svg.foot('EHH 面积为双侧合计。实际 iHS 需按衍生等位频率分箱标准化。功效曲线为教学示意。')
    svg.model(dict(ehh=curves, ehh_cutoff=cutoff, genetic_distance_unit='M',
                   ihs_unstandardized=ihs, selscan_ihs_unstandardized=selscan_ihs,
                   illustrative_power=dict(ihs=ihs_power, xp_ehh=xp_power),
                   near_fixation_marker=0.85))
    return svg.save()


def sweep_stats(frequencies):
    first, second, *remainder = frequencies
    h1 = sum(p * p for p in frequencies)
    h2 = sum(p * p for p in frequencies[1:])
    h12 = (first + second) ** 2 + sum(p * p for p in remainder)
    return dict(frequencies=frequencies, h1=h1, h2=h2, h12=h12, ratio=h2 / h1)


def sweep_comparison():
    svg = SVG(
        '02-06-h12-soft-vs-hard-sweep.svg',
        '硬扫荡和软扫荡｜联合使用 H₁₂ 与 H₂/H₁',
        'H₁₂ 衡量前两种单倍型合并后的集中程度，H₂/H₁ 衡量去掉第一种后还剩多少纯合度',
        890,
    )
    svg.panel(48, 158, 740, 640, 'A', '两组单倍型频谱的手算对照',
              '条宽按频率绘制，各组之和均为 100%')
    svg.panel(812, 158, 740, 640, 'B', '先检高 H₁₂，再比较 H₂/H₁',
              '虚线为示例分界，两个点按左图算例定位')

    groups = {'hard': sweep_stats((0.90, 0.05, 0.05)),
              'soft': sweep_stats((0.45, 0.45, 0.10))}
    colors = (TEAL, BLUE, '#A1ACB7')
    bar_left, bar_width = 95, 646
    for i, color in enumerate(colors):
        left = bar_left + i * 209
        svg.rect(left, 263, 16, 16, color, r=3)
        svg.text(left + 26, 278, f'第 {i + 1} 大单倍型', 18)

    for index, (title, stats, color, tint) in enumerate((
        ('硬扫荡｜单一主导背景', groups['hard'], TEAL, TEAL_TINT),
        ('软扫荡｜两个高频背景', groups['soft'], BLUE, BLUE_TINT),
    )):
        top = 309 + index * 224
        svg.text(bar_left, top + 20, title, 22, color, weight=700)
        left = bar_left
        for p, hap_color in zip(stats['frequencies'], colors):
            width = bar_width * p
            svg.rect(left, top + 38, width, 30, hap_color, r=0)
            svg.text(left + width / 2, top + 92, f'{p:.0%}', 17, MUTED, 'middle')
            left += width
        svg.rect(bar_left, top + 110, bar_width, 79, tint, r=11)
        svg.text(bar_left + 18, top + 140, f'H₁ = {stats["h1"]:.3f}', 19)
        svg.text(bar_left + 311, top + 140, f'H₂ = {stats["h2"]:.4f}', 19)
        svg.text(bar_left + 18, top + 172, f'H₁₂ = {stats["h12"]:.3f}', 22, color, weight=700)
        svg.text(bar_left + 311, top + 172, f'H₂/H₁ = {stats["ratio"]:.4f}', 22, color, weight=700)

    left, top, width, height = 876, 335, 612, 286
    xmax, ymax = 1, 1
    h12_boundary, ratio_boundary = 0.6, 0.25
    split_x = left + width * h12_boundary / xmax
    split_y = top + height * (1 - ratio_boundary / ymax)
    svg.rect(left, top, split_x - left, height, CORAL_TINT, r=0)
    svg.rect(split_x, top, left + width - split_x, split_y - top, BLUE_TINT, r=0)
    svg.rect(split_x, split_y, left + width - split_x, top + height - split_y, TEAL_TINT, r=0)
    x, y = axes(svg, left, top, width, height, [0, 0.2, 0.4, 0.6, 0.8, 1],
                [0.2, 0.4, 0.6, 0.8, 1], xmax, ymax, '合并前两种后的纯合度 H₁₂', 'H₂/H₁')
    svg.text(left - 15, y(0) + 6, '0', 17, MUTED, 'end')
    svg.line(split_x, top, split_x, y(0), MUTED, 1.5, dash='5 5')
    svg.line(split_x, split_y, x(1), split_y, MUTED, 1.5, dash='5 5')
    svg.text((left + split_x) / 2, 425, '低 H₁₂ 区', 21, WARNING, 'middle', 700)
    svg.text((left + split_x) / 2, 470, '仅凭高 H₂/H₁', 18, WARNING, 'middle')
    svg.text((left + split_x) / 2, 495, '易把中性窗口误判为软扫荡', 18, WARNING, 'middle')
    svg.text((split_x + x(1)) / 2, 365, '多背景 · 偏软扫荡', 19, BLUE, 'middle', 700)
    svg.text(x(1) - 14, 594, '单背景 · 偏硬扫荡', 19, TEAL, 'end', 700)
    for key, color in (('hard', TEAL), ('soft', BLUE)):
        stats = groups[key]
        px, py = x(stats['h12']), y(stats['ratio'])
        if key == 'hard':
            # Draw open upward from the point to keep the near-zero estimate on its baseline.
            svg.path(f'M {px - 6} {py - 13} H {px + 6} L {px} {py} Z', color, 2, fill=color)
        else:
            svg.circle(px, py, 7, color, 'white', 2)
    svg.circle(891, 724, 7, BLUE, 'white', 2)
    svg.text(912, 731, '软扫荡算例', 18)
    svg.path('M 1128 717 H 1140 L 1134 730 Z', TEAL, 2, fill=TEAL)
    svg.text(1155, 731, '硬扫荡算例（三角尖端）', 18)
    svg.foot('判别区为教学示意。实际扫描用匹配群体历史的中性与选择模拟校准，并比较候选窗口对硬扫荡和软扫荡的支持。')
    svg.model(dict(sweeps=groups, illustrative_boundaries=dict(h12=h12_boundary, ratio=ratio_boundary)))
    return svg.save()


def genealogy(svg, left, first_y, event_times, color, bottleneck=None):
    """Draw one rooted binary genealogy, with greater age to the right."""
    width, spacing = 338, 19
    if bottleneck:
        start, end = bottleneck
        svg.rect(left + width * start, first_y - 16, width * (end - start),
                 7 * spacing + 32, CORAL_TINT, r=4)
    tips = [(left, first_y + i * spacing) for i in range(8)]
    for px, py in tips:
        svg.circle(px, py, 3.3, color)
    # Each internal node joins two adjacent descendant clades.
    children = ((0, 1), (2, 3), (4, 5), (6, 7), (8, 9), (10, 11), (12, 13))
    nodes = list(tips)
    for (a, b), time in zip(children, event_times):
        xa, ya = nodes[a]
        xb, yb = nodes[b]
        x = left + width * time
        y = (ya + yb) / 2
        svg.path(f'M {xa} {ya} H {x} V {yb} H {xb}', color, 2)
        svg.circle(x, y, 3.5, color)
        nodes.append((x, y))
    root_x, root_y = nodes[-1]
    svg.line(root_x, root_y, left + width, root_y, color, 2)


def history():
    svg = SVG(
        '02-06-coalescent-and-ne-history-methods.svg',
        '从谱系共祖到有效群体大小历史',
        '近期瓶颈提高谱系回溯合并的概率；不同数据与模型能解析的年代不同',
        1110,
    )
    svg.panel(48, 158, 1504, 405, 'A', 'Kingman 共祖与时间换算',
              '二倍体模型中，两条谱系上一代共祖的概率为 1/(2Nₑ)')
    svg.panel(48, 586, 1504, 430, 'B', '按历史时间选择 Nₑ 推断工具',
              '采用 25 年/代。实线条为正文经验窗口的示意范围，左右端点随数据和模型而变')

    svg.text(98, 283, '恒定大群体', 22, TEAL, weight=700)
    svg.text(514, 283, '经历瓶颈的群体', 22, WARNING, weight=700)
    stable = (0.15, 0.30, 0.43, 0.55, 0.62, 0.75, 0.92)
    bottleneck = (0.425, 0.450, 0.475, 0.500, 0.525, 0.550, 0.585)
    bottleneck_window = (0.40, 0.61)
    genealogy(svg, 98, 328, stable, TEAL)
    genealogy(svg, 514, 328, bottleneck, CORAL, bottleneck_window)
    svg.text(98, 503, '合并事件散布于多个年代', 18, MUTED)
    svg.text(514, 503, '阴影为低 Nₑ 时期，谱系合并集中', 18, WARNING)
    svg.line(98, 531, 848, 531, '#B1BEC7', 1.5, arrow=True)
    svg.text(98, 523, '现在', 15, MUTED)
    svg.text(848, 523, '过去', 15, MUTED, 'end')

    theta, mu, generation_years, coal_time = 0.0004, 1e-8, 25, 0.5
    n0 = round(theta / (4 * mu))
    generations = round(coal_time * (2 * n0))
    years = generations * generation_years
    svg.rect(902, 263, 605, 270, TEAL_TINT, r=15)
    svg.text(930, 301, '共祖标度换算｜以人类参数为例', 22, TEAL, weight=700)
    svg.text(930, 344, 'θ = 4N₀μ = 0.0004，μ = 10⁻⁸ / bp / 代', 21)
    svg.text(930, 383, f'N₀ = θ / (4μ) = {n0:,}', 23, TEAL, weight=700)
    svg.line(930, 402, 1478, 402, '#B8D2CE', 1.2)
    svg.text(930, 434, f'缩放时间 = {coal_time}（单位为 2N₀ 代），g = {generation_years} 年/代', 20)
    svg.text(930, 469, f'0.5 × 2N₀ = {generations:,} 代', 22, weight=700)
    svg.text(930, 507, f'{generations:,} × 25 = {years:,} 年前', 25, TEAL, weight=700)

    lower, upper = 250, 1_000_000
    x_left, x_right = 240, 1110

    def x(age):
        return x_left + (x_right - x_left) * math.log(age / lower) / math.log(upper / lower)

    baseline = 925
    svg.text(x_left, 694, '现在一侧', 16, MUTED)
    svg.text(x_right, 694, '更久以前', 16, MUTED, 'end')
    svg.line(1134, 705, 1134, 916, C['grid'], 1.3)
    ticks = ((250, '250 yr'), (1_000, '1 kyr'), (5_000, '5 kyr'), (10_000, '10 kyr'),
             (20_000, '20 kyr'), (100_000, '100 kyr'), (1_000_000, '1 Mya'))
    for age, label in ticks:
        svg.line(x(age), 705, x(age), baseline + 6)
        svg.text(x(age), 957, label, 17, MUTED, 'middle')
    svg.line(x_left, baseline, x_right, baseline, MUTED, 1.4)
    svg.text(x_left, 981, '10 代', 15, MUTED, 'middle')
    svg.text((x_left + x_right) / 2, 993, '距今时间（对数轴）', 18, MUTED, 'middle')

    windows = (
        ('PSMC', (20_000, 1_000_000), 729, BLUE, '约 20 kyr–1 Mya', '近期 <10–20 kyr 易出现假翘尾'),
        ('MSMC2', (3_000, 300_000), 785, C['purple'], '数千至数十万年前', '近期估计对分相误差敏感'),
        ('SMC++', (200 * generation_years, 300_000), 841, TEAL, '数百代至数十万年前', '近 50–100 代分辨率有限'),
        ('GONE', (generation_years, 200 * generation_years), 897, C['gold'], '近 1–200 代（25–5,000 yr）',
         '左箭头表示延至图外的第 1 代'),
    )
    for method, (start, end), yy, color, span, note in windows:
        svg.text(98, yy + 7, method, 21, color, weight=700)
        clipped = max(start, lower)
        svg.rect(x(clipped), yy - 7, x(end) - x(clipped), 14, color, r=3)
        if start < lower:
            svg.path(f'M {x_left + 1} {yy - 10} L {x_left - 12} {yy} L {x_left + 1} {yy + 10} Z',
                     color, 1.4, fill=color)
        svg.text(1156, yy - 1, span, 19, weight=700)
        svg.text(1156, yy + 21, note, 16, WARNING if method == 'PSMC' else MUTED)
    svg.rect(x(lower), 722, x(10_000) - x(lower), 14, '#EAC3B9', r=2)
    svg.rect(x(10_000), 722, x(20_000) - x(10_000), 14,
             CORAL_TINT, CORAL, r=2, stroke_dasharray='4 3')
    svg.rect(x(50 * generation_years), 834, x(100 * generation_years) - x(50 * generation_years),
             14, TEAL_TINT, TEAL, r=2, stroke_dasharray='4 3')

    svg.foot('谱系树仅示意事件分布。工具时间窗以正文为参照，实际分辨率取决于样本量、重组、突变率和世代时间。')
    svg.model(dict(theta=theta, mutation_rate_per_bp_per_generation=mu, years_per_generation=generation_years,
                   n0=n0, coalescent_time=coal_time, time_generations=generations, time_years=years,
                   schematic_coalescent_events=dict(stable=stable, bottleneck=bottleneck,
                                                     bottleneck_period=bottleneck_window),
                   time_axis_years=[lower, upper], illustrative_windows_years={m: ages for m, ages, *_ in windows},
                   psmc_recent_warning_transition_years=[10_000, 20_000], smcpp_recent_warning_generations=[50, 100]))
    return svg.save()


def main():
    return [ehh_decay(), sweep_comparison(), history()]


if __name__ == '__main__':
    main()
