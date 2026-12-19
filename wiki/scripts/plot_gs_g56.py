#!/usr/bin/env python3
"""Build six editable teaching SVGs for genomic prediction chapters 05 and 06.

Run with /usr/bin/python3 scripts/plot_gs_g56.py.
"""
from math import exp, gamma, log10, pi, sqrt
from random import Random
from statistics import correlation, linear_regression, mean
import xml.etree.ElementTree as ET

from plot_omics_g56 import BODY, LEFT, RIGHT, center, heading, note, panels, subscript
from plot_omics_g56 import MINT, ROSE, SAND, SKY
from plot_popgen_figures import C, ROOT, SVG as PopgenSVG, axes

OUT = ROOT / '05-基因组预测与数量遗传/assets'
TEAL, BLUE, CORAL, GOLD = (C[key] for key in ('teal', 'blue', 'coral', 'gold'))
INK, MUTED, GRID = (C[key] for key in ('ink', 'muted', 'grid'))


class SVG(PopgenSVG):
    def save(self):
        ET.indent(self.root, space='  ')
        path = OUT / self.name
        ET.ElementTree(self.root).write(path, encoding='utf-8', xml_declaration=True)
        return path


def legend_line(s, x, y, label, color, dash=None):
    s.line(x, y-6, x+29, y-6, color, 3, dash=dash)
    s.text(x+41, y, label, 18, color)


def bayesian_priors():
    s = SVG('05-05-bayesian-alphabet-priors.svg',
            '贝叶斯字母表｜先验形状、收缩与遗传架构',
            '连续先验的尾部决定大效应的收缩方式；稀疏混合先验还把一部分概率集中在零点。', 1120)
    panels(s, ('边际先验｜连续密度与零点质量', '曲线采用示意尺度；稀疏模型仅绘制连续部分的密度。'),
           ('适用架构｜多基因微效与主效 QTL', '正文的准确率差值与运行时间为教学对照。'))

    spike, df, laplace_scale = .65, 3, .85

    def normal(a):
        return exp(-a*a/2) / sqrt(2*pi)

    def student(a):
        return gamma((df+1)/2) / (sqrt(df*pi)*gamma(df/2)) * (1+a*a/df)**(-(df+1)/2)

    priors = (
        ('BRR / GBLUP', BLUE, None, normal, 'normal', 1, 0),
        ('Bayesian LASSO', GOLD, '8 4', lambda a: exp(-abs(a)/laplace_scale)/(2*laplace_scale),
         'Laplace', laplace_scale, 0),
        ('BayesA', TEAL, '3 4', student, 'scaled-t', 1, 0),
        ('BayesB', CORAL, None, lambda a: (1-spike)*student(a), 'scaled-t', 1, spike),
        ('BayesCπ', INK, '9 5', lambda a: (1-spike)*normal(a), 'normal', 1, spike),
    )
    x_val = [i/100 for i in range(-400, 401)]
    X, Y = axes(s, 154, 386, 577, 265, (-4, -2, 0, 2, 4), (0, .2, .4, .6), 4, .8,
                '标记效应 a', '连续部分密度', xmin=-4)
    for i, (label, color, dash, density, *_parameters) in enumerate(priors):
        legend_line(s, (90, 309, 552)[i % 3], 285+35*(i//3), label, color, dash)
        s.poly([(X(a), Y(density(a))) for a in x_val], color, 2.7, stroke_dasharray=dash)
    # The zero mass is a probability, so the impulse is drawn outside the density scale.
    s.line(X(0), Y(.68), X(0), Y(.76), CORAL, 2.5, arrow=True)
    s.text(X(0)+17, Y(.73)+8, 'πδ₀（两模型的零点质量）', 17, CORAL)

    y, tau2 = 2.0, 1.0
    cases = [dict(sigma2=sigma2, posterior_mean=y*tau2/(tau2+sigma2),
                  posterior_variance=tau2*sigma2/(tau2+sigma2)) for sigma2 in (1.0, 4.0)]
    s.text(LEFT, 781, 'BayesA 为厚尾 Scaled-t；Bayesian LASSO 无精确零点质量。', 18, MUTED)
    note(s, 239, 815, 511, MINT, f'单标记收缩｜y = {y:.1f}，τ² = {tau2:.1f}',
         ['E[a | y] = [τ² / (τ² + σ²)] y',
          '     '.join(f'σ² = {case["sigma2"]:.1f} → {case["posterior_mean"]:.2f}' for case in cases)])

    architectures = dict(polygenic_accuracy_difference_lt=.005, mcmc_runtime_ratio=50,
                         major_qtl_accuracy_advantage=(.05, .15))
    note(s, RIGHT, 300, 331, SKY, '高度多基因 · 微效',
         ['产奶量、株高', 'GBLUP ≈ BayesB',
          f'准确率差 < {architectures["polygenic_accuracy_difference_lt"]:.3f}',
          f'MCMC 耗时约为 {architectures["mcmc_runtime_ratio"]}×'], BLUE)
    note(s, RIGHT, 526, 331, MINT, '少数主效 QTL',
         ['乳脂率 DGAT1、抗病', 'BayesB / BayesR 优于 GBLUP',
          '准确率提升 +0.05–0.15'])
    s.rect(1205, 300, 309, 349, ROSE, r=12)
    heading(s, 1226, 344, 'BGLR 参数检查', CORAL)
    s.text(1226, 396, 'Meuwissen π（零比例）', 20, weight=700)
    s.text(1226, 440, '≡ 1 − BGLR::probIn', 22, CORAL, weight=700)
    s.text(1226, 485, 'probIn 为非零纳入比例', 19)
    s.line(1226, 515, 1493, 515, GRID)
    s.text(1226, 556, 'counts=10, probIn=0.95 有效均值', 18)
    s.text(1226, 596, '0.875（0.05 → 有效均值 0.125）。', 18)
    s.rect(RIGHT, 755, BODY, 123, SAND, r=12)
    heading(s, RIGHT+21, 790, 'BayesR｜四个效应方差档', GOLD)
    formula = s.text(RIGHT+21, 822, '{0, 10⁻⁴, 10⁻³, 10⁻²} × σ', 19)
    subscript(formula, 'g', '²')
    s.text(RIGHT+21, 853, '混合比例由模型拟合，同时容纳背景微效和主效 QTL。', 19)
    s.foot('密度曲线为标准化尺度示意；竖箭头标记离散概率，箭头高度没有密度含义。右侧准确率与耗时取自正文。')
    s.model(dict(prior_density=dict(effect_range=(x_val[0], x_val[-1]), effect_step=.01,
                                    student_t_df=df, illustrative=True,
                                    models={label: dict(slab=family, scale=scale, zero_mass=mass)
                                            for label, _, _, _, family, scale, mass in priors}),
                 bayes_r_variance_multipliers=(0, 1e-4, 1e-3, 1e-2),
                 posterior_shrinkage=dict(y=y, tau2=tau2, cases=cases),
                 architectures=architectures,
                 bglr=dict(probIn='1 - pi', example_probIn=.95, example_pi=.05,
                           counts=10, effective_beta_mean_at_0_05=0.125, effective_beta_mean_at_0_95=0.875)))
    return s.save()


def mcmc_diagnostics():
    s = SVG('05-05-mcmc-ld-sparsity-and-ess.svg',
            '贝叶斯 MCMC｜完全连锁与多链诊断',
            '共线位点可交换效应；抽样次数、有效样本量与新数据量分别回答不同问题。', 1120)
    panels(s, ('完全 LD｜总效应可识别，单 SNP 归属不稳', 'r² = 1.0（同向共线）；两种效应分配的表型似然相同。'),
           ('Trace Plot｜舍弃 Burn-in，再核对多条链', '两条不同随机种子的合成轨迹，灰底为初始未稳区间。'))

    allocations = ((.2, .3), (.1, .4))
    total = .50
    for x, allocation in zip((LEFT, 426), allocations):
        first, second = allocation
        note(s, x, 284, 324, SKY, f'(SNP₁, SNP₂) = ({first:.1f}, {second:.1f})',
             [f'总效应 = {first:.1f} + {second:.1f} = {total:.2f}'], BLUE)
    sparse = [(0, total) if draw == 8 else (total, 0) for draw in range(1, 61)]
    p_in = [sum(effect != 0 for effect in marker)/len(sparse) for marker in zip(*sparse)]
    legend_line(s, LEFT+10, 424, 'SNP₁', TEAL)
    legend_line(s, 253, 424, 'SNP₂', CORAL, '7 4')
    X, Y = axes(s, 154, 492, 555, 196, (1, 15, 30, 45, 60), (0, .25, .5), 61, .59,
                '稀疏抽样序号（示意）', '每次抽样的效应', xmin=1, ymin=-.06)
    for marker, col, dash in ((0, TEAL, None), (1, CORAL, '7 4')):
        points = [(X(draw+edge), Y(effects[marker]))
                  for draw, effects in enumerate(sparse, 1) for edge in (0, 1)]
        s.poly(points, col, 2.7, stroke_dasharray=dash)
    note(s, LEFT, 798, BODY, ROSE, 'SNP₁ 吸收效应，SNP₂ 的纳入概率可接近 0',
         ['稀疏抽样适用于预测。因果精细定位另用 SuSiE，',
          '检查可信集合（CS）及位点的后验纳入概率（PIP）。'], CORAL)

    n_iter, burn_in, stride = 30_000, 5_000, 100
    rho, innovation_sd = .94, .018
    chain_specs = ((17, 1.18, 850, TEAL, None), (42, -.10, 1040, BLUE, '5 3'))
    s.rect(935, 363, 88, 262, '#E9EEF1', r=0)
    X, Y = axes(s, 935, 363, 528, 262, (), (0, .5, 1), n_iter, 1.25,
                'MCMC 迭代', '模型参数（示意）', ymin=-.15)
    for t in (0, burn_in, 10_000, 20_000, n_iter):
        s.line(X(t), 625, X(t), 631, MUTED)
        center(s, X(t), 655, f'{t:,}', 17, MUTED)
    s.line(X(burn_in), 363, X(burn_in), 625, MUTED, 1.3, dash='5 4')
    chains = []
    ticks = list(range(0, n_iter+1, stride))
    for i, (seed, start, legend_x, col, dash) in enumerate(chain_specs, 1):
        rng = Random(seed)
        noise = 0
        trace = [start]
        for t in range(1, n_iter+1):
            noise = rho*noise + rng.gauss(0, innovation_sd)
            if t % stride == 0:
                trace.append(total+(start-total)*exp(-t/1300)+noise)
        chains.append(dict(seed=seed, initial=start, plotted_trace=trace))
        s.poly(list(zip(map(X, ticks), map(Y, trace))), col, 2.0, stroke_dasharray=dash)
        legend_line(s, legend_x, 292, f'链 {i} · 种子 {seed}', col, dash)
    s.text(1118, 337, f'Burn-in = {burn_in}', 18, MUTED)
    s.text(1322, 337, '收敛后平稳段', 18, MUTED)

    ess = (n_iter-burn_in)*(1-rho)/(1+rho)
    observed = (-1.7, -1.1, -.4, .1, .2, .7, 1.2, 1.5)
    predictions = ((-1.4, -.8, .2, -.2, .1, .6, 1.3, 1.0),
                   (-1.35, -.86, .2, -.17, .13, .62, 1.26, 1.05))
    prediction_correlations = [correlation(observed, chain) for chain in predictions]
    agreement = correlation(*predictions)
    note(s, RIGHT, 714, BODY, MINT, '链间一致性与有效样本量 ESS',
         [f'每链留 {n_iter-burn_in:,} 步；自相关使示意 ESS 约为 {ess:.0f}。',
          f'同一验证集的 cor(y, ŷ)：链 1 = {prediction_correlations[0]:.3f}，'
          f'链 2 = {prediction_correlations[1]:.3f}',
          f'两链的预测相关 = {agreement:.3f}（独立示意数组）。'])
    variance = s.text(RIGHT, 924, '未来个体表型预测区间须补入残差方差 σ', 20, CORAL, weight=700)
    subscript(variance, 'e', '²')
    s.foot('左为稀疏分配示意。右为带 AR(1) 波动的合成轨迹，ESS 按平稳段理论自相关近似；预测相关为独立教学例。')
    s.model(dict(ld=dict(r2=1.0, total_effect=total, equal_likelihood_allocations=allocations,
                         sparse_draws=sparse, inclusion_probabilities=p_in),
                 mcmc=dict(n_iter=n_iter, burn_in=burn_in, post_burn_in=n_iter-burn_in,
                           trace_stride=stride, trace_iterations=ticks, chains=chains,
                           stable_center=total, ar1=rho, innovation_sd=innovation_sd,
                           mean_decay_iterations=1300, theoretical_ess_per_chain=ess,
                           future_phenotype_extra_variance='sigma_e^2'),
                 prediction_demo=dict(y=observed, predictions=predictions,
                                      correlation_with_y=prediction_correlations,
                                      prediction_agreement=agreement)))
    return s.save()


def rkhs_kernel():
    s = SVG('05-05-rkhs-gaussian-kernel-and-additive.svg',
            'RKHS｜高斯核带宽与可传递的加性成分',
            '高斯核带宽决定个体间借用信息的范围；多核模型可分别提取加性育种值和生产端预测。', 1080)
    panels(s, ('高斯核带宽｜固定距离 d = 1', 'K(d = 1) = exp[−1/(2h²)]，横轴以 10 为底取对数。'),
           ('Multi-kernel RKHS｜线性核 + 高斯核', '分开的协方差结构支持加性育种值提取与表型预测。'))

    h_min, h_max, d = .05, 12, 1

    def kernel(h):
        return exp(-d*d/(2*h*h))

    h_values = (.1, 1.0, 10)
    labels = ('1.93 × 10⁻²²', '0.60653', '0.99501')
    X, Y = axes(s, 151, 310, 569, 324, (), (0, .25, .5, .75, 1), log10(h_max), 1.08,
                '带宽 h（log₁₀ 刻度）', '核相似度 K', xmin=log10(h_min), ymin=-.045)
    for h_tick in (.05, .1, .2, .5, 1, 2, 5, 10):
        x = X(log10(h_tick))
        s.line(x, 634, x, 640, MUTED)
        center(s, x, 664, f'{h_tick:g}', 17, MUTED)
    domain = [h_min*(h_max/h_min)**(i/240) for i in range(241)]
    s.poly([(X(log10(h)), Y(kernel(h))) for h in domain], TEAL, 3.4)
    positions = ((173, 575), (486, 502), (551, 376))
    for h, label, (x, y), col in zip(h_values, labels, positions, (CORAL, TEAL, GOLD)):
        point_x, point_y = X(log10(h)), Y(kernel(h))
        if h == h_values[0]:
            s.line(point_x, point_y-9, point_x, y+10, col, 1.4)
        s.circle(point_x, point_y, 6.5, col, 'white', 2)
        s.text(x, y, f'h = {h} → {label}', 18, col, weight=700)
    s.text(LEFT, 738, '窄核近似孤立；中等带宽保留梯度；过宽则个体难区分。', 19, MUTED)
    s.rect(LEFT, 777, BODY, 116, ROSE, r=12)
    expression = heading(s, LEFT+21, 816, 'BGLR 参数 h', CORAL)
    subscript(expression, 'BGLR', ' = γ = 1/(2h²)')
    s.text(LEFT+21, 860, 'h 增大时核更宽；γ 增大时核更局部。', 19)

    s.rect(RIGHT, 279, BODY, 66, SKY, r=11)
    eq = center(s, 1182, 320, 'y = Xb + u', 25, BLUE, 700)
    subscript(eq, 'A', ' + u')
    subscript(eq, 'nl', ' + e')
    for x, width, fill, label, component, col, lines in (
        (RIGHT, 308, MINT, '线性成分 u', 'A', TEAL, ('线性 G 核 = ZZᵀ / s', '对应给定设定下的线性分量')),
        (1186, 328, SAND, '非线性成分 u', 'nl', GOLD, ('高斯核使用多个 γ 尺度', 'Kernel Averaging（与 G 核可重叠）')),
    ):
        s.rect(x, 401, width, 123, fill, r=12)
        subscript(heading(s, x+21, 436, label, col), component)
        for i, line in enumerate(lines):
            s.text(x+21, 468+31*i, line, 19)
    s.path('M 1182 355 L 1182 370 L 1004 370 L 1004 391', MUTED, 2, marker_end='url(#arrow)')
    s.path('M 1182 370 L 1350 370 L 1350 391', MUTED, 2, marker_end='url(#arrow)')
    s.line(1004, 538, 1004, 576, MUTED, 2, arrow=True)
    s.line(1350, 538, 1350, 576, MUTED, 2, arrow=True)
    note(s, RIGHT, 590, 308, MINT, '亲本选留',
         ['提取线性分量 u_A 留种；', '两核信号不保证严格正交。'])
    note(s, 1186, 590, 328, SKY, '生产端表型预测',
         ['合并线性与非线性核', '预测总遗传表型值。'], BLUE)
    note(s, RIGHT, 741, BODY, ROSE, '有性繁殖｜减数分裂与重组可打散非加性组合',
         ['单高斯核预测含非线性模式；留种切忌直接拿总分选亲。',
          '若须拆解显性/上位方差，须配合专门编码与可识别核。'], CORAL)
    s.foot('高斯核曲线按正文公式计算；BGLR() 仅收预计算 K，h_BGLR 为构核记号。')
    s.model(dict(d=d, h_range=(h_min, h_max), x_scale='log10', kernel='exp(-d^2/(2*h^2))',
                 kernel_at_h=[dict(h=h, similarity=kernel(h), display=label,
                                   gamma=1/(2*h*h)) for h, label in zip(h_values, labels)],
                 bglr_parameter='gamma = 1/(2*h^2)',
                 multikernel=dict(model='y = Xb + u_A + u_nl + e', additive_kernel='ZZ^T / s',
                                  nonlinear_kernel='exp(-gamma * d^2)', template_gamma=(.5, 2.0),
                                  parental_selection='u_A_linear_component_only', phenotype_prediction='Xb + u_A + u_nl')))
    return s.save()


def multitrait_gxe():
    s = SVG('05-06-multitrait-rg-and-gxe-norm.svg',
            '多性状育种｜遗传相关与跨环境排名',
            '残差协方差能抵消遗传相关在表型中的表现；环境梯度也能改变基因型的排名。', 1100)
    panels(s, ('协方差分解｜同一对性状的两种相关', '表型方差包含加性遗传方差与残差方差。'),
           ('G×E 反应规范｜由斜率差异到排名交叉', '环境梯度 e 从 −0.5 到 2.5，数值取自正文。'))

    vg, ve, cg, ce = (4, 9), (6, 4), 3, -2
    vp = tuple(a+b for a, b in zip(vg, ve))
    cp = cg+ce
    rg = cg/sqrt(vg[0]*vg[1])
    rp = cp/sqrt(vp[0]*vp[1])
    heading(s, LEFT, 281, '遗传协方差 + 残差协方差 = 表型协方差')
    covariance = (('C', 'G', 0, cg, '+3', TEAL),
                  ('C', 'E', cg, cp, '−2', CORAL),
                  ('C', 'P', 0, cp, '1', BLUE))
    X, Y = axes(s, 146, 345, 552, 202, (), (0, 1, 2, 3), 3.6, 3.72, '', '协方差', xmin=.4)
    for i, (symbol, suffix, start, end, label, col) in enumerate(covariance, 1):
        x = X(i)
        low, high = sorted((start, end))
        s.rect(x-46, Y(high), 92, Y(low)-Y(high), col, r=4)
        center(s, x, Y(high)-13, label, 21, col, 700)
        text = center(s, x, 583, symbol, 21, col, 700)
        subscript(text, suffix)
        if i < len(covariance):
            s.line(x+47, Y(end), X(i+1)-47, Y(end), MUTED, 1.4, dash='5 5')

    heading(s, LEFT, 631, '同一相关尺度上的对照', BLUE)
    for y, tag, value, label, fill, col in (
        (676, 'G', rg, f'{rg:.2f}', MINT, TEAL),
        (765, 'P', rp, f'{rp:.4f} ≈ {rp:.3f}', SKY, BLUE),
    ):
        eq = s.text(LEFT, y+23, 'r', 22, col, weight=700)
        subscript(eq, tag)
        s.rect(230, y, 720*.5, 28, fill, r=4)
        s.rect(230, y, 720*value, 28, col, r=4)
        s.text(603, y+23, label, 21, col, weight=700)
    for y, tag, variances, fraction in ((733, 'G', vg, '3 / √(4 × 9)'),
                                        (822, 'P', vp, '1 / √(10 × 13)')):
        eq = s.text(LEFT, y, 'V', 19, MUTED)
        subscript(eq, f'{tag}1', f' = {variances[0]}，V')
        subscript(eq, f'{tag}2', f' = {variances[1]}     ｜     r')
        subscript(eq, tag, f' = {fraction}')
    s.text(LEFT, 873, '残差方差为 6 与 4；残差协方差 −2 使表型协方差降至 1。', 18)
    s.text(LEFT, 918, '双性状混合模型用遗传协方差为难测性状借用信息。', 19, TEAL, weight=700)

    e_min, e_max, stress = -.5, 2.5, 2
    intercept_a, slope_a = 10, -2
    intercept_b, slope_b = 8, -.5
    cross_e = (intercept_b-intercept_a)/(slope_a-slope_b)
    cross_y = intercept_a+slope_a*cross_e
    X, Y = axes(s, 917, 359, 549, 255, (e_min, 0, 1, stress, e_max), (5, 7, 9, 11), e_max,
                11.4, '中心化环境梯度 e', '遗传值 g(e)', xmin=e_min, ymin=4.6)
    legend_line(s, RIGHT, 285, 'A：10 − 2e（高产敏感）', TEAL)
    legend_line(s, 1188, 285, 'B：8 − 0.5e（耐逆稳健）', BLUE, '9 4')
    stress_values = []
    for intercept, slope, col, dash in ((intercept_a, slope_a, TEAL, None),
                                       (intercept_b, slope_b, BLUE, '9 4')):
        s.line(X(e_min), Y(intercept+slope*e_min), X(e_max), Y(intercept+slope*e_max), col, 3.5, dash=dash)
        for e in (0, stress):
            s.circle(X(e), Y(intercept+slope*e), 6, col, 'white', 1.8)
        stress_values.append(intercept+slope*stress)
    s.line(X(stress), Y(stress_values[-1]), X(stress), Y(4.6), MUTED, 1.4, dash='4 5')
    s.circle(X(cross_e), Y(cross_y), 8, 'white', CORAL, 2.8)
    s.text(RIGHT, 721, 'e = 0：A (10) > B (8)', 19, MUTED)
    s.text(RIGHT, 758, f'交点 e = 4/3（y = {cross_y:.2f}）', 21, CORAL, weight=700)
    s.text(1189, 758, f'e = {stress}：A ({stress_values[0]:g}) < B ({stress_values[1]:g})',
           21, BLUE, weight=700)
    parents, hybrid = (80, 90), 92
    midparent = mean(parents)
    mid_heterosis = hybrid-midparent
    better_heterosis = hybrid-max(parents)
    mid_percent = 100*mid_heterosis/midparent
    note(s, RIGHT, 800, BODY, SAND, '杂种优势｜中亲与超亲',
         [f'中亲值 = ({parents[0]} + {parents[1]}) / 2 = {midparent}；杂交 = {hybrid}',
          f'中亲杂种优势 = {mid_heterosis}（{mid_percent:.2f}%）；超亲优势 = {better_heterosis}'], GOLD)
    s.foot('协方差、反应规范和杂种优势为正文章节的三个教学算例。')
    s.model(dict(covariance=dict(V_G=vg, V_E=ve, V_P=vp, C_G=cg, C_E=ce, C_P=cp,
                                 r_G=rg, r_P=rp, r_P_display=.0877, r_P_chapter=.088),
                 reaction_norm=dict(e_range=(e_min, e_max), A=dict(intercept=intercept_a, slope=slope_a),
                                    B=dict(intercept=intercept_b, slope=slope_b),
                                    crossing=dict(e=cross_e, e_fraction='4/3', y=cross_y, y_display=7.33),
                                    stress=dict(e=stress, A=stress_values[0], B=stress_values[1])),
                 heterosis=dict(parents=parents, F1=hybrid, midparent=midparent, midparent_gain=mid_heterosis,
                                midparent_percent=mid_percent, midparent_percent_display=8.24,
                                better_parent_gain=better_heterosis)))
    return s.save()


def validation_lr():
    s = SVG('05-06-validation-lr-and-bias.svg',
            '育种验证｜家系留出与 Legarra–Reverter 诊断',
            '交叉验证要匹配拟部署的家系环境；LR 用同一批动物的早期与完整数据评估预测偏差。', 1120)
    panels(s, ('随机个体留出与整家系留出', '300 只（25 家系）中 240 只（20 家系）入 CV · 192 训/48 测'),
           ('LR｜早期预测与完整数据评估', 'p 为局部数据，w 为完整数据；0.85 为经验膨胀警示线示意。'))

    validation = (
        dict(cor_y_yhat=.3712, cor_u_uhat=.5848, shared_families=(17, 19), mse=2.0083),
        dict(cor_y_yhat=.0439, cor_u_uhat=.2715, shared_families=0, mse=2.3866),
    )
    for x, col, label in ((LEFT, BLUE, 'cor(y, ŷ)  表型预测相关'), (414, TEAL, 'cor(u, û)  育种值准确度')):
        s.rect(x, 271, 24, 14, col, r=3)
        s.text(x+36, 285, label, 18, col)
    X, Y = axes(s, 150, 352, 560, 315, (), (0, .2, .4, .6), 2.5, .66, '', '测试折相关', xmin=.5)
    for i, row in enumerate(validation, 1):
        for offset, metric, col in ((-54, 'cor_y_yhat', BLUE), (54, 'cor_u_uhat', TEAL)):
            x, value = X(i)+offset, row[metric]
            s.rect(x-42, Y(value), 84, Y(0)-Y(value), col, r=4)
            center(s, x, Y(value)-23, f'{value:.4f}', 21, col, 700)
    for x, title, shared, row in ((X(1), '随机个体 5 折', '17–19 个', validation[0]),
                                  (X(2), '整家系留出 5 折', '0 个', validation[1])):
        center(s, x, 707, title, 20, INK, 700)
        center(s, x, 742, f'共享训练家系 {shared}', 18, MUTED)
        center(s, x, 776, f'表型 MSE = {row["mse"]:.4f}', 19, MUTED)
    note(s, LEFT, 820, BODY, ROSE, '共享家系改变了评估任务',
         ['随机切分检验训练家系内的预测；整家系留出检验陌生家系。',
          'cor(u, û) 用到真实育种值，仅在模拟中已知。'], CORAL)

    plot_x, plot_y = 926, 358
    legend_line(s, RIGHT, 286, '理想 b = 1.00', INK, '9 5')
    legend_line(s, 1045, 286, '接近理想（示意）', TEAL, '3 5')
    legend_line(s, 1284, 286, '膨胀 b < 0.85', CORAL)
    X, Y = axes(s, plot_x, plot_y, 532, 286, (-2, -1, 0, 1, 2), (-2, -1, 0, 1, 2), 2.5, 2.5,
                '局部数据的育种值 ûₚ', '', xmin=-2.5, ymin=-2.5)
    subscript(s.text(plot_x, plot_y-26, '完整数据的育种值 û', 18, MUTED), 'w')
    partial = [i/5 for i in range(-11, 12)]
    rng = Random(31)
    residuals = [rng.gauss(0, .21) for _ in partial]
    residual_fit = linear_regression(partial, residuals)
    slopes = (1.0, .95, .75)
    whole = [slopes[-1]*x+resid-residual_fit.intercept-residual_fit.slope*x
             for x, resid in zip(partial, residuals)]
    for x, y in zip(partial, whole):
        s.circle(X(x), Y(y), 4.5, BLUE, 'white', 1.1)
    for slope, col, dash in zip(slopes, (INK, TEAL, CORAL), ('9 5', '3 5', None)):
        s.line(X(-2.35), Y(-2.35*slope), X(2.35), Y(2.35*slope), col, 2.6, dash=dash)
    heading(s, RIGHT, 756, '均值偏差与离散程度分别检查')
    eq = s.text(RIGHT, 795, 'Δ', 20)
    subscript(eq, 'p,w', ' = mean(ûₚ) − mean(û')
    subscript(eq, 'w', ')；理想 Δ = 0')
    eq = s.text(RIGHT, 834, 'b', 20)
    subscript(eq, 'w,p', ' = Cov(û')
    subscript(eq, 'w', ', ûₚ) / Var(ûₚ)；理想 b = 1.00')
    note(s, RIGHT, 862, BODY, ROSE, 'b < 0.85｜早期预测过度离散',
         ['回查 Tau/Omega 校正与选育偏倚，复核极高 GEBV 候选。'], CORAL)
    s.foot('左图为正文模拟验证结果。右图散点对应红线，参考线用于区分斜率偏离与均值偏差。')
    s.model(dict(cross_validation=dict(total_population=300, total_families=25, family_size=12,
                                       cv_pool=240, cv_families=20, unphenotyped_candidates=60,
                                       folds=5, per_fold_train=192, per_fold_test=48,
                                       grouped_holdout_families_per_fold=4,
                                       random_individual=validation[0], family_holdout=validation[1]),
                 lr=dict(bias='mean(u_partial) - mean(u_whole)',
                         dispersion='cov(u_whole, u_partial) / var(u_partial)',
                         ideal_bias=0, ideal_slope=slopes[0], inflation_threshold=.85,
                         schematic_stable_slope=slopes[1], schematic_inflated_slope=slopes[2],
                         schematic_seed=31, scatter=dict(partial=partial, whole=whole),
                         scatter_bias=mean(partial)-mean(whole),
                         scatter_fit_slope=linear_regression(partial, whole).slope)))
    return s.save()


def selection_ocs():
    s = SVG('05-06-selection-index-and-ocs-frontier.svg',
            '育种决策｜多性状指数与最优贡献选择',
            '选择指数处理性状间的相关响应；OCS 在遗传进展与长期近交控制之间分配后代名额。', 1140)
    panels(s, ('经济选择指数｜把相关响应纳入目标', '主产与繁殖或健康存在负遗传相关的情境示意。'),
           ('OCS｜遗传进展与近交增量的前沿', '示意候选群体；横轴用共祖量 cᵀKc 表示近交成本。'))

    s.rect(LEFT, 275, BODY, 123, SKY, r=12)
    heading(s, LEFT+21, 310, '指数权重  b = P⁻¹Ga', BLUE)
    equation = s.text(LEFT+21, 342, 'H = aᵀA     ｜     I = bᵀx     ｜     ΔA = (i / σ', 19)
    subscript(equation, 'I', ') Gᵀb')
    s.text(LEFT+21, 373, 'P = Var(x)；G = Cov(x, A)；a 为经济权重向量。', 19)
    heading(s, LEFT, 463, '同一群体｜两种目标下的响应方向')
    outcomes = (
        ('主产性状', ('↑ 正响应', '↑ 正响应')),
        ('繁殖 / 健康', ('↓ 负响应', '↑ 正响应')),
    )
    for x, title, fill, col in ((363, '单性状高产选留', ROSE, CORAL),
                                 (618, '多性状 / 约束指数', MINT, TEAL)):
        s.rect(x-113, 499, 226, 230, fill, r=12)
        center(s, x, 540, title, 20, col, 700)
    for i, (trait, response) in enumerate(outcomes):
        y = 607+77*i
        s.text(LEFT, y, trait, 20, weight=700)
        for x, direction in zip((363, 618), response):
            center(s, x, y, direction, 23, CORAL if direction.startswith('↓') else TEAL, 700)
    note(s, LEFT, 775, BODY, SAND, '约束指数｜显式限制不利的相关响应',
         ['单性状高强度选留可能持续拖累繁殖与健康。',
          '按经济权重与遗传协方差联合选留，必要时限制负响应。'], GOLD)
    s.text(LEFT, 955, '方向为可行情景；实际响应取决于输入协方差、权重与约束。', 18, MUTED)

    # Identical EBV sets in the two sexes, unrelated candidates, K = I/2.
    # By symmetry each sex uses the same shares summing to one half.
    # The constrained optimum has shares proportional to max(EBV - cutoff, 0).
    ebv = (1.0, .995, .985, .97, .94, .82)

    def frontier_point(cutoff):
        weights = [max(score-cutoff, 0) for score in ebv] if cutoff is not None else [1]*len(ebv)
        shares = [weight/(2*sum(weights)) for weight in weights]
        return dict(coancestry=sum(share*share for share in shares),
                    delta_g=2*sum(share*score for share, score in zip(shares, ebv)),
                    contribution_per_sex=shares)

    cutoffs = [None]+[ebv[0]-10**(2-i/60) for i in range(314)]
    knee_cutoff, trunc_cutoff = .87, .997
    knee = frontier_point(knee_cutoff)
    truncation = frontier_point(trunc_cutoff)
    frontier = [frontier_point(cutoff) for cutoff in cutoffs]+[truncation]
    X, Y = axes(s, 923, 396, 544, 257, (.05, .10, .15, .20, .25), (.95, .975, 1), .268,
                1.014, '群体共祖水平 cᵀKc（长期近交代理）', '单代遗传进展 ΔG（示意单位）',
                xmin=.035, ymin=.944)
    red_start = .20
    s.rect(X(red_start), 397, X(.268)-X(red_start), 255, ROSE, r=0).set('fill-opacity', '.62')
    s.poly([(X(point['coancestry']), Y(point['delta_g'])) for point in frontier], TEAL, 3.6)
    for point, col in ((knee, TEAL), (truncation, CORAL)):
        s.circle(X(point['coancestry']), Y(point['delta_g']), 8, col, 'white', 2)
    s.text(RIGHT, 291, 'max  cᵀÂ    ｜    cᵀKc ≤ C', 23, BLUE, weight=700)
    s.text(RIGHT, 329, '公、母各占总贡献的 1/2；所有 c ≥ 0。', 18, MUTED)
    s.text(X(red_start)+12, 610, '高共祖区（示意）', 17, CORAL)
    s.text(1495, 375, '截断选择', 18, CORAL, 'end', 700)
    s.line(X(truncation['coancestry']), 386, X(truncation['coancestry']),
           Y(truncation['delta_g'])-12, CORAL, 1.4, dash='3 4')
    s.line(X(knee['coancestry'])+10, Y(knee['delta_g'])+4, 1043, 523, TEAL, 1.6)
    s.text(1056, 535, '膝部｜极小的进展代价', 20, TEAL, weight=700)
    s.text(1056, 572, '换取数倍更低的共祖水平', 19, TEAL)
    s.text(RIGHT, 750, '高强度截断（单亲可达 0.5）会拉高长期共祖，数代后损失遗传方差。', 17, CORAL)
    note(s, RIGHT, 785, BODY, MINT, '长期｜贡献向量 c',
         ['分配每只候选亲本的后代名额，控制祖先的长期共祖贡献。'])
    s.rect(RIGHT, 907, BODY, 92, SKY, r=12)
    subscript(heading(s, RIGHT+21, 942, '短期｜配对矩阵 m', BLUE), 'ij')
    s.text(RIGHT+21, 974, '在名额已定的条件下安排谁配谁，降低当代后代近交。', 19)
    s.foot('左为方向示意。右为合成候选一代贡献优化；截断点允许单亲上限 0.5（K=I/2 下当代 F1=0）。')
    s.model(dict(selection_index=dict(objective='H = a^T A', index='I = b^T x',
                                      weights='P^-1 G a', response='(i / sigma_I) G^T b',
                                      example_response_directions=dict(single_trait=(1, -1), constrained=(1, 1)),
                                      trait_order=('production', 'reproduction_or_health')),
                 ocs=dict(objective='max c^T Ahat', coancestry_constraint='c^T K c <= C',
                          sex_contribution=(.5, .5), minimum_contribution=0,
                          illustrative=True, ebv_per_sex=ebv, K_diagonal=.5, K_off_diagonal=0,
                          knee=knee, knee_cutoff=knee_cutoff, truncation=truncation, frontier=frontier,
                          high_coancestry_region_start=red_start,
                          coancestry_reduction_factor=truncation['coancestry']/knee['coancestry'],
                          delta_g_cost=truncation['delta_g']-knee['delta_g'],
                          mating_offspring_inbreeding=0,
                          contribution_variable='c', mating_variable='m_ij')))
    return s.save()


FIGURES = (bayesian_priors, mcmc_diagnostics, rkhs_kernel, multitrait_gxe, validation_lr, selection_ocs)


def main():
    for plot in FIGURES:
        print(plot().name)


if __name__ == '__main__':
    main()
