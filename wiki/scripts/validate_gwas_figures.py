#!/usr/bin/env python3
"""Validate GWAS SVGs and all Wiki Markdown links.

Run with /usr/bin/python3 (PyGObject, librsvg/Pango, cairo) and pandoc.
Both JSON reports are written before returning a failing status for audit issues.
"""
from collections import Counter
from itertools import accumulate
import json
import math
from pathlib import Path
import re
from statistics import NormalDist, linear_regression, mean
import subprocess
import tempfile
from urllib.parse import unquote, urlsplit
import xml.etree.ElementTree as ET

from gi.repository import GLib

from plot_popgen_figures import ROOT
from sequencing_markdown_links import anchors, prose
import validate_popgen_figures as geometry

TOPIC = ROOT / '03-GWAS与Post-GWAS'
OUT = TOPIC / 'assets'
ISSUES = ('text_collisions', 'text_graphic_collisions', 'outside_canvas', 'graphics_outside_canvas')


class ScientificChecks:
    """Compare embedded inputs, independently calculated results and printed labels."""

    def __init__(self, svg, article):
        self.model = json.loads(svg.get('data-model'))
        self.labels = '\n'.join(' '.join(''.join(node.itertext()).split())
                                for node in svg.findall('.//' + geometry.NS + 'text'))
        self.article = article
        self.results = []

    def check(self, name, passed, **details):
        self.results.append(dict(check=name, passed=bool(passed), **details))

    def equal(self, name, actual, expected):
        self.check(name, actual == expected, actual=actual, expected=expected)

    def close(self, name, actual, expected):
        passed = len(actual) == len(expected) and all(
            math.isclose(a, b, rel_tol=1e-10, abs_tol=1e-12) for a, b in zip(actual, expected)
        )
        self.check(name, passed, actual=actual, expected=expected)

    def contains(self, where, *snippets):
        content = getattr(self, where)
        patterns = [r'(?<![\d.])' + re.escape(s) + r'(?!\d|\.\d)' if s[0].isdigit() and s[-1].isdigit()
                    else re.escape(s) for s in snippets]
        missing = [s for s, p in zip(snippets, patterns) if not re.search(p, content)]
        self.check(where + '_match', not missing, expected=snippets, missing=missing)


def rint(c, m):
    values = [10, 20, 20, 40]
    c.equal('phenotypes', m['values'], values)
    ranks = [1 + sum(other < value for other in values) + (values.count(value) - 1) / 2
             for value in values]
    p = [(rank - .5) / len(values) for rank in ranks]
    c.close('average ranks', m['average_ranks'], ranks)
    c.close('plotting probabilities', m['probabilities'], p)
    c.close('normal scores', m['normal_scores'], [NormalDist().inv_cdf(x) for x in p])
    c.contains('labels', '平均秩 r\n1\n2.5\n2.5\n4', '0.125\n0.500\n0.500\n0.875',
               '−1.150\n0\n+1.150', 'D-INT', 'I-INT', '残差 RINT 后仍需纳入 C')
    c.contains('article', '[10, 20, 20, 40]', '[1, 2.5, 2.5, 4]',
               '[0.125, 0.500, 0.500, 0.875]', '[-1.15035, 0.00000, 0.00000, +1.15035]')


def confounding(c, m):
    groups = [[[0, 0, 1, 1], [0, 0, 0, 0]], [[1, 1, 2, 2], [4, 4, 4, 4]]]
    c.equal('eight observations', m['groups'], groups)
    (g_a, y_a), (g_b, y_b) = groups
    slope, intercept = linear_regression(g_a + g_b, y_a + y_b)
    c.close('pooled regression', [m['slope'], m['intercept']], [slope, intercept])
    c.close('SE example parameters', [m['n'], m['sigma_e'], m['beta'], *m['se_curve_domain']],
            [1000, 1, .1, .005, .5])
    c.equal('compared frequencies', [row[0] for row in m['comparisons']], [.01, .50])
    for p, se, z in m['comparisons']:
        expected_se = 1 / math.sqrt(2000 * p * (1 - p))
        c.close(f'SE and Z at p={p}', [se, z], [expected_se, .1 / expected_se])
    c.contains('labels', 'A 组 斜率 = 0', 'B 组 斜率 = 0', '混合斜率 = +2.0',
               'p = 0.01 SE = 0.2247', 'p = 0.50 SE = 0.0447', 'Z ≈ 0.445', 'Z ≈ 2.24', '5.03 倍')
    c.contains('article', '(0, 0, 1, 1)', '(1, 1, 2, 2)', '+2.0', '0.2247', '0.0447', '0.445', '2.24')


def simplem(c, m):
    c.equal('QQ schematic and simpleM cutoff', [m['qq_schematic'], m['qq_calibrated_lambda'],
                                                  m['simplem_cutoff']], [True, 1, .995])
    cases = m['cases']
    c.equal('eigenvalues', [case['eigenvalues'] for case in cases], [[2, 2, 0, 0], [1, 1, 1, 1]])
    for case in cases:
        eigenvalues = case['eigenvalues']
        share = [value / sum(eigenvalues) for value in accumulate(eigenvalues, initial=0)]
        effective = next(i for i, value in enumerate(share) if value >= .995)
        c.close(f'simpleM case with Meff={effective}', [*case['cumulative_pct'], case['effective'],
                                                        case['threshold']],
                [*(100 * value for value in share), effective, .05 / effective])
    c.contains('labels', '理想 λGC ≈ 1.00', '99.5% 门槛', 'Meff = 2\n阈值 0.05 / Meff = 0.025',
               'Meff = 4\n阈值 0.05 / Meff = 0.0125', '0.4549364')
    c.contains('article', '99.5%', r'0.05/M_{\text{eff}}')


def loco(c, m):
    c.equal('kinship inputs and retained markers',
            [m['variances'], m['genotype_norm_sq'], m['total_markers'], m['removed_markers']],
            [[1, 1], 100, 1000, 100])
    c.equal('retained markers', m['retained_markers'], m['total_markers'] - m['removed_markers'])
    c.equal('directional eigenvalues', [x['kappa'] for x in m['comparisons']], [4, 1])
    for row in m['comparisons']:
        vg, ve = m['variances']
        info = m['genotype_norm_sq'] / (vg * row['kappa'] + ve)
        c.close(row['background'], [row['info'], row['se']], [info, 1 / math.sqrt(info)])
    c.contains('labels', 'κ = 4\n20.0\nSE = 0.2236', 'κ = 1\n50.0\nSE = 0.1414',
               '(1000 K(all) − 100 K(c)) / 900', '留出第 c 条染色体的标记列')
    c.contains('article', '20.0', '50.0', '0.2236', '0.1414', '1,000 个位点', '/ 900')


def farmcpu(c, m):
    rows = m['models']
    c.equal('BIC candidate models', [m['n'], [(x['name'], x['rss'], x['k']) for x in rows]],
            [100, [('A', 100, 1), ('B', 80, 2), ('C', 79, 3)]])
    fits, penalties, scores = [], [], []
    for row in rows:
        n = m['n']
        fit, penalty = n * math.log(row['rss'] / n), row['k'] * math.log(n)
        fits.append(fit)
        penalties.append(penalty)
        scores.append(fit + penalty)
        c.close(f'BIC model {row["name"]}', [row['fit'], row['penalty'], row['bic']], [fit, penalty, fit + penalty])
        c.contains('labels', f'模型 {row["name"]}\nRSS = {row["rss"]} k = {row["k"]}\n'
                   + f'{fit + penalty:+.3f}'.replace('-', '−'))
        article_row = ' | '.join(f'`{value}`' for value in
                                 (row['rss'], row['k'], f'{fit:.3f}', f'{penalty:+.3f}', f'{fit + penalty:+.3f}'))
        table_row = re.search(r'^\| (?:\*\*)?模型 ' + row['name'] + r'(?:\*\*)? \| (.*)$', c.article, re.M)
        c.check(f'BIC article row {row["name"]}', table_row is not None and
                article_row in table_row[1].replace('**', ''), expected=article_row)
    c.equal('minimum BIC', m['minimum_bic_model'], 'ABC'[scores.index(min(scores))])
    c.contains('labels', '按 |r| 阈值过滤候选', '物理分箱', '随机模型择优', '固定效应 BIC 择优',
               '模型 B 得分最低：−13.104',
               f'拟合项再降 {fits[1] - fits[2]:.3f}，惩罚项却增加 {penalties[2] - penalties[1]:.3f}')
    c.check('no squared-correlation filtering label', not re.search(r'r\s*(?:²|\^\s*2)', c.labels, re.I))
    c.contains('article', r'Pearson 相关 $|r|$ 阈值', '|r| = 0.7')


def regenie(c, m):
    c.equal('output column and sign', [m['scale_schematic'], m['output_column'], m['log10p_sign']],
            [True, 'LOG10P', -1])
    c.equal('Step 1 order', [row[0] for row in m['regenie_step1']],
            ['块内 L2 岭回归', '跨块全基因组回归', '输出留一染色体预测   ŷ(−c)（LOCO）'])
    c.contains('labels', 'PLINK2 --glm', 'GEMMA', 'GCTA --mlma-loco', 'fastGWA', 'REGENIE / SAIGE',
               '块内 L2 岭回归', '跨块全基因组回归', 'ŷ(−c)（LOCO）', 'Step 2 高密度或填充位点检验',
               '输出列 LOG10P = −log₁₀(P)')
    c.contains('article', 'LOG10P（已是 -log10(P)）', 'REGENIE', 'fastGWA', 'SAIGE', 'LOCO')


def binary(c, m):
    c.equal('risk inputs', [m['odds_ratio'], m['baseline'], m['strata_baselines'], m['cases'], m['controls']],
            [2, [.1, .5], [.1, .8], 100, 100000])

    def odds(p):
        return p / (1 - p)

    def risk(p):
        return 1 - 1 / (1 + 2 * odds(p))

    p0 = m['baseline']
    c.close('risk after exposure and risk ratios', m['risks'] + m['risk_ratios'],
            [*(risk(p) for p in p0), *(risk(p) / p for p in p0)])
    strata = m['strata_baselines']
    p_a, p_b = mean(strata), mean(map(risk, strata))
    c.close('pooled risk and marginal OR', [*m['pooled_risks'], m['pooled_or']], [p_a, p_b, odds(p_b) / odds(p_a)])
    c.close('effective case-control sample size', [m['neff']], [4 / (1 / m['cases'] + 1 / m['controls'])])
    qq = m['qq']
    c.check('SPA teaching schematic', qq['schematic'] and
            abs(qq['spa'][-1] - qq['expected'][-1]) < qq['normal'][-1] - qq['expected'][-1])
    c.contains('labels', 'p₀ = 0.10 → p₁ = 0.1818\nRR = 1.82', 'p₀ = 0.50 → p₁ = 0.6667\nRR = 1.33',
               '合并 OR ≈ 1.408', '0.45 升至 0.5354', '100 病例 / 100,000 对照', '≈ 399.6', 'QQ 示意')
    c.contains('article', '0.1818', '0.6667', '1.818', '1.333', '0.5354', '1.408', '399.6')


def burden(c, m):
    c.equal('signed scores', [m['scores'], m['same_direction_scores']], [[2, -2], [2, 2]])
    opposite, same = ([sum(x*x for x in scores), sum(scores)**2]
                      for scores in (m['scores'], m['same_direction_scores']))
    c.equal('SKAT-O endpoints and signed burden', [m['opposite_endpoints'], m['same_endpoints'], m['signed_burden']],
            [opposite, same, sum(m['scores'])])
    c.equal('Burden and SKAT statistics', [m['q_burden'], m['q_skat']], opposite[::-1])
    c.contains('labels', 'Burden\n0\nSKAT\n8', '2² + (−2)² = 8', 'ρ = 0 SKAT', 'ρ = 1 Burden')
    c.contains('article', r'Q_\rho = 8(1-\rho)', r'\text{Burden}=0', r'\text{SKAT}=8')


def harmonization(c, m):
    c.equal('cohort inputs', [m['cohort_1'], m['cohort_2']], [['A', 'G', .2, .3], ['G', 'A', -.2, .7]])
    ea, oa, beta, f = m['cohort_2']
    c.equal('aligned alleles', m['aligned'][:2], [oa, ea])
    c.close('aligned beta and EAF', m['aligned'][2:], [-beta, 1 - f])
    c.equal('palindrome examples', [m['palindrome_pairs'], m['ambiguous_interval'], m['frequency_pairs']],
            [['A/T', 'C/G'], [.42, .58], [[.20, .80], [.49, .51]]])
    c.contains('labels', '队列 1\nA\nG\n+0.20\n0.30',
               '队列 2（原始）\nG\nA\n−0.20\n0.70', '队列 2（对齐）\nA\nG\n+0.20\n0.30',
               'A/T 与 C/G', '0.42 < EAF < 0.58', '0.20\n0.80\n0.49\n0.51')
    c.contains('article', 'EA=A, OA=G, BETA=+0.20, EAF=0.30', 'EA=G, OA=A, BETA=-0.20, EAF=0.70',
               '0.42 < EAF < 0.58', 'EA=A, EAF=0.49')


def joint_abf(c, m):
    r, (a, b) = m['r'], m['true_joint']
    c.equal('signed LD and BFs', [r, a, b, m['bfs']], [.8, 1, 0, [50, 30, 15, 5]])
    c.close('R times joint effects', m['marginal'], [a + r*b, r*a + b])
    x, y = m['marginal']
    det = 1 - r*r
    c.close('matrix inversion', [m['determinant'], *m['joint']], [det, (x-r*y)/det, (y-r*x)/det])
    posterior = [bf / sum(m['bfs']) for bf in m['bfs']]
    cumulative = list(accumulate(posterior))
    c.close('normalized posterior and cumulative', m['posterior'] + m['cumulative'], posterior + cumulative)
    size = next(i for i, value in enumerate(cumulative, 1) if value >= .95)
    c.equal('minimal 95% credible set', m['credible_set'], list('ABCD'[:size]))
    c.contains('labels', '位点 1\n1.00\n1.00', '位点 2\n0.80\n0.00', '本例为 0.36',
               '0.50\nA\nBF = 50', '0.30\nB\nBF = 30', '0.15\nC\nBF = 15',
               '0.05\nD\nBF = 5', '95% CS = {A, B, C}')
    c.contains('article', 'r = 0.80', '50, 30, 15, 5', '0.50, 0.30, 0.15, 0.05', '{A, B, C}', '0.95')


def susie(c, m):
    c.equal('PIP example inputs', [m['alpha'], m['model_sizes'], m['model_probabilities']],
            [[.80, .30], [1, 1, 2], [.40, .20, .40]])
    expected = sum(n * p for n, p in zip(m['model_sizes'], m['model_probabilities'], strict=True))
    c.close('PIP and posterior expected count', [m['pip'], m['expected_count']],
            [1 - math.prod(1 - p for p in m['alpha']), expected])
    components = m['component_probabilities']
    c.close('normalized component distributions', [sum(values) for values in components], [1, 1, 1])
    selected = []
    for values in components[:2]:
        order = sorted(range(len(values)), key=lambda i: -values[i])
        mass = list(accumulate(values[i] for i in order))
        size = next(i for i, p in enumerate(mass, 1) if p >= .95 - 1e-12)
        selected.append(sorted(order[:size]))
    c.equal('component credible sets', m['credible_indices'], selected)
    c.equal('illustrative purity', [m['schematic'], m['illustrative_purity'], m['purity_cutoff']],
            [True, [.82, .71, .12], .5])
    c.contains('labels', 'CS1：2 个', 'CS2：3 个', '示例纯度 0.82', '示例纯度 0.71', '示例纯度 0.12',
               '最小成对 |r|', '纯度 < 0.5', 'α₁ⱼ = 0.80，α₂ⱼ = 0.30', 'PIPⱼ = 0.86', '= 1.40')
    c.contains('article', '0.80', '0.30', '0.86', '1.40', '>= 0.5', '0.40, 0.20, 0.40')


def rss(c, m):
    r, (a, b) = m['reference_r'], m['algebra_theta']
    c.equal('illustrative reference and diagnostic flags',
            [m['schematic'], r, m['observed_z'], m['example_s_flag'], m['illustrative_pip_lower_bound']],
            [True, .95, [6, -6], .1, .99])
    c.close('R times signed effects', [a + r*b, r*a + b], m['observed_z'])
    c.check('opposite-sign outliers', all(x*y < 0 for x, y in m['outliers']) and
            max(abs(x-y) for x, y in m['matched']) < min(abs(x-y) for x, y in m['outliers']))
    c.contains('labels', 'kriging_rss', 'r = +0.95', 'Z = (+6, −6)ᵀ', '(+120, −120)ᵀ',
               's ≈ 0', '例如 s > 0.1', 'PIP > 0.99', 'PIP 为情景示意', '有符号 LD')
    c.contains('article', 'kriging_rss', 'estimate_s_rss', 'PIP > 0.99', '有符号')


def eqtl(c, m):
    c.equal('expression and junction inputs', [m['beta'], m['expression'], m['junction_counts']],
            [.4, [2, 2.4, 2.8], [[20, 80], [50, 50], [80, 20]]])
    c.close('fold change and per-allele slopes',
            [m['fold'], *(b-a for a, b in zip(m['expression'][:-1], m['expression'][1:]))],
            [2**m['beta'], .4, .4])
    c.equal('junction totals', [sum(row) for row in m['junction_counts']], [100]*3)
    c.contains('labels', 'β = 0.4，每份等位基因对应 1.32×', 'RINT 表达量：β 表示秩逆正态分数差',
               '20\n80\n50\n50\n80\n20', '0.20 → 0.50 → 0.80', '总读数均为 100',
               '细胞比例 c 固定', '两类细胞各自的表达固定', 'c·eA + (1 − c)·eB')
    c.contains('article', '1.32', '20 / 80', '50 / 50', '80 / 20', '0.20', '0.50', '0.80',
               r'ce_A + (1-c)e_B')


def coloc(c, m):
    posterior = m['posterior']
    c.equal('H0 to H4 posterior', posterior, [.40, .25, .25, .01, .09])
    both = sum(posterior[3:])
    c.close('partition and conditional H4', [sum(posterior), m['both_associated'], m['conditional_h4']],
            [1, both, posterior[4] / both])
    c.contains('labels', '0.40\nH0', '0.25\nH1', '0.25\nH2', '0.01\nH3', '0.09\nH4',
               'H4 / (H3 + H4) = 0.90', 'PP.H4 = 0.09', 'H0 + H1 + H2 = 0.90',
               'GWAS A × eQTL B → 支持不同变异（H3）', 'GWAS B × eQTL B → 支持共享变异（高 PP.H4）')
    c.contains('article', '0.40, 0.25, 0.25, 0.01, 0.09', '0.90', 'coloc.susie')


def smr(c, m):
    c.equal('Wald and HEIDI inputs', [m['beta_trait'], m['beta_expression'], m['nsnp_heidi']], [.2, .4, 4])
    c.close('Wald ratio', [m['wald']], [m['beta_trait'] / m['beta_expression']])
    c.contains('labels', 'Wald 比值 0.2 / 0.4 = 0.5', 'nsnp_HEIDI = 4 表示纳入 4 个标记',
               '低功效时，未拒绝仍可能漏掉连锁', '遗传预测表达与性状的关联',
               '无法单独区分 ① 表达介导与 ② 水平多效')
    c.contains('article', r'0.2 / 0.4 = \mathbf{0.5}', 'nsnp_HEIDI = 4', '多效', '连锁')


def coordinates(c, m):
    c.equal('coordinate examples', [m['genes'], m['query'], m['closed']], [[[0, 1000], [1200, 2000]], 900, [101, 200]])
    q = m['query']
    c.equal('gene body distances', m['body_distances'], [max(a-q, q-b, 0) for a, b in m['genes']])
    c.equal('positive-strand TSS distances', m['tss_distances'], [abs(q-a) for a, _ in m['genes']])
    c.equal('half-open conversion', m['half_open'], [m['closed'][0]-1, m['closed'][1]])
    c.equal('overlap and annotation rows', [m['overlaps'], m['annotation_rows']], [[20-15, 20-20], 1*2*3])
    c.contains('labels', '[101, 200] → BED 0 基半开 [100, 200)，长度均为 100 bp', '重叠 5 bp', '重叠 0 bp',
               'pos = 900', '按基因体距离选 A\nA：0 bp B：300 bp', '按 TSS 距离选 B\nA：900 bp B：300 bp',
               'end − 1', '负链下游偏移 t − x', '1 个变异 × 2 个转录本 × 3 条注释 = 6 行')
    c.contains('article', '[100, 200)', '5 bp', '0 bp', 'pos = 900', '300', 't - x', '变成 6 行')


def ldsc(c, m):
    single = m['single_trait']
    c.equal('schematic intercepts and LD bins',
            [[row['intercept'] for row in single], m['cross_intercepts'], m['ld_bins']],
            [[1.02, 1.25], [0, .16], [5, 10, 15, 20, 25, 30, 35]])
    c.check('different single-trait slopes and one shared cross-trait slope',
            single[0]['slope'] > single[1]['slope'] > 0 and m['cross_slope'] > 0)
    c.equal('heritabilities and correlations', [m['h2'], m['rg'], m['re']], [[.25, .36], .50, -.50])
    a, b = m['h2']
    rp = math.sqrt(a*b) * m['rg'] + math.sqrt((1-a)*(1-b)) * m['re']
    c.close('genetic and residual decomposition of phenotype correlation', [m['rp']], [rp])
    c.contains('labels', '截距 1.02', '截距 1.25', '(Nh² / M)·ℓⱼ', 'ρₛNₛ / √(N₁N₂)',
               'h₁² = 0.25，h₂² = 0.36，rɡ = 0.50，rₑ = −0.50', f'rₚ ≈ −{abs(rp):.3f}')
    c.contains('article', 'LDSC Intercept = 1.02', r'\mathrm{Cov}_g', r'\sqrt{h_1^2 h_2^2}')


def prs(c, m):
    c.equal('hard threshold weights', m['hard_weights'], [0, 0, .36, 0, 0, 0, 0, 0])
    c.equal('illustrative shrinkage weights', m['shrinkage_weights'], [.035, .073, .18, .105, .051, .022, .012, .028])
    c.equal('illustrative relative performance and overlap', [m['relative_delta_r2'], m['overlap']],
            [[1, 1.8, .4], .1])
    c.contains('labels', '8 个关联 SNP', 'C+T｜区块内只保留 Lead SNP', 'PRS-CS / LDpred2',
               '1.0×\n同祖源\n独立测试', '1.8×\n同祖源\n10% 样本重叠', '0.4×\n跨祖源\n独立测试',
               '三根柱高均为示意', '权重与剂量须使用同一效应等位基因')
    c.contains('article', '唯一 Lead SNP', '连续收缩', '独立的测试集', '样本重叠', '跨祖源')


AUDITS = {
    '03-01-rint-and-trait-scale': rint,
    '03-01-population-confounding-and-se': confounding,
    '03-01-qq-lambda-and-simplem': simplem,
    '03-02-lmm-loco-proximal-contamination': loco,
    '03-02-farmcpu-and-blink': farmcpu,
    '03-02-gwas-tool-landscape-and-regenie': regenie,
    '03-03-binary-or-imbalance-and-spa': binary,
    '03-03-burden-skat-and-skato': burden,
    '03-03-harmonization-and-palindrome-traps': harmonization,
    '03-04-marginal-vs-joint-and-abf': joint_abf,
    '03-04-susie-iterative-single-effects': susie,
    '03-04-susie-rss-ld-mismatch-diagnostic': rss,
    '03-05-eqtl-sqtl-and-cell-composition': eqtl,
    '03-05-coloc-h0-h4-and-susie': coloc,
    '03-05-smr-heidi-vs-twas-causality': smr,
    '03-06-coordinate-mapping-and-l2g': coordinates,
    '03-06-ldsc-intercept-and-rg': ldsc,
    '03-06-prs-methods-and-ancestry-drop': prs,
}


def markdown_nodes(value):
    if isinstance(value, dict):
        yield value
        yield from markdown_nodes(value.get('c'))
    elif isinstance(value, list):
        for item in value:
            yield from markdown_nodes(item)


def parse_markdown(source):
    parsed = subprocess.run(
        ['pandoc', '--from=commonmark_x+sourcepos+tex_math_dollars', '--to=json'],
        input=source.read_text(encoding='utf-8'),
        check=True, capture_output=True, text=True, encoding='utf-8',
    )
    return list(markdown_nodes(json.loads(parsed.stdout)['blocks']))


def audit_markdown(articles):
    files = sorted(ROOT.rglob('*.md'))
    nodes = {source: parse_markdown(source) for source in files}
    headings = {source: {node['c'][1][0] for node in doc if node['t'] == 'Header'}
                | anchors(prose(source.read_text(encoding='utf-8'))) for source, doc in nodes.items()}
    checks, broken = [], []
    ignored_http = ignored_other_urls = 0
    article_images = {source: [] for source in articles.values()}
    for source, doc in nodes.items():
        for node in doc:
            kind = node['t']
            if kind not in ('Link', 'Image'):
                continue
            attrs, _, (destination, _) = node['c']
            url = urlsplit(destination)
            if url.scheme in ('http', 'https') or url.netloc:
                ignored_http += 1
                continue
            if url.scheme:
                ignored_other_urls += 1
                continue
            path, fragment = unquote(url.path), unquote(url.fragment)
            target = source
            if path:
                target = ((ROOT / path.lstrip('/')) if path.startswith('/') else (source.parent / path)).resolve()
            target_name = str(target.relative_to(ROOT)) if target.is_relative_to(ROOT) else str(target)
            exists = target.is_file()
            if exists and fragment and target.suffix.lower() == '.md' and target not in headings:
                headings[target] = anchors(prose(target.read_text(encoding='utf-8')))
            fragment_valid = not fragment or (exists and (
                target.suffix.lower() != '.md' or fragment in headings[target]
            ))
            position = dict(attrs[2]).get('data-pos', '')
            row = dict(source=str(source.relative_to(ROOT)), line=int(position.split(':', 1)[0]) if position else None,
                       kind=kind.lower(), target=destination, resolved_path=target_name,
                       fragment=fragment, exists=exists, fragment_valid=fragment_valid)
            checks.append(row)
            if not exists or not fragment_valid:
                broken.append(dict(row, reason='missing target file' if not exists else 'unresolved Markdown anchor'))
            if kind == 'Image' and source in article_images and target.parent == OUT and target.match('03-*.svg'):
                article_images[source].append(target_name)

    embed_errors = []
    embeds = {}
    for chapter, source in articles.items():
        expected = Counter(str((OUT / f'{name}.svg').relative_to(ROOT))
                           for name in AUDITS if name[3:5] == chapter)
        found = article_images[source]
        source_name = str(source.relative_to(ROOT))
        embeds[source_name] = found
        if Counter(found) != expected:
            embed_errors.append(dict(source=source_name, expected=sorted(expected.elements()), found=found))
    return dict(
        parser='Pandoc CommonMark X', markdown_files=len(files), internal_link_count=len(checks),
        internal_image_count=sum(row['kind'] == 'image' for row in checks),
        fragment_link_count=sum(bool(row['fragment']) for row in checks),
        ignored_http_links=ignored_http, ignored_other_urls=ignored_other_urls,
        valid_internal_link_count=len(checks) - len(broken), broken_internal_link_count=len(broken),
        topic_03_article_image_link_count=sum(map(len, embeds.values())),
        topic_03_article_images=embeds, topic_03_article_image_errors=embed_errors,
        broken_links=broken, checks=checks,
    )


def audit_figures(articles, preview_dir):
    rows = []
    paths = sorted(OUT.glob('03-*.svg'))
    expected = {f'{name}.svg' for name in AUDITS}
    present = {path.name for path in paths}
    for path in paths:
        row = dict(file=path.name, xml_valid=False, rendered=False, errors=[], scientific_checks=[],
                   **{key: [] for key in ISSUES})
        rows.append(row)
        try:
            svg = ET.parse(path).getroot()
            row['xml_valid'] = True
        except (ET.ParseError, OSError) as error:
            row['errors'].append(f'XML: {error}')
            continue
        try:
            row.update(geometry.audit_svg(path, svg, preview_dir=preview_dir))
            row['rendered'] = True
        except (AssertionError, GLib.Error, OSError, TypeError, ValueError) as error:
            row['errors'].append(f'Render or geometry: {type(error).__name__}: {error}')
        if path.stem not in AUDITS:
            continue
        try:
            article = articles[path.name[3:5]]
            checks = ScientificChecks(svg, article.read_text(encoding='utf-8'))
            row['article'] = str(article.relative_to(ROOT))
            row['scientific_checks'] = checks.results
            AUDITS[path.stem](checks, checks.model)
        except (KeyError, IndexError, OSError, ValueError, TypeError, StopIteration, ArithmeticError) as error:
            row['errors'].append(f'Scientific audit: {type(error).__name__}: {error}')
    summary = dict(
        svg_count=len(rows), expected_svg_count=len(expected),
        xml_valid_count=sum(row['xml_valid'] for row in rows), rendered_count=sum(row['rendered'] for row in rows),
        scientific_figures_passed=sum(bool(row['scientific_checks']) and not row['errors'] and
                                      all(check['passed'] for check in row['scientific_checks']) for row in rows),
        scientific_check_count=sum(len(row['scientific_checks']) for row in rows),
        scientific_failed_check_count=sum(not check['passed'] for row in rows for check in row['scientific_checks']),
        audit_error_count=sum(len(row['errors']) for row in rows),
        **{key: sum(len(row[key]) for row in rows) for key in ISSUES},
    )
    return dict(renderer='librsvg / Pango', summary=summary, missing_figures=sorted(expected - present),
                unexpected_figures=sorted(present - expected), checks=rows)


def main():
    articles = {path.name[:2]: path for path in sorted(TOPIC.glob('0[1-6]-*.md'))}
    with tempfile.TemporaryDirectory(prefix='gwas-figure-review-') as preview:
        figures = audit_figures(articles, Path(preview))
    markdown = audit_markdown(articles)
    geometry.write_json(OUT / 'gwas-figures-validation.json', figures)
    geometry.write_json(OUT / 'markdown-links-validation.json', markdown)

    summary = figures['summary']
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    print(f"Markdown: {markdown['markdown_files']} files, {markdown['internal_link_count']} internal links "
          f"({markdown['internal_image_count']} images), {markdown['broken_internal_link_count']} broken, "
          f"{markdown['topic_03_article_image_link_count']} GWAS article embeds.")
    failed = (
        figures['missing_figures'] or figures['unexpected_figures']
        or summary['scientific_figures_passed'] != summary['expected_svg_count']
        or summary['rendered_count'] != summary['expected_svg_count']
        or any(summary[key] for key in ISSUES)
        or markdown['broken_links'] or markdown['topic_03_article_image_errors']
        or markdown['topic_03_article_image_link_count'] != summary['expected_svg_count']
    )
    if failed:
        print('FAIL: see gwas-figures-validation.json and markdown-links-validation.json.')
        return 1
    print('PASS: all GWAS SVG checks and Wiki Markdown link checks passed.')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
