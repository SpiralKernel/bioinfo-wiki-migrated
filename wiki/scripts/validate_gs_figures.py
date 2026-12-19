#!/usr/bin/env python3
"""Validate Topic 05 (Genomic Prediction & Quantitative Genetics) SVGs and all Wiki Markdown links.

Run with /usr/bin/python3 (PyGObject, librsvg/Pango, cairo) and pandoc.
Both JSON reports are written before returning a failing status for audit issues.
"""
from collections import Counter
from fractions import Fraction
import json
import math
from pathlib import Path
import re
from statistics import covariance, mean, variance
import subprocess
import tempfile
from urllib.parse import unquote, urlsplit
import xml.etree.ElementTree as ET

from gi.repository import GLib

from plot_popgen_figures import ROOT
from sequencing_markdown_links import anchors, prose
import validate_popgen_figures as geometry

TOPIC = ROOT / '05-基因组预测与数量遗传'
OUT = TOPIC / 'assets'
ISSUES = ('text_collisions', 'text_graphic_collisions', 'outside_canvas', 'graphics_outside_canvas')


class ScientificChecks:
    """Compare embedded inputs, independently calculated results, and printed labels."""

    def __init__(self, svg, article):
        self.model = json.loads(svg.get('data-model'))
        self.labels = '\n'.join(
            ' '.join(''.join(node.itertext()).split())
            for node in svg.findall('.//' + geometry.NS + 'text')
        )
        self.article = article
        self.results = []

    def check(self, name, passed, **details):
        def clean(v):
            if isinstance(v, Fraction):
                return str(v)
            if isinstance(v, list):
                return [clean(x) for x in v]
            if isinstance(v, tuple):
                return [clean(x) for x in v]
            if isinstance(v, dict):
                return {k: clean(val) for k, val in v.items()}
            return v

        self.results.append(dict(check=name, passed=bool(passed), **{k: clean(val) for k, val in details.items()}))

    def equal(self, name, actual, expected):
        self.check(name, actual == expected, actual=actual, expected=expected)

    def close(self, name, actual, expected):
        passed = len(actual) == len(expected) and all(
            math.isclose(a, b, rel_tol=1e-9, abs_tol=1e-12) for a, b in zip(actual, expected)
        )
        self.check(name, passed, actual=actual, expected=expected)

    def contains(self, where, *snippets):
        content = getattr(self, where)
        patterns = [
            r'(?<![\d.])' + re.escape(s) + r'(?!\d|\.\d)' if s and s[0].isdigit() and s[-1].isdigit()
            else re.escape(s)
            for s in snippets
        ]
        missing = [s for s, p in zip(snippets, patterns) if not re.search(p, content)]
        self.check(where + '_match', not missing, expected=snippets, missing=missing)


def mat_transpose(a):
    return [list(row) for row in zip(*a)]


def mat_mul(a, b):
    bt = mat_transpose(b)
    return [[sum(x * y for x, y in zip(row, col)) for col in bt] for row in a]


def mat_inv_fraction(a):
    n = len(a)
    aug = [[Fraction(str(v)) for v in row] + [Fraction(i == j) for j in range(n)] for i, row in enumerate(a)]
    for i in range(n):
        pivot = aug[i][i]
        aug[i] = [v / pivot for v in aug[i]]
        for j in range(n):
            if j != i:
                factor = aug[j][i]
                aug[j] = [v - factor * w for v, w in zip(aug[j], aug[i])]
    return [row[n:] for row in aug]


def fisher_alpha(c, m):
    p, q, a, d = Fraction(4, 10), Fraction(6, 10), Fraction(1), Fraction(1, 2)
    hwe = [q * q, 2 * p * q, p * p]
    gvals = [Fraction(0), Fraction(3, 2), Fraction(2)]
    mu = sum(w * g for w, g in zip(hwe, gvals))
    alpha = a + d * (q - p)
    bv = [alpha * (x - 2 * p) for x in (0, 1, 2)]
    dom = [g - (mu + b) for g, b in zip(gvals, bv)]
    va = 2 * p * q * alpha * alpha
    vd = (2 * p * q * d) ** 2
    vg = sum(w * (g - mu) ** 2 for w, g in zip(hwe, gvals))
    c.close('Fisher alpha, mu, V_A, V_D, V_G', [m['mu'], m['alpha'], m['V_A'], m['V_D'], m['V_G']],
            list(map(float, [mu, alpha, va, vd, vg])))
    c.close('HWE frequencies and BV/D vectors', m['hwe_frequencies'] + m['breeding_values'] + m['dominance_deviations'],
            list(map(float, hwe + bv + dom)))
    p2 = Fraction(9, 10)
    alpha2 = a + d * (1 - 2 * p2)
    va2 = 2 * p2 * (1 - p2) * alpha2 * alpha2
    c.close('p=0.9 shifted alpha and V_A', [m['alternative_population']['alpha'], m['alternative_population']['V_A']],
            [float(alpha2), float(va2)])
    c.contains('labels', '1.04', '1.10', '0.5808', '0.0576', '0.6384')
    c.contains('article', '1.04', '1.10', '0.5808', '0.0576', '0.0648')


def repeatability_pe(c, m):
    h2, r = Fraction(1, 4), Fraction(1, 2)
    expected = [float(h2 / (r + (1 - r) / cnt)) for cnt in m['m']]
    c.close('h2_mean trajectory m=1..10', m['h2_mean'], expected)
    c.equal('m=4 exact 0.40 and limit 0.50', [m['h2_mean'][3], m['h2_mean_limit'], m['V_TE_over_V_P_at_m4']],
            [0.4, 0.5, 0.125])
    c.contains('labels', '0.25', '0.40', '0.4545', '0.50')
    c.contains('article', '0.40', '0.4545', '0.49505', '0.125')


def ml_vs_reml(c, m):
    obs = m['observations']
    mu = sum(obs) / len(obs)
    rss = sum((x - mu) ** 2 for x in obs)
    c.close('ML vs REML variance [1,2,3,4]', [m['RSS'], m['variance_ml'], m['variance_reml']],
            [rss, rss / 4, rss / 3])
    c.contains('labels', '2.5', '5.0', '1.25', '1.6667')
    c.contains('article', '1.25', '1.6667', 'AI-REML', 'ainverse')


def pedigree_inbreeding(c, m):
    c.equal('4-animal backcross F vector', m['F'], [0, 0, 0, 0.25])
    c.equal('Mendelian d_i and w_i', m['case_d'] + m['case_w'], [1, 1, 0.5, 0.5, 1, 1, 2, 2])
    c.close('inbred parents d=0.375 w=8/3', m['example_d'] + m['example_w'], [1.0, 0.5, 0.375, 1.0, 2.0, 8 / 3])
    c.contains('labels', '1.25', '0.25', '0.75', '0.375', '2.667')
    c.contains('article', '1.25', '0.25', '0.75', '0.5')


def pedigree_mme(c, m):
    lhs_sol = mat_mul(m['LHS'], [[v] for v in [m['mu_hat'], *m['EBV']]])
    c.close('MME LHS * sol == RHS', [row[0] for row in lhs_sol], m['RHS'])
    c.close('mu_hat and EBV', [m['mu_hat'], *m['EBV']], [14.3, -0.25, 0.25, 1.1, 0.425])
    c.close('animal 4 equals PA(1,3)', [m['EBV'][3]], [0.5 * (m['EBV'][0] + m['EBV'][2])])
    c.contains('labels', '14.30', '-0.250', '+0.250', '+1.100', '+0.425')
    c.contains('article', '14.30', '14.67', '+0.425')


def reliability_pev(c, m):
    rel_exp = [1 - pev / (diag * m['sigma_a2']) for pev, diag in zip(m['PEV'], m['A_diagonal'])]
    acc_exp = [math.sqrt(r) for r in rel_exp]
    c.close('REL with 1+F_i and accuracy sqrt(REL)', m['REL'] + m['accuracy'], rel_exp + acc_exp)
    c.close('no inbreeding correction animal 4 gives negative REL',
            [m['no_inbreeding_correction']['exact_REL']], [1 - m['PEV'][3]])
    c.contains('labels', '0.8750', '0.9500', '1.2063', '0.1250', '0.0350', '0.1871', '0.2063')
    c.contains('article', '0.8750', '1.2063', '0.0350', '0.1871', '0.2063', 'renaddXX.ped')


def vanraden_methods(c, m):
    h = lambda p: 2 * p * (1 - p)
    c.equal('rare/common Method 2 weight ratio exact',
            Fraction(m['method2']['rare_to_common_ratio_exact']), h(Fraction(1, 2)) / h(Fraction(1, 100)))
    for row in m['homozygote_error']['comparisons']:
        p = Fraction(str(row['p']))
        c.equal(f'homozygote miscall variance inflation p={p}',
                Fraction(row['delta_exact']), ((2 - 2 * p) ** 2 - (-2 * p) ** 2) / h(p))
    c.contains('labels', '0.0198', '25.3')
    c.contains('article', 'Method 1', 'Method 2')


def gblup_rrblup_equiv(c, m):
    z = [[Fraction(str(x)) for x in row] for row in m['Z']]
    y = [[Fraction(str(v))] for v in m['y']]
    g = [[Fraction(str(v)) for v in row] for row in m['G_exact']]
    g_sys = [[v + (i == j) for j, v in enumerate(row)] for i, row in enumerate(g)]
    u_g = mat_mul(mat_mul(g, mat_inv_fraction(g_sys)), y)
    lam_a = Fraction(str(m['s_exact']))
    ztz = mat_mul(mat_transpose(z), z)
    rr_sys = [[v + (i == j) * lam_a for j, v in enumerate(row)] for i, row in enumerate(ztz)]
    a_hat = mat_mul(mat_inv_fraction(rr_sys), mat_mul(mat_transpose(z), y))
    u_rr = mat_mul(z, a_hat)
    c.equal('a_hat exact (16/27, 8/27)', [x[0] for x in a_hat], [Fraction(16, 27), Fraction(8, 27)])
    c.equal('GBLUP == RR-BLUP exact (-20/27, +20/27)', u_g, u_rr)
    c.equal('exact values equal +-20/27', [x[0] for x in u_g], [Fraction(-20, 27), Fraction(20, 27)])
    c.contains('labels', '0.875', '10/7', '16/27', '8/27', '20/27', '0.740741')
    c.contains('article', '0.875', '20/27', '0.740741', '16/27')


def grm_centering_bend(c, m):
    spec = m['spectrum']
    c.equal('exact zero eigenvalue of centered GRM', min(spec['raw']), spec['exact_lambda_min'])
    c.close('shared centering offset 2*(0.45-0.30)', [m['centering']['shared_candidate_Z_mean']], [2 * (0.45 - 0.30)])
    c.close('blended spectrum 0.95*G + 0.05*I', spec['bent'], [0.95 * v + 0.05 for v in spec['raw']])
    c.contains('labels', '0.30', '0.45', 'A.mat', '0.95')
    c.contains('article', 'A.mat(X)', '0.05', '0.99')


def preselection_bias(c, m):
    c.close('top 30% selection fraction', [m['selected'] / m['family_size']], [0.3])
    c.contains('labels', 'Pre-selection Bias', 'ssGBLUP', 'H⁻¹')
    c.contains('article', 'Pre-selection Bias', 'ssGBLUP')


def ssgblup_h_matrix(c, m):
    a_inv = mat_inv_fraction(m['A'])
    a22_inv = mat_inv_fraction(m['A22'])
    g_inv = mat_inv_fraction(m['G'])
    c.equal('A22^-1 != (A^-1)_22', a22_inv, [[Fraction(4, 3), Fraction(-2, 3)], [Fraction(-2, 3), Fraction(4, 3)]])
    c.equal('(A^-1)_22 == 2I', [row[2:] for row in a_inv[2:]], [[Fraction(2), Fraction(0)], [Fraction(0), Fraction(2)]])
    h_inv = [row[:] for row in a_inv]
    for i in range(2):
        for j in range(2):
            h_inv[2 + i][2 + j] += g_inv[i][j] - a22_inv[i][j]
    h_exact = mat_inv_fraction(h_inv)
    c.equal('H exact propagation', h_exact, [[Fraction(v) for v in row] for row in m['H_exact']])
    c.equal('H11=(31/30, 1/30) and H12=11/20', [h_exact[0][0], h_exact[0][1], h_exact[0][2]],
            [Fraction(31, 30), Fraction(1, 30), Fraction(11, 20)])
    c.contains('labels', '0.65', '0.55', '1.0333', '0.0333', '0.667')
    c.contains('article', '0.65', '0.55', '1.0333', '0.0333', '4/3')


def ga22_tuning_apy(c, m):
    before = m['before_tuning']
    align = m['alignment']
    for k in ('diagonal_mean', 'off_diagonal_mean'):
        c.close(f'Vitezica linear alignment {k}', [align['implied_a'] + align['implied_b'] * before['G'][k]],
                [before['A22'][k]])
    c.equal('AlphaBeta sum == 1 and APY core', [m['AlphaBeta']['weight_Ga'] + m['AlphaBeta']['weight_A22'],
                                               m['APY']['core_count_range']], [1.0, [10000, 15000]])
    c.contains('labels', '1.08', '0.16', '10,000–15,000', 'BLUPF90', 'HIBLUP')
    c.contains('article', '1.08', '0.16', '10,000–15,000', 'tunedG 2', '--alpha 0.05', 'HA')


def bayesian_priors(c, m):
    shrink = m['posterior_shrinkage']
    y, tau2 = shrink['y'], shrink['tau2']
    expected = [(y * tau2 / (tau2 + row['sigma2']), tau2 * row['sigma2'] / (tau2 + row['sigma2']))
                for row in shrink['cases']]
    actual = [(row['posterior_mean'], row['posterior_variance']) for row in shrink['cases']]
    c.close('conjugate posterior shrinkage mean & var', [x for p in actual for x in p],
            [x for p in expected for x in p])
    c.close('BGLR 1.1.4 Beta(+1,+1) effective prior means',
            [m['bglr']['effective_beta_mean_at_0_05'], m['bglr']['effective_beta_mean_at_0_95']],
            [(0.05 * 10 + 1) / 12, (0.95 * 10 + 1) / 12])
    c.contains('labels', '1.00', '0.40', '0.125', '0.875', 'probIn')
    c.contains('article', '1.00', '0.40', '0.125', '0.875', 'readBinMat')


def mcmc_ld_ess(c, m):
    ld = m['ld']
    c.close('equal likelihood pairs sum to 0.50', [sum(pair) for pair in ld['equal_likelihood_allocations']], [0.5, 0.5])
    draws = ld['sparse_draws']
    p_in = [sum(row[j] != 0 for row in draws) / len(draws) for j in range(2)]
    c.close('sparse inclusion probabilities', ld['inclusion_probabilities'], p_in)
    mc = m['mcmc']
    ess_exp = mc['post_burn_in'] * (1 - mc['ar1']) / (1 + mc['ar1'])
    c.close('AR(1) theoretical ESS', [mc['theoretical_ess_per_chain']], [ess_exp])
    c.contains('labels', '0.50', '0.2, 0.3', '0.1, 0.4', 'Burn-in = 5000', 'ESS')
    c.contains('article', '0.2, 0.3', '0.1, 0.4', 'SuSiE', 'ESS')


def rkhs_gaussian(c, m):
    d = m['d']
    actual = [row['similarity'] for row in m['kernel_at_h']]
    expected = [math.exp(-d * d / (2 * row['h'] ** 2)) for row in m['kernel_at_h']]
    c.close('Gaussian RBF kernel values at h=0.1,1,10', actual, expected)
    c.contains('labels', '0.60653', '0.99501', 'Kernel Averaging')
    c.contains('article', '0.60653', '0.99501', 'Kernel Averaging')


def multitrait_gxe(c, m):
    cov = m['covariance']
    c.close('genetic vs phenotypic correlation', [cov['r_G'], cov['r_P']], [3 / math.sqrt(4 * 9), 1 / math.sqrt(10 * 13)])
    rn = m['reaction_norm']
    c.close('reaction norm crossing & stress', [rn['crossing']['e'], rn['crossing']['y'], rn['stress']['A'], rn['stress']['B']],
            [4 / 3, 22 / 3, 6.0, 7.0])
    het = m['heterosis']
    c.close('heterosis metrics', [het['midparent'], het['midparent_gain'], het['midparent_percent'], het['better_parent_gain']],
            [85.0, 7.0, 7 / 85 * 100, 2.0])
    c.contains('labels', '0.50', '0.0877', '4/3', '7.33', '8.24%')
    c.contains('article', '0.50', '0.088', '4/3', '7.33', '8.24%')


def validation_lr(c, m):
    cv = m['cross_validation']
    c.equal('CV population partition 300=240+60 & 5-fold 192/48',
            [cv['total_population'], cv['cv_pool'], cv['unphenotyped_candidates'],
             cv['per_fold_train'], cv['per_fold_test'], cv['grouped_holdout_families_per_fold']],
            [300, 240, 60, 192, 48, 4])
    sc = m['lr']['scatter']
    bias = mean(sc['partial']) - mean(sc['whole'])
    slope = covariance(sc['whole'], sc['partial']) / variance(sc['partial'])
    c.close('LR scatter bias=0 & slope=0.75', [m['lr']['scatter_bias'], m['lr']['scatter_fit_slope'], bias, slope],
            [0.0, 0.75, 0.0, 0.75])
    c.contains('labels', '0.3712', '0.5848', '0.0439', '0.2715', '2.0083', '2.3866', '192', '48')
    c.contains('article', '0.3712', '0.5848', '0.0439', '0.2715', '2.0083', '2.3866', '192', '48')


def selection_ocs(c, m):
    ocs = m['ocs']
    ebv = ocs['ebv_per_sex']
    for tag in ('knee', 'truncation'):
        pt = ocs[tag]
        shares = pt['contribution_per_sex']
        c.close(f'{tag} sum_c=0.5, coancestry, delta_g', [sum(shares), pt['coancestry'], pt['delta_g']],
                [0.5, sum(s * s for s in shares), 2 * sum(s * e for s, e in zip(shares, ebv))])
    c.close('coancestry reduction & delta_g cost', [ocs['coancestry_reduction_factor'], ocs['delta_g_cost']],
            [ocs['truncation']['coancestry'] / ocs['knee']['coancestry'],
             ocs['truncation']['delta_g'] - ocs['knee']['delta_g']])
    c.contains('labels', 'cᵀKc', '0.5')
    c.contains('article', 'solve.QP', 'stackTraits', 'covmatrix_mmes')


AUDITS = {
    '05-01-breeding-value-and-fisher-alpha': fisher_alpha,
    '05-01-heritability-repeatability-and-pe': repeatability_pe,
    '05-01-ml-vs-reml-and-identifiability': ml_vs_reml,
    '05-02-pedigree-inbreeding-vs-mendelian': pedigree_inbreeding,
    '05-02-pedigree-a-inverse-and-mme': pedigree_mme,
    '05-02-mme-reliability-pev-and-sexlimited': reliability_pev,
    '05-03-vanraden-method1-vs-method2': vanraden_methods,
    '05-03-gblup-rrblup-equivalence': gblup_rrblup_equiv,
    '05-03-grm-centering-and-bend': grm_centering_bend,
    '05-04-preselection-bias-twostep-vs-ss': preselection_bias,
    '05-04-ssgblup-h-matrix-and-a22': ssgblup_h_matrix,
    '05-04-g-a22-tuning-and-apy': ga22_tuning_apy,
    '05-05-bayesian-alphabet-priors': bayesian_priors,
    '05-05-mcmc-ld-sparsity-and-ess': mcmc_ld_ess,
    '05-05-rkhs-gaussian-kernel-and-additive': rkhs_gaussian,
    '05-06-multitrait-rg-and-gxe-norm': multitrait_gxe,
    '05-06-validation-lr-and-bias': validation_lr,
    '05-06-selection-index-and-ocs-frontier': selection_ocs,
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
    headings = {
        source: {node['c'][1][0] for node in doc if node['t'] == 'Header'}
        | anchors(prose(source.read_text(encoding='utf-8')))
        for source, doc in nodes.items()
    }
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
            fragment_valid = not fragment or (exists and (target.suffix.lower() != '.md' or fragment in headings[target]))
            position = dict(attrs[2]).get('data-pos', '')
            row = dict(
                source=str(source.relative_to(ROOT)),
                line=int(position.split(':', 1)[0]) if position else None,
                kind=kind.lower(), target=destination, resolved_path=target_name,
                fragment=fragment, exists=exists, fragment_valid=fragment_valid,
            )
            checks.append(row)
            if not exists or not fragment_valid:
                broken.append(dict(row, reason='missing target file' if not exists else 'unresolved Markdown anchor'))
            if kind == 'Image' and source in article_images and target.parent == OUT and target.match('05-*.svg'):
                article_images[source].append(target_name)

    embed_errors, embeds = [], {}
    for chapter, source in articles.items():
        expected = Counter(str((OUT / f'{name}.svg').relative_to(ROOT)) for name in AUDITS if name[3:5] == chapter)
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
        topic_05_article_image_link_count=sum(map(len, embeds.values())),
        topic_05_article_images=embeds, topic_05_article_image_errors=embed_errors,
        broken_links=broken, checks=checks,
    )


def audit_figures(articles, preview_dir):
    rows = []
    paths = sorted(OUT.glob('05-*.svg'))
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
        xml_valid_count=sum(row['xml_valid'] for row in rows),
        rendered_count=sum(row['rendered'] for row in rows),
        scientific_figures_passed=sum(
            bool(row['scientific_checks']) and not row['errors']
            and all(check['passed'] for check in row['scientific_checks'])
            for row in rows
        ),
        scientific_check_count=sum(len(row['scientific_checks']) for row in rows),
        scientific_failed_check_count=sum(not check['passed'] for row in rows for check in row['scientific_checks']),
        audit_error_count=sum(len(row['errors']) for row in rows),
        **{key: sum(len(row[key]) for row in rows) for key in ISSUES},
    )
    return dict(renderer='librsvg / Pango', summary=summary, missing_figures=sorted(expected - present),
                unexpected_figures=sorted(present - expected), checks=rows)


def main():
    articles = {path.name[:2]: path for path in sorted(TOPIC.glob('0[1-6]-*.md'))}
    with tempfile.TemporaryDirectory(prefix='gs-figure-review-') as preview:
        figures = audit_figures(articles, Path(preview))
    markdown = audit_markdown(articles)
    geometry.write_json(OUT / 'gs-figures-validation.json', figures)
    geometry.write_json(OUT / 'markdown-links-validation.json', markdown)

    summary = figures['summary']
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    print(f"Markdown: {markdown['markdown_files']} files, {markdown['internal_link_count']} internal links "
          f"({markdown['internal_image_count']} images), {markdown['broken_internal_link_count']} broken, "
          f"{markdown['topic_05_article_image_link_count']} GS article embeds.")
    failed = (
        figures['missing_figures'] or figures['unexpected_figures']
        or summary['scientific_figures_passed'] != summary['expected_svg_count']
        or summary['rendered_count'] != summary['expected_svg_count']
        or any(summary[key] for key in ISSUES)
        or markdown['broken_links'] or markdown['topic_05_article_image_errors']
        or markdown['topic_05_article_image_link_count'] != summary['expected_svg_count']
    )
    if failed:
        print('FAIL: see gs-figures-validation.json and markdown-links-validation.json.')
        return 1
    print('PASS: all Topic 05 SVG checks and Wiki Markdown link checks passed.')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
