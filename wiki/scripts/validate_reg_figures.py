#!/usr/bin/env python3
"""Validate Topic 07 (Regulatory Networks, Splicing & Causal Inference) SVGs and all Wiki Markdown links.

Run with /usr/bin/python3 (PyGObject, librsvg/Pango, cairo) and pandoc.
Both JSON reports are written before returning a failing status for audit issues.
"""
from collections import Counter
from fractions import Fraction
from functools import reduce
import json
import math
from operator import mul
from pathlib import Path
import re
import subprocess
import tempfile
from urllib.parse import unquote, urlsplit
import xml.etree.ElementTree as ET

from gi.repository import GLib

from plot_popgen_figures import ROOT
from sequencing_markdown_links import anchors, prose
import validate_popgen_figures as geometry

TOPIC = ROOT / '07-转录调控网络剪接与因果推断'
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
            if isinstance(v, (list, tuple)):
                return [clean(x) for x in v]
            if isinstance(v, dict):
                return {k: clean(val) for k, val in v.items()}
            return v

        self.results.append(dict(check=name, passed=bool(passed), **{k: clean(val) for k, val in details.items()}))

    def equal(self, name, actual, expected):
        self.check(name, actual == expected, actual=actual, expected=expected)

    def close(self, name, actual, expected, rel_tol=1e-9, abs_tol=1e-12):
        passed = len(actual) == len(expected) and all(
            math.isclose(a, b, rel_tol=rel_tol, abs_tol=abs_tol) for a, b in zip(actual, expected)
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


def wgcna_signed_unsigned(c, m):
    adj = m['adjacency']
    beta = adj['beta']
    anchors_list = adj['anchors']
    expected = [
        [abs(row['r']) ** beta, ((1 + row['r']) / 2) ** beta]
        for row in anchors_list
    ]
    actual = [[row['unsigned'], row['signed']] for row in anchors_list]
    c.close('WGCNA beta=6 signed vs unsigned anchors at r=-0.9 and +0.9',
            [x for pair in actual for x in pair], [x for pair in expected for x in pair])
    c.equal('Soft-threshold first power meeting 0.85',
            [m['soft_threshold']['r2_threshold'], m['soft_threshold']['first_power_meeting_threshold']], [0.85, 14])
    c.contains('labels', 'unsigned', 'signed', '0.5314', '0.7351', '0.85')
    c.contains('article', '0.5314', '0.7351', '1.56', 'signed', 'pickSoftThreshold')


def wgcna_tom_hub(c, m):
    t = m['tom']
    n = len(t['nodes'])
    mat = [[0.0] * n for _ in range(n)]
    for e in t['edges']:
        mat[e['i'] - 1][e['j'] - 1] = e['weight']
        mat[e['j'] - 1][e['i'] - 1] = e['weight']
    k = [sum(row) for row in mat]
    l12 = sum(mat[0][u] * mat[u][1] for u in range(n) if u not in (0, 1))
    num = l12 + mat[0][1]
    den = min(k[0], k[1]) + 1.0 - mat[0][1]
    tom12 = num / den
    c.close('4-node TOM_12=0.7409, k=[1.55,1.45,1.35,0.15], l12=0.4225',
            [*t['k'], t['l12'], t['numerator'], t['denominator'], t['tom12']],
            [*k, l12, num, den, tom12])
    c.equal('Hub quadrant thresholds |kME|>0.8 and |GS|>0.5',
            [m['hub']['kME_threshold'], m['hub']['GS_threshold']], [0.8, 0.5])
    c.contains('labels', '0.7409', '0.4225', '1.55', '1.45', 'Hub')
    c.contains('article', '0.7409', '0.4225', '1.55', '1.45', 'dynamicTreeCut')


def wgcna_sample_size(c, m):
    ss = m['sample_size']
    r = ss['absolute_r_cutoff']
    expected_p = [2 * sum(
        (1 - r * r) ** ((n - 2) / 2 - 1) if n == 6 else 0 for _ in [0]
    ) for n in ss['N']]
    # Exact two-sided null tail P(|r| > 0.8) for Pearson r under bivariate normal rho=0:
    # P = I_{1-r^2}((N-2)/2, 1/2) via incomplete beta integral; for even N we compute exact closed/series beta:
    p_exact = []
    x = 1.0 - r * r
    for n in ss['N']:
        a = (n - 2) / 2.0
        # I_x(a, 0.5) exact via finite recurrence from I_x(1, 0.5) = 1 - sqrt(1-x) = 1 - r:
        val = 1.0 - math.sqrt(1.0 - x)  # a = 1
        cur_a = 1.0
        while cur_a < a - 0.1:
            # I_x(a+1, b) = I_x(a, b) - x^a (1-x)^b / (a B(a,b))
            log_term = cur_a * math.log(x) + 0.5 * math.log(1.0 - x) - math.log(cur_a) - (
                math.lgamma(cur_a) + math.lgamma(0.5) - math.lgamma(cur_a + 0.5)
            )
            val -= math.exp(log_term)
            cur_a += 1.0
        p_exact.append(val)
    c.close('Null Pearson |r|>0.8 tail probabilities for N=[6,20,50]',
            ss['tail_probability'], p_exact, rel_tol=1e-7)
    c.equal('Z_summary thresholds <2, 2-10, >10 & confounding A-B indirect',
            [m['preservation']['lower_break'], m['preservation']['upper_break'], m['confounding']['direct_a_to_b']],
            [2, 10, False])
    c.contains('labels', 'Z_summary', 'medianRank')
    c.contains('article', 'modulePreservation', 'medianRank', '15')


def splicing_psi_norm(c, m):
    psi = m['psi']
    i_rate = psi['I'] / psi['l_I']
    s_rate = psi['S'] / psi['l_S']
    norm = i_rate / (i_rate + s_rate)
    naive = psi['I'] / (psi['I'] + psi['S'])
    c.close('rMATS effective-length PSI=0.500 vs naive=0.667',
            [psi['I_over_l_I'], psi['S_over_l_S'], psi['normalized'], psi['naive'], psi['naive_minus_normalized']],
            [i_rate, s_rate, norm, naive, naive - norm])
    c.equal('All 5 splicing types present', sorted(m['splicing']['events']), ['A3SS', 'A5SS', 'MXE', 'RI', 'SE'])
    c.contains('labels', '0.500', '0.667', 'SE', 'MXE', 'RI')
    c.contains('article', '0.500', '0.667', 'IncFormLen', 'SkipFormLen')


def splicing_tools_cmp(c, m):
    cols = m['columns']
    c.equal('3 splicing paradigms with MAJIQ GFF3 reference extension',
            [len(cols), cols[0]['tools'], cols[1]['majiq_build_reference'], cols[2]['models']['DEXSeq'][:17]],
            [3, 'rMATS-turbo', 'GFF3', 'negative binomial'])
    c.contains('labels', 'rMATS-turbo', 'MAJIQ', 'LeafCutter', 'DEXSeq', 'GFF3')
    c.contains('article', 'rMATS-turbo', 'MAJIQ', 'LeafCutter', 'DEXSeq', 'IsoformSwitchAnalyzeR')


def ase_wasp_betabinomial(c, m):
    od = m['overdispersion']
    n, ref, p0 = od['N'], od['ref'], od['p0']
    rho = od['beta_binomial']['rho']
    se_bin = math.sqrt(p0 * (1 - p0) / n)
    z_bin = (ref / n - p0) / se_bin
    infl = 1 + (n - 1) * rho
    se_bb = math.sqrt(p0 * (1 - p0) / n * infl)
    z_bb = (ref / n - p0) / se_bb

    p_bin_exact = float(Fraction(2 * sum(math.comb(n, k) for k in range(0, 41)), 2 ** n))
    def rising(v, steps):
        return reduce(mul, (v + k for k in range(steps)), 1)
    shape = Fraction(19, 2)  # (1/rho - 1)/2 = 9.5
    p_bb_exact = float(2 * sum(
        math.comb(n, k) * rising(shape, k) * rising(shape, n - k) / rising(2 * shape, n)
        for k in range(0, 41)
    ))
    c.close('ASE N=100, Ref=60 Binomial vs Beta-Binomial rho=0.05 (SE, Z, exact two-sided P)',
            [od['binomial']['SE'], od['binomial']['Z'], od['binomial']['p_exact_two_sided'],
             od['beta_binomial']['variance_inflation'], od['beta_binomial']['SE'],
             od['beta_binomial']['Z'], od['beta_binomial']['p_exact_two_sided']],
            [se_bin, z_bin, p_bin_exact, infl, se_bb, z_bb, p_bb_exact])
    c.equal('WASP pass tag vW:i:1', m['wasp']['pass_tag'], 'vW:i:1')
    c.contains('labels', 'vW:i:1', '0.1220', '0.05689', '0.45024')
    c.contains('article', 'vW:i:1', '0.1220', '0.8199', '0.0569', '0.4502')


def pwm_ic_logodds(c, m):
    ic_calc = [2.0 + sum(p * math.log2(p) for p in row if p > 0) for row in m['ppm_by_position']]
    c.close('PWM information content [2.0, 1.0, 0.0] bits & log-odds',
            [*m['information_content_bits'], *[row['log2_odds'] for row in m['pwm']['comparisons']]],
            [*ic_calc, math.log2(0.8 / 0.2), math.log2(0.8 / 0.35)])
    c.equal('Zero pseudocount explicit', m['pseudocount'], 0)
    c.contains('labels', '2.00', '1.00', '0.00', '1.19')
    c.contains('article', '2.00', '1.00', '0.00', '+1.19', 'D_{\\mathrm{KL}}')


def motif_gc_trap(c, m):
    c.equal('GC 64% vs 41%, ±200bp 400bp window, HOMER -bg & MEME SEA --order 1',
            [m['target']['mean_gc_pct'], m['naive_background']['mean_gc_pct'], m['width_bp'],
             m['control_paths']['HOMER']['option'], m['control_paths']['MEME_SEA']['option']],
            [64, 41, 400, '-bg', '--order 1'])
    c.contains('labels', '64%', '41%', '-bg', '--order 1')
    c.contains('article', '64%', '41%', '-bg', '--order 1', 'narrowPeak')


def atac_tobias_footprint(c, m):
    diff = [r - b for r, b in zip(m['raw_signal'], m['expected_tn5_bias'])]
    c.close('TOBIAS raw_signal - expected_tn5_bias == corrected_signal', m['corrected_signal'], diff)
    c.equal('TOBIAS 3 steps & chromVAR peak-set scope',
            [m['tobias']['steps'], m['chromvar']['background_match']],
            [['ATACorrect', 'ScoreBigwig', 'BINDetect'], ['GC', 'mean accessibility']])
    c.contains('labels', 'ATACorrect', 'ScoreBigwig', 'BINDetect', 'chromVAR')
    c.contains('article', 'ATACorrect', 'ScoreBigwig', 'BINDetect', 'chromVAR', 'FootprintScores')


def small_rna_mirgenedb(c, m):
    sums = [sum(prof['read_percent']) for prof in m['profiles']]
    c.close('All 3 small RNA profiles sum to 100%', sums, [100.0, 100.0, 100.0])
    c.equal('Animal 21-23nt, Plant 24nt, length QC before filtering, 4N, MirGeneDB 2nt overhang',
            [m['animal_mirna_peak_nt'], m['plant_sirna_peak_nt'], m['length_qc_stage'],
             m['adapter']['random_edge_bases'], m['annotation']['overhang_nt'], m['annotation']['curated_database']],
            [[21, 23], 24, 'after adapter trimming, before length filtering', 4, 2, 'MirGeneDB'])
    c.contains('labels', '21–23 nt', '24 nt', '4N', 'MirGeneDB')
    c.contains('article', '21–23 nt', '24 nt', '4N', 'MirGeneDB', 'quantifier.pl')


def mirna_seed_pare(c, m):
    ranks = [row['site_class'] for row in m['ordinal_rank_high_to_low']]
    tp = m['t_plot']
    peak_coord = tp['interbase_coordinates'][tp['cleavage_reads'].index(max(tp['cleavage_reads']))]
    c.equal('Seed hierarchy & PARE cleavage between nt 10 and 11',
            [ranks, tp['cut_between_paired_positions'], peak_coord, len(m['evidence_types'])],
            [['8mer', '7mer-m8', '7mer-A1', '6mer'], [10, 11], 10.5, 3])
    c.contains('labels', '8mer', '7mer-m8', '7mer-A1', '6mer', 'PARE-seq')
    c.contains('article', '8mer', '7mer-m8', '7mer-A1', '6mer', 'PARE-seq', '10|11')


def cerna_stoichiometry(c, m):
    le = m['liver_example']
    lnc = le['lncRNA']
    frac = (lnc['increased_copies'] - lnc['initial_copies']) * lnc['sites_per_copy'] / le['existing_target_pool_sites']
    c.close('ceRNA 30 / 10000 = 0.003 (0.3%)',
            [lnc['added_fraction_of_pool'], lnc['added_percent_of_pool']], [frac, 100 * frac])
    c.equal('CDR1as 70+ sites & 4 evidence gates',
            [m['CDR1as']['sites_per_molecule_lower_bound'], len(m['evidence_gates'])], [70, 4])
    c.contains('labels', '0.3%', 'CDR1as', '70 个以上', 'Ago2 CLIP')
    c.contains('article', '0.3%', 'CDR1as', '1.2', '10⁵', 'Denzler')


def grn_scenic_pipeline(c, m):
    s = m['stages']
    c.equal('3 stages GRNBoost2 -> cisTarget (NES>3.0, 500up/100down) -> AUCell',
            [[x['method'] for x in s], s[1]['NES']['threshold'], s[1]['promoter_example_bp']],
            [['GRNBoost2', 'cisTarget', 'AUCell'], 3.0, {'upstream': 500, 'downstream': 100}])
    c.contains('labels', 'GRNBoost2', 'cisTarget', 'AUCell', 'NES > 3.0', 'leading-edge')
    c.contains('article', 'GRNBoost2', 'cisTarget', 'AUCell', '500 bp up / 100 bp down', 'Feather v2')


def scenic_plus_erel(c, m):
    sp = m['SCENIC_plus']
    c.equal('SCENIC+ eRegulon triplet & independent CellOracle simulation',
            [sp['eRegulon'], sp['schematic_loop_distance_kb'], m['independent_simulation']['method']],
            [['TF', 'Region', 'Gene'], [50, 500], 'CellOracle'])
    c.contains('labels', 'SCENIC+', 'eRegulon', 'CellOracle', '50–500 kb')
    c.contains('article', 'SCENIC+', 'eRegulon', 'CellOracle', '50–500 kb')


def aucell_sparse_auprc(c, m):
    a = m['aucell']
    ranks = a['hit_ranks']
    cum_exp = [sum(1 for r in ranks if r <= k) for k in range(1, a['m'] + 1)]
    area_end = sum(cum_exp)
    max_att = sum(min(k, a['n']) for k in range(1, a['m'] + 1))
    sw = a['software']
    area_py = sum(cum_exp[:-1])  # zero-based cutoff 4 -> first 4 ranks
    max_r = sum(min(k, a['n']) for k in range(1, a['m']))
    c.close('AUCell teaching 11/15, 11/12 vs pySCENIC 8/15 & R AUCell 8/9',
            [a['endpoint_inclusive_example']['area'], a['endpoint_inclusive_example']['rectangle_normalized_score'],
             a['endpoint_inclusive_example']['attainable_normalized_score'],
             sw['area'], sw['python_auc'], sw['r_AUCell']['auc']],
            [area_end, area_end / (a['m'] * a['n']), area_end / max_att,
             area_py, area_py / (a['m'] * a['n']), area_py / max_r])
    c.equal('GRN 500x5000=2.5M edges & AUROC chance 0.5',
            [a['cumulative_hits'], m['grn']['candidate_edges'], m['grn']['AUROC']['chance']],
            [cum_exp, 2500000, 0.5])
    c.contains('labels', '11/15 = 0.7333', '8/15 = 0.5333', '8/9 = 0.8889', 'AUPRC', '0.50')
    c.contains('article', '11/15 = 0.7333', '8/15 = 0.5333', '8/9 = 0.8889', 'Early Precision Ratio')


def mr_assumptions_dag(c, m):
    assump = m['assumptions']
    c.equal('MR IV1 F>10, IV2 Z⊥U, IV3 no Z->Y horizontal pleiotropy',
            [assump['IV1']['F']['threshold'], assump['IV2']['independent'], assump['IV3']['excluded_horizontal_pleiotropy']],
            [10, ['Z', 'U'], ['Z', 'Y']])
    c.contains('labels', 'IV1', 'IV2', 'IV3', 'F > 10', 'SMR', 'coloc')
    c.contains('article', 'IV1', 'IV2', 'IV3', 'SMR + HEIDI', 'Within-family')


def mr_wald_ivw_egger(c, m):
    ca, cb = m['case_a'], m['case_b']
    sey = m['outcome_SE']
    wa = [(x / sey) ** 2 for x, _ in ca['points']]
    ra = [y / x for x, y in ca['points']]
    ivw_a = sum(w * r for w, r in zip(wa, ra)) / sum(wa)
    se_fe_a = math.sqrt(1.0 / sum(wa))
    q_a = sum(w * (r - ivw_a) ** 2 for w, r in zip(wa, ra))
    se_mre_a = se_fe_a * math.sqrt(max(1.0, q_a / (len(wa) - 1)))
    se_clean = math.sqrt(1.0 / sum(wa[:3]))

    wb = [(x / sey) ** 2 for x, _ in cb['points']]
    rb = [y / x for x, y in cb['points']]
    ivw_b = sum(w * r for w, r in zip(wb, rb)) / sum(wb)
    bx_b = [x for x, _ in cb['points']]
    by_b = [y for _, y in cb['points']]
    mx, my = sum(bx_b) / len(bx_b), sum(by_b) / len(by_b)
    slope_b = sum((x - mx) * (y - my) for x, y in zip(bx_b, by_b)) / sum((x - mx) ** 2 for x in bx_b)
    inter_b = my - slope_b * mx

    c.close('MR Case A (IVW=7/12, SE_FE, Q=24.1667, IVW-MRE SE=0.2591) & Case B (IVW=47/58, Egger=0.50+0.10)',
            [ca['ivw'], ca['first_order_fixed_ivw_SE'], ca['clean_first_order_fixed_ivw_SE'],
             ca['cochran_Q'], ca['multiplicative_random_effects_ivw_SE'], ca['weighted_median'],
             cb['ivw'], cb['ivw_relative_bias'], cb['egger_slope'], cb['egger_intercept']],
            [ivw_a, se_fe_a, se_clean, q_a, se_mre_a, 0.50,
             ivw_b, (ivw_b - 0.50) / 0.50, slope_b, inter_b])
    c.equal('Point-estimate illustrations un-significance-tested & Weighted Median >50%',
            [m['significance_tested'], ca['weighted_median_valid_weight_requirement']],
            [False, '> 50%'])
    c.contains('labels', '0.5833', '0.5000', '0.8103', '0.2591', '+0.10')
    c.contains('article', '0.5833', '0.0913', '0.2591', '0.8103', '62.07%')


def mr_harmonisation_steiger(c, m):
    s0, s1, s2, s3 = m['stages']
    c.equal('Harmonisation action=2, (0.42,0.58), EAF 0.48->0.52, Steiger pre-filter & MVMR',
            [s0['LD_r2_upper'], s0['F_diagnostic_reference'], s1['action'], s1['ambiguous_eaf_interval'],
             s1['example']['EAF'], s1['example']['flipped_EAF'], s2['retain_direction'],
             s2['aggregate_test_stage'], s3['exposures']],
            [0.001, 10, 2, [0.42, 0.58], 0.48, 0.52, 'R2_exp > R2_out',
             'before Steiger filtering', ['LDL', 'HDL', 'TG']])
    c.contains('labels', '0.001', '0.48', '0.52', 'R²_exp > R²_out', 'MVMR')
    c.contains('article', 'harmonise_data', 'directionality_test', 'ncase', 'liability', 'mv_multiple')


AUDITS = {
    '07-01-wgcna-signed-vs-unsigned-beta': wgcna_signed_unsigned,
    '07-01-tom-clustering-and-hub-genes': wgcna_tom_hub,
    '07-01-wgcna-sample-size-and-correlation-trap': wgcna_sample_size,
    '07-02-splicing-types-and-psi-normalization': splicing_psi_norm,
    '07-02-rmats-majiq-and-dexseq-comparison': splicing_tools_cmp,
    '07-02-ase-ref-bias-wasp-and-betabinomial': ase_wasp_betabinomial,
    '07-03-pwm-information-content-and-logodds': pwm_ic_logodds,
    '07-03-motif-gc-matched-background-trap': motif_gc_trap,
    '07-03-atac-tn5-bias-and-tobias-footprint': atac_tobias_footprint,
    '07-04-small-rna-pipeline-and-mirgenedb': small_rna_mirgenedb,
    '07-04-mirna-biogenesis-and-seed-hierarchy': mirna_seed_pare,
    '07-04-cerna-stoichiometry-trap-vs-clip': cerna_stoichiometry,
    '07-05-grnboost2-cistarget-scenic-pipeline': grn_scenic_pipeline,
    '07-05-scenic-plus-enhancer-driven-grn': scenic_plus_erel,
    '07-05-aucell-sparsity-and-auprc-eval': aucell_sparse_auprc,
    '07-06-mr-three-assumptions-and-dag': mr_assumptions_dag,
    '07-06-wald-ivw-egger-and-weighted-median': mr_wald_ivw_egger,
    '07-06-mr-harmonization-steiger-and-mvmr': mr_harmonisation_steiger,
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
            if kind == 'Image' and source in article_images and target.parent == OUT and target.match('07-*.svg'):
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
        topic_07_article_image_link_count=sum(map(len, embeds.values())),
        topic_07_article_images=embeds, topic_07_article_image_errors=embed_errors,
        broken_links=broken, checks=checks,
    )


def audit_figures(articles, preview_dir):
    rows = []
    paths = sorted(OUT.glob('07-*.svg'))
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
    with tempfile.TemporaryDirectory(prefix='reg-figure-review-') as preview:
        figures = audit_figures(articles, Path(preview))
    markdown = audit_markdown(articles)
    geometry.write_json(OUT / 'reg-figures-validation.json', figures)
    geometry.write_json(OUT / 'markdown-links-validation.json', markdown)

    summary = figures['summary']
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    print(f"Markdown: {markdown['markdown_files']} files, {markdown['internal_link_count']} internal links "
          f"({markdown['internal_image_count']} images), {markdown['broken_internal_link_count']} broken, "
          f"{markdown['topic_07_article_image_link_count']} Topic 07 article embeds.")
    failed = (
        figures['missing_figures'] or figures['unexpected_figures']
        or summary['scientific_figures_passed'] != summary['expected_svg_count']
        or summary['rendered_count'] != summary['expected_svg_count']
        or any(summary[key] for key in ISSUES)
        or markdown['broken_links'] or markdown['topic_07_article_image_errors']
        or markdown['topic_07_article_image_link_count'] != summary['expected_svg_count']
    )
    if failed:
        print('FAIL: see reg-figures-validation.json and markdown-links-validation.json.')
        return 1
    print('PASS: all Topic 07 SVG checks and Wiki Markdown link checks passed.')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
