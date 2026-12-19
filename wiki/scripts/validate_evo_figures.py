#!/usr/bin/env python3
"""Validate Topic 06 (Alignment, Assembly & Molecular Evolution) SVGs and all Wiki Markdown links.

Run with /usr/bin/python3 (PyGObject, librsvg/Pango, cairo) and pandoc.
Both JSON reports are written before returning a failing status for audit issues.
"""
from collections import Counter
from fractions import Fraction
import json
import math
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

TOPIC = ROOT / '06-序列比对组装与分子演化'
OUT = TOPIC / 'assets'
ISSUES = ('text_collisions', 'text_graphic_collisions', 'outside_canvas', 'graphics_outside_canvas')

STANDARD_CODE = dict(
    zip(
        [a + b + c for a in 'TCAG' for b in 'TCAG' for c in 'TCAG'],
        'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG',
    )
)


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


def nw_sw_dp_alignment(c, m):
    match, mismatch, gap = m['scoring']['match'], m['scoring']['mismatch'], m['scoring']['gap']
    s1, s2 = m['NW']['sequences']
    nw = [[0] * (len(s2) + 1) for _ in range(len(s1) + 1)]
    for i in range(1, len(s1) + 1):
        nw[i][0] = i * gap
    for j in range(1, len(s2) + 1):
        nw[0][j] = j * gap
    for i, a in enumerate(s1, 1):
        for j, b in enumerate(s2, 1):
            nw[i][j] = max(
                nw[i - 1][j - 1] + (match if a == b else mismatch),
                nw[i - 1][j] + gap,
                nw[i][j - 1] + gap,
            )
    c.equal('NW(ACGT,AGCT) matrix and bottom-right score +2', [m['NW']['matrix'], m['NW']['score']], [nw, nw[-1][-1]])

    t1, t2 = m['SW']['sequences']
    sw = [[0] * (len(t2) + 1) for _ in range(len(t1) + 1)]
    for i, a in enumerate(t1, 1):
        for j, b in enumerate(t2, 1):
            sw[i][j] = max(
                0,
                sw[i - 1][j - 1] + (match if a == b else mismatch),
                sw[i - 1][j] + gap,
                sw[i][j - 1] + gap,
            )
    peak = max(val for row in sw for val in row)
    c.equal('SW(GATC,AT) matrix and peak +4 at (3,2)', [m['SW']['matrix'], m['SW']['score'], sw[3][2]], [sw, peak, 4])

    gp = m['gap_penalty']
    k_vals = gp['k']
    lin_exp = [gp['linear_per_base'] * k for k in k_vals]
    aff_exp = [gp['g_open'] + gp['g_extend'] * k for k in k_vals]
    c.equal('Affine vs linear gap curve', [gp['linear'], gp['affine'], gp['continuous_affine'], gp['fragmented_affine']],
            [lin_exp, aff_exp, 20, 110])
    c.contains('labels', 'ACGT', 'AGCT', 'GATC', 'AT', '110', '20')
    c.contains('article', 'ACGT', 'AGCT', 'GATC', 'AT', '(3,2)')


def blast_evalue_blosum(c, m):
    ev = m['evalue']
    c.equal('E-value 100x DB scaling preserves bit-score', [ev['n_relative'], ev['E'], ev['bit_score_change']],
            [[1, 100], [1e-10, 1e-8], 0])
    c.equal('BLOSUM vs PAM direction', [m['substitution_matrices']['BLOSUM']['distant'],
                                        m['substitution_matrices']['PAM']['distant']], ['lower', 'higher'])
    c.equal('DIAMOND/MMseqs2 speed benchmarks', [m['search_tools']['DIAMOND']['speed_range'],
                                                 m['search_tools']['MMseqs2']['speed_range']], [[100, 2000], [1000, 10000]])
    c.contains('labels', 'BLOSUM', '45（远）← 62 → 80（近）', 'PAM', '250（远）')
    c.contains('article', '1e-10', '1e-8', 'BLOSUM62', 'PAM250', 'HMMER3')


def ortholog_paralog_msa(c, m):
    dup = m['duplication']
    c.equal('Hidden paralogy RBH trap', [dup['RBH'], dup['relationship'], dup['reconciliation']],
            [['Alpha1', 'Beta2'], 'out-paralog', 'OrthoFinder'])
    msa = m['msa']
    c.equal('Codon alignment recovers unaligned CDS',
            [[row.replace('-', '') for row in msa['direct']],
             [row.replace('-', '') for row in msa['codon_alignment']],
             msa['protein_alignment']],
            [msa['cds'], msa['cds'], ['M-AKF', 'MGAKF']])
    c.contains('labels', 'Alpha1', 'Beta2', 'OrthoFinder', 'PAL2NAL')
    c.contains('article', 'Hidden Paralogy', 'OrthoFinder', 'MAFFT', 'PAL2NAL')


def bwt_fm_index(c, m):
    text = m['text']
    rots = sorted(text[i:] + text[:i] for i in range(len(text)))
    sa = [len(text) - r.index('$') - 1 for r in rots]
    f_col = ''.join(r[0] for r in rots)
    l_col = ''.join(r[-1] for r in rots)
    c_tbl = {ch: f_col.index(ch) for ch in sorted(set(f_col))}

    def occ(ch, idx):
        return l_col[:idx].count(ch)

    l_idx, r_idx = c_tbl['a'], c_tbl['a'] + f_col.count('a') - 1
    intervals = [[l_idx, r_idx]]
    for ch in 'na':
        l_idx = c_tbl[ch] + occ(ch, l_idx)
        r_idx = c_tbl[ch] + occ(ch, r_idx + 1) - 1
        intervals.append([l_idx, r_idx])
    positions = sorted(sa[i] for i in range(intervals[-1][0], intervals[-1][1] + 1))

    c.equal('BWT banana$ F, L, SA, C', [m['rotations'], m['F'], m['L'], m['suffix_array'], m['C']],
            [rots, f_col, l_col, sa, c_tbl])
    c.equal('FM-index 3-step backward search for ana', [m['intervals'], m['matching_positions']],
            [intervals, positions])
    c.contains('labels', 'banana$', '$aaabnn', 'annb$aa', '[1, 3]', '[5, 6]', '[2, 3]')
    c.contains('article', 'banana$', 'annb$aa', '[1, 3]', '[5, 6]', '[2, 3]')


def dbg_olc_phasing(c, m):
    c.equal('DBG k values & hifiasm Hi-C flags',
            [[row['k'] for row in m['graphs']['DBG']], m['phasing']['hic_input_options'], m['phasing']['outputs']],
            [[21, 81], ['--h1', '--h2'], ['hap1', 'hap2']])
    c.contains('labels', 'hifiasm', '--h1', '--h2', 'hap1', 'hap2')
    c.contains('article', 'de Bruijn', 'String Graph', 'hifiasm', '--h1/--h2', 'purge_dups')


def n50_busco_merqury(c, m):
    orig, mis = m['original'], m['misjoin']
    c.equal('N50/L50 original 30/2 vs chimeric 70/1',
            [orig['N50'], orig['L50'], mis['N50'], mis['L50'], sum(orig['lengths']), sum(mis['lengths'])],
            [30, 2, 70, 1, 100, 100])
    pts = m['Merqury']['points']
    c.close('Merqury QV=40,50,60 -> 1e-4,1e-5,1e-6',
            [p['P_err'] for p in pts], [10 ** (-p['QV'] / 10) for p in pts])
    curves = m['Merqury']['spectrum']['copy_curves']
    c.equal('Merqury 0-copy Read-only Missing curve', [x['assembly_copies'] for x in curves], [0, 1, 2])
    c.contains('labels', 'N50', '30', '70', 'QV 40', 'QV 50', 'QV 60')
    c.contains('article', '40, 30, 20, 10', 'N50 = 30 Mb', 'L50 = 2', 'Merqury', 'QV 60')


def softmask_vs_hardmask(c, m):
    unmasked, hard, soft = m['masking']
    c.equal('Hard vs soft repeat sequences and exon 2 truncation',
            [hard['repeat_bases'], soft['repeat_bases'], soft['predicted_exons'],
             hard['predicted_exons'][1][0] > m['reference_exons'][1][0]],
            [['NNNN', 'NNNN'], [s.lower() for s in unmasked['repeat_bases']], m['reference_exons'], True])
    c.equal('Softmask flag and RepeatModeler2/EDTA outputs',
            [m['softmask_flag'], m['repeat_library']['outputs']['RepeatModeler2'], m['repeat_library']['outputs']['EDTA']],
            ['-xsmall', '<db>-families.fa', '*.EDTA.TElib.fa'])
    c.contains('labels', '-xsmall', 'NNNN')
    c.contains('article', '-xsmall', '<database>-families.fa', '*.EDTA.TElib.fa')


def braker3_fusion(c, m):
    c.equal('BRAKER3 3 evidence streams & TSEBRA/miniprot',
            [len(m['evidence']), m['evidence'][1]['boundary_review_tool'], m['evidence'][2]['tool_for_model_selection'],
             m['fusion']['unstranded_gene_count'], m['fusion']['corrected_gene_count']],
            [3, 'miniprot', 'TSEBRA', 1, 2])
    c.contains('labels', 'BRAKER3', 'GeneMark-ETP', 'AUGUSTUS', 'TSEBRA', 'miniprot')
    c.contains('article', 'BRAKER3', 'GeneMark-ETP', 'AUGUSTUS', 'TSEBRA', 'miniprot')


def annotation_qc_busco_aed(c, m):
    b, aed = m['busco'], m['aed']
    c.equal('BUSCO genome 97% vs longest-protein 82% (15 pp)',
            [b['genome_complete_percent'] - b['longest_protein_complete_percent'], b['complete_drop_pp'],
             b['all_isoforms_duplicated_percent'], aed['health_cutoff'], aed['polluted_mass_at_1_percent']],
            [15, 15, 35, 0.5, 38])
    c.contains('labels', '97%', '82%', '35%', '0.5')
    c.contains('article', '97%', '82%', '15', 'AED <= 0.5', '30%')


def synteny_dotplot(c, m):
    dp = m['dotplots']
    inv = dp['inversion']['inverted']
    tr = dp['translocation']
    c.equal('Inversion negative slope & reciprocal translocation unique anchors',
            [all(a[0] < b[0] and a[1] > b[1] for a, b in zip(inv, inv[1:])),
             Counter(p[0] for p in tr['retained'] + tr['moved']) == Counter(p[1] for p in tr['retained'] + tr['moved']),
             dp['wgd']['depth']],
            [True, True, [1, 2]])
    c.contains('labels', '1:2', 'AnchorWave', 'MCScanX')
    c.contains('article', '1:2', 'AnchorWave', 'MCScanX', 'JCVI')


def ks_wgd_saturation(c, m):
    c.close('Ks=0.60, r=1e-8 -> 30.0 Mya & JC69 curve',
            [m['ks_peak'] / (2 * m['substitution_rate_per_site_per_year']) / 1e6]
            + [d for _, d in m['jc']['points_unrounded']],
            [m['age_mya']] + [-0.75 * math.log(1 - 4 * p / 3) for p, _ in m['jc']['points_unrounded']])
    c.equal('JC69 boundary distinct from codon cap & round values',
            [m['jc']['p_asymptote'], m['jc_boundary_is_codon_model_ks_cap'],
             [[p, round(d, 4)] for p, d in m['jc']['points']]],
            [0.75, False, [[0.1, 0.1073], [0.3, 0.3831], [0.5, 0.8240], [0.7, 2.0310]]])
    c.contains('labels', '0.60', '30.0', '0.75', '2.0310')
    c.contains('article', '0.60', '30.0', '0.1073', '0.3831', '0.8240', '2.0310')


def gene_dup_ohnolog_tandem(c, m):
    c.equal('Ohnolog 2 blocks, Tandem 1 locus, 4 outcomes, 4->1 collapse',
            [m['ohnolog']['collinear_blocks'], m['tandem']['locus_count'], len(m['outcomes']),
             m['short_read_collapse']['example_true_copies'], m['short_read_collapse']['example_assembled_copies']],
            [2, 1, 4, 4, 1])
    c.contains('labels', 'Ohnolog', 'Tandem', 'NLR', 'P450')
    c.contains('article', 'Ohnolog', 'Tandem', 'duplicate_gene_classifier', 'NLR')


def upgma_nj_lba(c, m):
    clades = re.findall(r'\(([A-Z]):([\d.]+),([A-Z]):([\d.]+)\):([\d.]+)', m['true_newick'])
    tips = {
        tip: (grp, float(length), float(inner))
        for grp, (a, la, b, lb, inner) in enumerate(clades)
        for tip, length in ((a, la), (b, lb))
    }
    taxa = m['taxa']
    dmat = [
        [0.0 if a == b else tips[a][1] + tips[b][1] + (tips[a][2] + tips[b][2] if tips[a][0] != tips[b][0] else 0.0)
         for b in taxa]
        for a in taxa
    ]
    rsums = [sum(row) for row in dmat]
    c.equal('Single consistent Newick ((A:4,B:1):0.5,(C:1,D:4):0.5), dmat, row sums, and NJ Q matrix',
            [m['distance_matrix'], m['row_sums'], m['q_pairs']],
            [dmat, rsums, {'AB': 2 * dmat[0][1] - rsums[0] - rsums[1],
                           'CD': 2 * dmat[2][3] - rsums[2] - rsums[3],
                           'BC': 2 * dmat[1][2] - rsums[1] - rsums[2]}])
    c.equal('UPGMA merges BC=3 wrongly vs NJ Q=-24<-22',
            [m['upgma']['first_merge'], m['upgma']['minimum_distance'], m['q_pairs']],
            ['BC', 3.0, {'AB': -24.0, 'CD': -24.0, 'BC': -22.0}])
    c.contains('labels', 'UPGMA', 'Neighbor-Joining', '−24', '−22', '长枝吸引')
    c.contains('article', '0.5', 'd(B,C)=3', '-24', '-22', 'LBA')


def ml_models_ufboot_dating(c, m):
    sp = m['support_percent']
    c.equal('Model hierarchy & UFBoot>=95 / SH-aLRT>=80 empirical thresholds',
            [m['nucleotide_model_order'], sp['UFBoot_reference_gte'], sp['SH_aLRT_reference_gte'],
             sp['reference_type'], [d['usedata'] for d in m['dating']['distributions']]],
            [['JC69', 'K80', 'HKY85', 'GTR'], 95, 80, 'empirical', [0, 1]])
    c.contains('labels', 'JC69', 'GTR', 'UFBoot', '95%', 'SH-aLRT', '80%', 'usedata = 0', 'usedata = 1')
    c.contains('article', 'JC69', 'GTR', 'UFBoot >= 95%', 'SH-aLRT >= 80%', 'usedata = 0')


def ils_concat_astral(c, m):
    three = m['three_taxa']
    t = three['coalescent_length']
    disc = math.exp(-t) / 3
    c.close('3-taxon MSC probs 1-2/3*e^-t & 1/3*e^-t',
            three['probabilities'], [1 - 2 * disc, disc, disc])
    c.equal('4-taxon anomaly zone vs 3-taxon MSC & independent gCF=35% context',
            [three['anomaly_zone'], m['anomaly_zone']['minimum_taxa'], m['anomaly_zone']['four_taxon_condition'],
             m['branch_example_percent'], m['branch_example_context']['independent_of_three_taxon_msc']],
            [False, 4, 'y < a(x)', {'UFBoot': 100, 'gCF': 35, 'sCF': 38}, True])
    c.contains('labels', 'ASTRAL', '35%', '32.5%', 'y < a(x)', 'gCF')
    c.contains('article', 'ASTRAL', 'y < a(x)', 'gCF', 'sCF', '35%')


def dnds_nei_gojobori(c, m):
    for codon, expected_sn in (('ATG', (Fraction(0), Fraction(3))),
                               ('TTT', (Fraction(1, 3), Fraction(8, 3))),
                               ('CTG', (Fraction(4, 3), Fraction(5, 3)))):
        row = m['codons'][codon]
        subs = [{codon[:i] + b + codon[i + 1:] for b in 'ACGT' if b != codon[i]} for i in range(3)]
        s_pos = [Fraction(sum(STANDARD_CODE[a] == STANDARD_CODE[codon] for a in grp),
                          sum(STANDARD_CODE[a] != '*' for a in grp)) for grp in subs]
        s_tot = sum(s_pos)
        c.equal(f'Nei-Gojobori codon {codon} S/N exact', [Fraction(row['S']), Fraction(row['N'])], list(expected_sn))
        c.equal(f'Codon {codon} S+N==3 and position sum', [s_tot, 3 - s_tot], list(expected_sn))

    p_s = m['S_d'] / m['S_sites']
    p_n = m['N_d'] / m['N_sites']
    ds = -0.75 * math.log(1 - 4 * p_s / 3)
    dn = -0.75 * math.log(1 - 4 * p_n / 3)
    omega = dn / ds
    c.close('Full-precision JC69 dS, dN, omega & 495/5 arithmetic mean 0.0995',
            [p_s, p_n, m['unrounded']['dS'], m['unrounded']['dN'], m['unrounded']['omega'],
             m['site_average_example']['arithmetic_mean']],
            [0.20, 0.02, ds, dn, omega, (495 * 0.05 + 5 * 5.0) / 500])
    c.equal('Rounded omega matches 0.0871', round(omega, 4), m['omega'])
    c.contains('labels', '1/3', '8/3', '4/3', '5/3', '0.2326', '0.0203', '0.0871', '≈ 0.10')
    c.contains('article', '1/3', '8/3', '4/3', '5/3', '0.0871', '0.0995')


def paml_branch_site_msa(c, m):
    al = m['alignment']
    changed = [i for i, (a, b) in enumerate(zip(al['reference'], al['shifted']), 1)
               if b != '---' and STANDARD_CODE[a] != STANDARD_CODE[b]]
    c.equal('PAML Test 2 setup & shifted MSA produces 7 false nonsynonymous codons (cols 2..8)',
            [m['codeml']['model'], m['codeml']['NSsites'], m['codeml']['null'], m['codeml']['alternative']['fix_omega'],
             changed, len(changed)],
            [2, 2, {'fix_omega': 1, 'omega': 1}, 0, list(range(2, 9)), 7])
    c.contains('labels', 'fix_omega = 1', 'fix_omega = 0', 'BH-FDR', 'RELAX', 'PAL2NAL')
    c.contains('article', 'fix_omega=1', 'fix_omega=0', 'BH-FDR', 'RELAX', 'PAL2NAL')


def cafe5_birth_death(c, m):
    root_paths = {'root': 0}
    for parent, child in m['edges']:
        root_paths[child] = root_paths[parent] + m['branch_length_Myr'][child]
    c.equal('CAFE5 ultrametric 60 Myr tips, A+8/C-5, -k 3, -e, max_copy > 100',
            [[root_paths[t] for t in 'ABCD'], m['significant_branches']['A']['change'],
             m['significant_branches']['C']['change'], m['gamma'], m['error_model']['flag'],
             m['filtering']['exclusion_rule']],
            [[60, 60, 60, 60], 8, -5, {'flag': '-k', 'categories': 3}, '-e', 'max_copy > 100'])
    c.contains('labels', '60', 'Mya', 'CAFE5', '-k 3', '-e', 'max_copy > 100')
    c.contains('article', 'CAFE5', '-k 3', '-e', 'max_copy > 100', 'Gamma_branch_probabilities.tab')


AUDITS = {
    '06-01-nw-vs-sw-dp-alignment': nw_sw_dp_alignment,
    '06-01-blast-evalue-and-blosum': blast_evalue_blosum,
    '06-01-ortholog-paralog-and-msa': ortholog_paralog_msa,
    '06-02-bwt-fm-index-backward-search': bwt_fm_index,
    '06-02-dbg-vs-olc-and-hifi-phasing': dbg_olc_phasing,
    '06-02-n50-busco-and-merqury-qv': n50_busco_merqury,
    '06-03-softmask-vs-hardmask-te': softmask_vs_hardmask,
    '06-03-braker3-three-evidence-fusion': braker3_fusion,
    '06-03-annotation-qc-busco-and-aed': annotation_qc_busco_aed,
    '06-04-synteny-dotplot-and-rearrangements': synteny_dotplot,
    '06-04-ks-distribution-wgd-and-saturation': ks_wgd_saturation,
    '06-04-gene-duplication-ohnolog-vs-tandem': gene_dup_ohnolog_tandem,
    '06-05-upgma-nj-and-lba-trap': upgma_nj_lba,
    '06-05-ml-models-ufboot-and-dating': ml_models_ufboot_dating,
    '06-05-ils-concatenation-vs-astral': ils_concat_astral,
    '06-06-dnds-nei-gojobori-and-omega': dnds_nei_gojobori,
    '06-06-paml-branch-site-and-msa-trap': paml_branch_site_msa,
    '06-06-cafe5-gene-family-evolution': cafe5_birth_death,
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
            if kind == 'Image' and source in article_images and target.parent == OUT and target.match('06-*.svg'):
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
        topic_06_article_image_link_count=sum(map(len, embeds.values())),
        topic_06_article_images=embeds, topic_06_article_image_errors=embed_errors,
        broken_links=broken, checks=checks,
    )


def audit_figures(articles, preview_dir):
    rows = []
    paths = sorted(OUT.glob('06-*.svg'))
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
    with tempfile.TemporaryDirectory(prefix='evo-figure-review-') as preview:
        figures = audit_figures(articles, Path(preview))
    markdown = audit_markdown(articles)
    geometry.write_json(OUT / 'evo-figures-validation.json', figures)
    geometry.write_json(OUT / 'markdown-links-validation.json', markdown)

    summary = figures['summary']
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    print(f"Markdown: {markdown['markdown_files']} files, {markdown['internal_link_count']} internal links "
          f"({markdown['internal_image_count']} images), {markdown['broken_internal_link_count']} broken, "
          f"{markdown['topic_06_article_image_link_count']} Topic 06 article embeds.")
    failed = (
        figures['missing_figures'] or figures['unexpected_figures']
        or summary['scientific_figures_passed'] != summary['expected_svg_count']
        or summary['rendered_count'] != summary['expected_svg_count']
        or any(summary[key] for key in ISSUES)
        or markdown['broken_links'] or markdown['topic_06_article_image_errors']
        or markdown['topic_06_article_image_link_count'] != summary['expected_svg_count']
    )
    if failed:
        print('FAIL: see evo-figures-validation.json and markdown-links-validation.json.')
        return 1
    print('PASS: all Topic 06 SVG checks and Wiki Markdown link checks passed.')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
