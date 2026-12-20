#!/usr/bin/env python3
"""Validate Topic 16 (Viral Genomics & Real-time Epidemiology) SVGs and all Wiki Markdown links.

Run with /usr/bin/python3 (PyGObject, librsvg/Pango, cairo) and pandoc.
"""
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

TOPIC = ROOT / '16-病毒基因组与流行病学实时追踪'
OUT = TOPIC / 'assets'
ISSUES = ('text_collisions', 'text_graphic_collisions', 'outside_canvas', 'graphics_outside_canvas')


class ScientificChecks:
    def __init__(self, svg, article):
        self.model = json.loads(svg.get('data-model'))
        raw_labels = '\n'.join(
            ' '.join(''.join(node.itertext()).split())
            for node in svg.findall('.//' + geometry.NS + 'text')
        )
        self.labels = raw_labels.replace('\u2212', '-')
        self.article = article.replace('\u2212', '-')
        self.results = []

    def check(self, name, passed, **details):
        self.results.append(dict(check=name, passed=bool(passed), **details))

    def equal(self, name, actual, expected):
        self.check(name, actual == expected, actual=actual, expected=expected)

    def contains(self, where, *snippets):
        content = getattr(self, where)
        patterns = [
            r'(?<![\d.])' + re.escape(s) + r'(?!\d|\.\d)' if s and s[0].isdigit() and s[-1].isdigit()
            else re.escape(s)
            for s in snippets
        ]
        missing = [s for s, p in zip(snippets, patterns) if not re.search(p, content)]
        self.check(where + '_match', not missing, expected=snippets, missing=missing)


def check_host_depletion(c, m):
    c.equal('0.01-5% viral reads, -f 12 flag, 10-100000x span',
            [m['viral_read_pct_range'], m['host_depletion_flag'], m['coverage_span_x']],
            [[0.01, 5.0], '-f 12', [10, 100000]])
    c.contains('labels', 'SortMeRNA', 'Kraken2', '-f 12', '0.01–5%')
    c.contains('article', 'SortMeRNA', 'Kraken2', '-f 12', '0.01%–5%')


def check_reference_bias(c, m):
    c.equal('75-80% identity cutoff, ORF8 delta382 (382 nt)',
            [m['divergence_identity_cutoff_pct'], m['example_large_deletion'], m['deletion_length_nt']],
            [[75, 80], 'ORF8 Δ382', 382])
    c.contains('labels', 'ORF8 Δ382', '75%–80%', 'de novo')
    c.contains('article', 'ORF8 Δ382', '75%–80%', 'de novo')


def check_rnaviralspades(c, m):
    c.equal('rnaviralSPAdes & coronaSPAdes HMM-guided extraction',
            [m['tools'], m['author'], m['hmm_targets'], m['hmm_guided_path_extraction']],
            [['rnaviralSPAdes', 'coronaSPAdes'], 'Meleshko et al.', ['RdRp', '3CLpro'], True])
    c.contains('labels', 'rnaviralSPAdes', 'coronaSPAdes', 'RdRp', '3CLpro', 'HMM')
    c.contains('article', 'rnaviralSPAdes', 'coronaSPAdes', 'RdRp', '3CLpro', 'Meleshko')


def check_artic_dropout(c, m):
    c.equal('300-400 bp tiled amplicons across 2 pools',
            [m['amplicon_length_bp'], m['primer_pools'], m['amplicon_count_approx']],
            [[300, 400], 2, 98])
    c.contains('labels', 'ARTIC', 'Pool 1', 'Pool 2', 'Dropout', '300–400 bp')
    c.contains('article', 'ARTIC', 'Pool 1', 'Pool 2', 'Dropout', '300–400 bp')


def check_ivar_consensus(c, m):
    c.equal('-m 10, -t 0.75, -n N, 90-95% completeness, Phred >= 20',
            [m['min_depth_m'], m['consensus_freq_t'], m['mask_char'], m['min_genome_completeness_pct'], m['trim_min_phred']],
            [10, 0.75, 'N', [90, 95], 20])
    c.contains('labels', 'ivar trim', '-m 10', '-t 0.75', '-n N', 'NTC')
    c.contains('article', 'ivar trim', '-m 10', '-t 0.75', '-n N', 'NTC')


def check_primer_balance(c, m):
    c.equal('Critical 3-prime 1-5 nt mismatch, balancing saves 2-3x',
            [m['critical_3prime_nt'], m['pool_imbalance_detected'], m['balancing_reduces_cost_fold']],
            [[1, 5], True, [2, 3]])
    c.contains('labels', '1–5 nt', 'ivar getmasked', 'Pool 1', 'Pool 2')
    c.contains('article', '1–5 nt', 'ivar getmasked', 'Pool 1', 'Pool 2')


def check_quasispecies_3pct(c, m):
    c.equal('Grubaugh 2019 iVar 3% (0.03), noise floor 1-2%, depth 100-400x',
            [m['ivar_ref'], m['ivar_min_frequency'], m['noise_floor_pct'], m['recommended_min_depth_x']],
            ['Grubaugh et al., Genome Biol 2019', 0.03, [1, 2], [100, 400]])
    c.contains('labels', 'iVar', '0.03', '3%', 'Ct > 30', 'Grubaugh')
    c.contains('article', 'iVar', '0.03', '3%', 'Ct > 30', 'Grubaugh')


def check_lofreq(c, m):
    c.equal('LoFreq (Wilm 2012) Poisson-binomial + SB/DP4',
            [m['lofreq_ref'], m['distribution'], m['strand_bias_metrics']],
            ['Wilm et al., Nucleic Acids Res 2012', 'Poisson-binomial', ['SB', 'DP4']])
    c.contains('labels', 'LoFreq', 'Wilm', '泊松–二项', 'DP4')
    c.contains('article', 'LoFreq', 'Wilm', 'Poisson-Binomial', 'DP4')


def check_replicates_coinfection(c, m):
    c.equal('2 technical replicates, 15-30 coinfection SNPs, Ct <= 25',
            [m['replicates_required'], m['coinfection_linked_mutations'], m['cutoff_ct']],
            [2, [15, 30], 25])
    c.contains('labels', 'Rep 1', 'Rep 2', '15–30', 'Ct ≤ 25', 'PrimalSeq')
    c.contains('article', 'Rep 1', 'Rep 2', '15–30', 'Ct ≤ 25', 'PrimalSeq')


def check_pangolin(c, m):
    c.equal("Pangolin (O'Toole 2021) UShER maximum parsimony",
            [m['pangolin_ref'], m['default_engine'], m['placement_criterion']],
            ["O'Toole et al., Virus Evol 2021", 'UShER', 'Maximum Parsimony'])
    c.contains('labels', 'pangolin', 'UShER', 'MAT', '最大简约', 'pangoLEARN')
    c.contains('article', 'pangolin', 'UShER', 'MAT', 'Maximum Parsimony', 'pangoLEARN')


def check_nextclade(c, m):
    c.equal('Nextclade (Aksamentov 2021) 300 N grace, good/mediocre/bad',
            [m['nextclade_ref'], m['missing_n_grace'], m['qc_tiers']['bad']],
            ['Aksamentov et al., JOSS 2021', 300, 100])
    c.contains('labels', 'Nextclade', '300 N', 'Private Mutations', 'Frame Shifts', 'good', 'bad')
    c.contains('article', 'Nextclade', '300', 'Private Mutations', 'Frame Shifts', 'good', 'bad')


def check_recombination(c, m):
    c.equal('XBB recombinant, 95-100% AF vs ~400 bp artifact',
            [m['example_recombinant'], m['true_recomb_af_pct'], m['artifact_boundary_bp']],
            ['XBB', [95, 100], 400])
    c.contains('labels', 'XBB', '95%–100%', '400 bp', 'sc2rf', 'RIPPLES')
    c.contains('article', 'XBB', '95%–100%', '400 bp', 'sc2rf', 'RIPPLES')


def check_nextstrain(c, m):
    c.equal('Nextstrain (Hadfield 2018) Augur + TreeTime (Sagulenko 2018) + Auspice',
            [m['nextstrain_ref'], m['treetime_ref'], m['components']],
            ['Hadfield et al., Bioinformatics 2018', 'Sagulenko et al., Virus Evol 2018', ['Augur', 'TreeTime', 'Auspice']])
    c.contains('labels', 'Augur', 'TreeTime', 'Auspice', 'tMRCA', 'Mugration')
    c.contains('article', 'Augur', 'TreeTime', 'Auspice', 'tMRCA', 'Mugration')


def check_root_to_tip(c, m):
    c.equal('0.0008-0.0011 subs/site/year, 3-4 IQR outlier',
            [m['example_rate_subs_per_site_year'], m['clock_outlier_iqr'], m['insufficient_signal_r2']],
            [[0.0008, 0.0011], [3, 4], 0.0])
    c.contains('labels', 'Root-to-Tip', 'TempEst', '3–4 IQR', 'tMRCA')
    c.contains('article', 'Root-to-Tip', 'TempEst', '3–4 IQR', 'tMRCA')


def check_beast2(c, m):
    c.equal('BEAST 2 (Bouckaert 2014) 95% HPD, ESS > 200, Ne(t)/Re(t)',
            [m['beast2_ref'], m['hpd_pct'], m['min_ess'], m['outputs']],
            ['Bouckaert et al., PLoS Comput Biol 2014', 95, 200, ['Ne(t)', 'Re(t)']])
    c.contains('labels', 'BEAST 2', 'Bayesian Skyline', 'BDSKY', '95% HPD', 'ESS > 200')
    c.contains('article', 'BEAST 2', 'Bayesian Skyline', 'BDSKY', '95% HPD', 'Bouckaert')


def check_flu_reassortment(c, m):
    c.equal('8 influenza A segments PB2..NS, Tanglegram',
            [m['segment_count'], m['segments'], m['reassortment_detection']],
            [8, ['PB2', 'PB1', 'PA', 'HA', 'NP', 'NA', 'MP', 'NS'], 'Phylogenetic incongruence / Tanglegram'])
    c.contains('labels', 'PB2', 'HA', 'NA', 'Tanglegram', 'Antigenic Shift')
    c.contains('article', 'PB2', 'HA', 'NA', 'Tanglegram', 'Antigenic Shift')


def check_concatenation_bias(c, m):
    c.equal('Concatenation bias risks, require per-segment trees',
            [len(m['concatenation_bias_risks']), m['require_per_segment_trees']],
            [3, True])
    c.contains('labels', 'Concatenation Bias', 'IQ-TREE', 'MAFFT', 'Tanglegram')
    c.contains('article', 'Concatenation Bias', 'IQ-TREE', 'MAFFT', 'Tanglegram')


def check_freyja(c, m):
    c.equal('Freyja (Karthikeyan Nat 2022), 295 days, 1-2 weeks early',
            [m['freyja_ref'], m['study_days'], m['early_warning_weeks']],
            ['Karthikeyan et al., Nature 2022', 295, [1, 2]])
    c.contains('labels', 'Freyja', '295', '1–2 周', 'UShER')
    c.contains('article', 'Freyja', '295', '1–2', 'UShER')


AUDITS = {
    '16-01-host-depletion-and-metavirome': check_host_depletion,
    '16-01-viral-denovo-vs-reference-bias': check_reference_bias,
    '16-01-rnaviralspades-hmm-graph': check_rnaviralspades,
    '16-02-artic-tiled-amplicon-dropout': check_artic_dropout,
    '16-02-ivar-trim-and-consensus-masking': check_ivar_consensus,
    '16-02-primer-mismatch-and-amplicon-balance': check_primer_balance,
    '16-03-quasispecies-isnv-threshold-3pct': check_quasispecies_3pct,
    '16-03-lofreq-poisson-binomial-strand-bias': check_lofreq,
    '16-03-technical-replicates-vs-coinfection': check_replicates_coinfection,
    '16-04-pangolin-usher-lineage-placement': check_pangolin,
    '16-04-nextclade-qc-private-frameshift': check_nextclade,
    '16-04-viral-recombination-breakpoints': check_recombination,
    '16-05-nextstrain-augur-treetime-clock': check_nextstrain,
    '16-05-root-to-tip-temporal-signal': check_root_to_tip,
    '16-05-beast2-skyline-ne-and-re': check_beast2,
    '16-06-influenza-8segment-reassortment': check_flu_reassortment,
    '16-06-concatenation-bias-vs-incongruence': check_concatenation_bias,
    '16-06-freyja-wastewater-deconvolution': check_freyja,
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


def audit_markdown(root):
    root = Path(root).resolve()
    files = sorted(root.rglob('*.md'))
    headings = {p: anchors(prose(p.read_text(encoding='utf-8'))) for p in files}
    checks, broken = [], []
    embeds = 0
    for source in files:
        in_topic = TOPIC in source.parents
        for node in parse_markdown(source):
            if node.get('t') not in ('Link', 'Image'):
                continue
            target = node['c'][2][0]
            url = urlsplit(target)
            if url.scheme or url.netloc:
                continue
            path, fragment = unquote(url.path), unquote(url.fragment)
            dest = source if not path else (root / path.lstrip('/') if path.startswith('/') else (source.parent / path).resolve())
            exists = dest.exists()
            fragment_valid = not fragment or dest.suffix.lower() != '.md' or (fragment in headings[dest] if exists else False)
            row = dict(source=str(source.relative_to(root)), kind=node['t'], target=target, exists=exists, fragment_valid=fragment_valid)
            checks.append(row)
            if node['t'] == 'Image' and in_topic and dest.parent == OUT and dest.suffix == '.svg':
                embeds += 1
            if not exists or not fragment_valid:
                broken.append(row)
    return dict(markdown_files=len(files), internal_link_count=len(checks),
                image_embed_count=sum(1 for r in checks if r['kind'] == 'Image'),
                topic16_image_embeds=embeds, broken_links=broken, checks=checks)


def run():
    OUT.mkdir(parents=True, exist_ok=True)
    articles = {}
    for ch in TOPIC.glob('0[1-6]-*.md'):
        txt = ch.read_text(encoding='utf-8')
        for m in re.finditer(r'assets/(16-[^)]+?)\.svg', txt):
            articles[m.group(1)] = txt

    svgs = sorted(OUT.glob('16-*.svg'))
    expected = sorted(AUDITS)
    actual = [p.stem for p in svgs]
    missing = [name for name in expected if name not in actual]
    unexpected = [name for name in actual if name not in expected]
    previews = Path(tempfile.mkdtemp(prefix='viral-svg-audit-'))
    results = []
    for path in svgs:
        row = dict(file=path.name, xml_valid=False, rendered=False, errors=[], scientific_checks=[],
                   **{k: [] for k in ISSUES})
        results.append(row)
        try:
            root = ET.parse(path).getroot()
            row['xml_valid'] = True
        except (ET.ParseError, OSError) as err:
            row['errors'].append(f'XML: {err}')
            continue
        try:
            row.update(geometry.audit_svg(path, root, preview_dir=previews))
            row['rendered'] = True
        except (AssertionError, GLib.Error, OSError, TypeError, ValueError) as err:
            row['errors'].append(f'Render: {type(err).__name__}: {err}')
        sci = ScientificChecks(root, articles.get(path.stem, ''))
        if path.stem in AUDITS:
            AUDITS[path.stem](sci, sci.model)
        row['scientific_checks'] = sci.results
        row['scientific_passed'] = bool(sci.results) and not row['errors'] and all(item['passed'] for item in sci.results)

    summary = dict(
        svg_count=len(svgs), expected_svg_count=len(expected),
        xml_valid_count=sum(1 for r in results if r['xml_valid']),
        rendered_count=sum(1 for r in results if r['rendered']),
        scientific_figures_passed=sum(1 for r in results if r.get('scientific_passed')),
        scientific_check_count=sum(len(r['scientific_checks']) for r in results),
        scientific_failed_check_count=sum(sum(0 if c['passed'] else 1 for c in r['scientific_checks']) for r in results),
        audit_error_count=len(missing) + len(unexpected) + sum(len(r['errors']) for r in results),
        **{k: sum(len(r[k]) for r in results) for k in ISSUES},
    )
    (OUT / 'viral-figures-validation.json').write_text(
        json.dumps(dict(renderer='librsvg / Pango (fc-match=Noto Sans CJK SC)', summary=summary,
                        missing_figures=missing, unexpected_figures=unexpected, checks=results),
                   ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    md = audit_markdown(ROOT)
    (OUT / 'markdown-links-validation.json').write_text(json.dumps(md, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')

    print(json.dumps(summary, ensure_ascii=False, indent=2))
    print(f"Markdown: {md['markdown_files']} files, {md['internal_link_count']} internal links "
          f"({md['image_embed_count']} images), {len(md['broken_links'])} broken, "
          f"{md['topic16_image_embeds']} Topic 16 article embeds.")
    ok = (not missing and not unexpected and summary['scientific_figures_passed'] == len(expected)
          and summary['audit_error_count'] == 0 and all(summary[k] == 0 for k in ISSUES)
          and not md['broken_links'] and md['topic16_image_embeds'] == len(expected))
    print('PASS: all Topic 16 SVG checks and Wiki Markdown link checks passed.' if ok
          else 'FAIL: see viral-figures-validation.json and markdown-links-validation.json.')
    return 0 if ok else 1


if __name__ == '__main__':
    raise SystemExit(run())
