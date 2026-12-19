#!/usr/bin/env python3
"""Validate Topic 09 (Metagenomics & Microbiome Pipeline) SVGs and all Wiki Markdown links.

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

TOPIC = ROOT / '09-宏基因组与微生物组全流程'
OUT = TOPIC / 'assets'
ISSUES = ('text_collisions', 'text_graphic_collisions', 'outside_canvas', 'graphics_outside_canvas')


class ScientificChecks:
    """Compare embedded inputs, independently calculated results, and printed labels."""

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


def otu_vs_asv(c, m):
    d = m['dada2']
    parent = d['parent_reads']
    exp_err = [parent * cand['transition_probability'] for cand in d['candidates']]
    c.close('DADA2 expected error reads from Q30 parent',
            [cand['expected_error_reads'] for cand in d['candidates']], exp_err)
    c.equal('DADA2 threshold & separation decisions',
            [m['otu']['identity_threshold_pct'], m['asv']['resolution_bp'], d['omega_a'],
             [cand['separate_asv'] for cand in d['candidates']]],
            [97, 1, 1e-40, [True, False]])
    c.contains('labels', '97% OTU', 'ASV', '独立 ASV')
    c.contains('article', '97%', 'learnErrors', 'mergeSequenceTables', '10^{-40}')


def paired_end_merge(c, m):
    v = m['v3_v4']
    ins = v['post_primer_insert_bp']
    cases = v['cases']
    limits = [v['raw_read_length_bp'] - primer_length for primer_length in v['primer_lengths_nt']]
    c.equal('PE250 read length after trimming both primers',
            v['max_post_primer_read_lengths_bp'], limits)
    c.check('Both truncation examples fit the post-primer read lengths',
            all(length <= limit for case in cases for length, limit in zip(case['trunc_len_bp'], limits)))
    overlaps = [sum(case['trunc_len_bp']) - ins for case in cases]
    c.equal('V3-V4 paired-end overlap vs gap',
            [case['overlap_bp'] for case in cases] + [m['its']['trunc_len_bp']],
            overlaps + [[0, 0]])
    long_case = v['long_insert_case']
    c.equal('V3-V4 overlap on a longer insert',
            long_case['overlap_bp'], sum(long_case['trunc_len_bp']) - long_case['insert_bp'])
    c.contains('labels', '233 / 229 bp', '420 bp', '230, 220', '+30 bp', '435 bp', '+15 bp', '220, 190', '-10 bp', 'ITS')
    c.contains('article', '233/229 bp', '420 bp', '230, 220', '30 bp', '435 bp', '15 bp', '220, 190', 'cutadapt')


def copy_number_decontam(c, m):
    copies = m['copies_per_cell']
    cells = m['cells']
    weights = [a * b for a, b in zip(cells, copies)]
    total = sum(weights)
    pcts = [round(100 * w / total, 1) for w in weights]
    c.equal('16S copy number 2 vs 10 -> 16.7% vs 83.3% & 5x bias',
            [m['amplicon']['percent'], max(copies) / min(copies), m['reported_16s_copy_number_range']],
            [pcts, m['copy_number_bias_fold'], [1, 15]])
    c.contains('labels', '16.7%', '83.3%')
    c.contains('article', '16.7%', '83.3%', '1–15', 'isContaminant')


def host_depletion(c, m):
    tot = m['total_gb']
    ex = m['depth_examples']
    eff = [round(tot * (1.0 - row['host_pct'] / 100.0), 6) for row in ex]
    c.close('10 Gb * (1 - host_fraction) effective microbial Gb',
            [row['effective_microbial_gb'] for row in ex], eff)
    c.equal('Tumor 500 Mb & samtools -f 12 -F 256 flags',
            [m['tumour_effective_microbial_mb'], m['host_depletion']['flags']['require_all'],
             m['host_depletion']['flags']['exclude_secondary']],
            [500, 12, 256])
    c.contains('labels', '10 Gb', '9.8 Gb', '5.0 Gb', '0.50 Gb')
    c.contains('article', '10 Gb', '0.50 Gb', '500 Mb', '-f 12 -F 256')


def kraken_bracken(c, m):
    b = m['bracken']
    c.equal('Bracken read conservation & Kraken2 minimizer length',
            [m['kraken2']['nucleotide_kmer_bp'], m['kraken2']['nucleotide_minimizer_bp'],
             sum(b['estimated_species_reads']), sum(b['direct_species_reads']) + b['genus_unassigned_to_species_reads']],
            [35, 31, b['total_reads'], b['total_reads']])
    c.contains('labels', '35-mer', '31-mer', '100', '80')
    c.contains('article', 'Bracken', 'confidence 0.1', 'LCA')


def metaphlan_abundance(c, m):
    lengths = m['genome_length_mb']
    cells = m['cells']
    seq_tot = sum(a * b for a, b in zip(cells, lengths))
    seq_pct = [round(100 * (a * b) / seq_tot, 1) for a, b in zip(cells, lengths)]
    cell_tot = sum(cells)
    cell_pct = [round(100 * a / cell_tot, 1) for a in cells]
    c.equal('6.0 Mb vs 2.0 Mb sequence (75/25) vs MetaPhlAn4 cellular (50/50)',
            [m['sequence_abundance']['percent'], m['cellular_abundance']['percent'], m['genome_size_ratio_a_to_b']],
            [seq_pct, cell_pct, 3.0])
    c.contains('labels', '6.0 Mb', '2.0 Mb', '75.0%', '25.0%', '50.0%')
    c.contains('article', '6.0', '2.0', '75.0%', '25.0%', '50.0%', 'uSGB')


def assembly_tradeoff(c, m):
    c.equal('Single-sample 3x vs 98% coassembly bubble 100kb->2kb',
            [m['single_sample']['rare_taxon_coverage_per_sample_x'], m['coassembly']['strain_pair']['similarity_pct'],
             m['coassembly']['bubble']['input_contig_kb'], m['coassembly']['bubble']['example_fragment_kb']],
            [3, 98, 100, 2])
    c.contains('labels', 'MEGAHIT', 'De Bruijn', '100 kb', '2 kb')
    c.contains('article', 'MEGAHIT', 'metaSPAdes', 'metaMDBG', '98%', '100 kb')


def binning_features(c, m):
    c.equal('TNF 256->136 dimensions, >=1500/2000bp & SemiBin2/DAS Tool',
            [m['tnf']['kmer_length'], m['tnf']['full_dimensions'],
             m['tnf']['reverse_complement_collapsed_dimensions'], m['contig_min_bp_options'],
             m['refinement']['parallel_tools'], m['refinement']['consensus_tool']],
            [4, 256, 136, [1500, 2000], ['MetaBAT2', 'SemiBin2'], 'DAS Tool'])
    c.contains('labels', 'TNF', 'MetaBAT2', 'SemiBin2', 'DAS Tool')
    c.contains('article', '136', '256', 'SemiBin2', 'DAS_Tool', 'jgi_summarize_bam_contig_depths')


def mag_quality_drep(c, m):
    scores = [row['completeness_pct'] - m['score']['contamination_weight'] * row['contamination_pct']
              for row in m['score']['examples']]
    c.close('Completeness - 5*Contamination quality scores (78.0 vs 32.0)',
            [row['score'] for row in m['score']['examples']], scores)
    hq, mq = m['mimag']['high_quality'], m['mimag']['medium_quality']
    c.equal('MIMAG thresholds & dRep 90% Mash -> 95% ANI',
            [hq['completeness_pct_gt'], hq['contamination_pct_lt'], hq['trna_types_min'],
             mq['completeness_pct_min'], mq['contamination_pct_lt'],
             m['drep']['primary']['similarity_pct'], m['drep']['secondary']['ani_pct']],
            [90, 5, 18, 50, 10, 90, 95])
    c.contains('labels', 'CheckM2', '90%', '5%', '95% ANI')
    c.contains('article', 'CheckM2', 'MIMAG', '78.0', '32.0', '95% ANI', 'gtdbtk')


def humann_tiers(c, m):
    c.equal('HUMAnN3 3 stages (ChocoPhlAn/DIAMOND/MinPath) & CPM scale',
            [[t['database'] if 'database' in t else t.get('database_options', t.get('method')) for t in m['tiers']],
             m['normalization']['cpm_scaling_factor']],
            [['ChocoPhlAn', ['UniRef90', 'UniRef50'], 'MinPath'], 1000000])
    c.contains('labels', 'ChocoPhlAn', 'DIAMOND', 'MinPath', 'CPM')
    c.contains('article', 'ChocoPhlAn', 'DIAMOND', 'MinPath', 'humann_renorm_table')


def gene_catalog_activity(c, m):
    rpk_ex = m['rpk_example']
    c.close('Gene catalog RPK = 3000 / 1.5 = 2000 & RNA/DNA 20x activity difference',
            [rpk_ex['rpk'], m['paired_activity']['pathways'][0]['rna_dna_ratio'],
             m['paired_activity']['pathways'][1]['rna_dna_ratio'], m['paired_activity']['fold_difference']],
            [rpk_ex['reads'] / rpk_ex['length_kb'], 500.0 / 100.0, 25.0 / 100.0, 5.0 / 0.25])
    c.equal('95% identity & 90% coverage clustering parameters',
            [m['catalog']['identity_pct_min'], m['catalog']['shorter_sequence_coverage_pct_min']], [95, 90])
    c.contains('labels', '95%', '90%', '2,000', '20')
    c.contains('article', 'Prodigal -p meta', '2,000', '5.0', '0.25', '20')


def card_rgi_context(c, m):
    c.equal('CARD RGI Perfect/Strict/Loose tiers & +-10 kb MGE window',
            [[t['name'] for t in m['tiers']], m['tiers'][1]['recommended'], m['tiers'][2]['recommended_for_high_confidence_reporting'],
             m['genomic_context']['inspection_window_kb']],
            [['Perfect', 'Strict', 'Loose'], True, False, [-10, 10]])
    c.contains('labels', 'Strict', 'Loose', 'intI1')
    c.contains('article', 'Strict', 'Loose', 'intI1', 'geNomad', 'rgi main')


def strain_ani(c, m):
    ins = m['instrain']
    bp = ins['compared_bp']
    con_pct = 100.0 * ins['conANI']['matching_sites'] / bp
    pop_pct = 100.0 * ins['popANI']['matching_sites'] / bp
    c.close('inStrain conANI (99.995%) vs popANI (100.000%) on 100,000 bp',
            [ins['conANI']['percent'], ins['popANI']['percent']], [con_pct, pop_pct])
    c.equal('5 flipped biallelic sites exceed >99.999% only in popANI',
            [ins['flipped_biallelic_sites'], ins['same_strain_threshold_pct'],
             ins['conANI']['exceeds_threshold'], ins['popANI']['exceeds_threshold']],
            [5, 99.999, False, True])
    c.contains('labels', '99.995%', '100.000%', '99.999%', 'pN/pS')
    c.contains('article', '99.995%', '100.000%', '99.999%', 'pN/pS', 'nGD')


def cooccurrence_network(c, m):
    c.equal('32 samples independent r=0 -> spurious negative relative Pearson edges',
            [m['sample_count'], m['population_absolute_r'], len(m['ground_truth_edges']),
             len(m['plotted_spurious_negative_edges'])],
            [32, 0, 0, 4])
    c.contains('labels', 'Pearson', 'SpiecEasi', 'CLR')
    c.contains('article', 'Pearson', 'SpiecEasi', 'SparCC', 'glasso')


def longitudinal_mixed(c, m):
    co = m['cohort']
    c.equal('10 patients x 8 timepoints = 80 samples (5 resp / 5 nonresp)',
            [co['patients'], co['responders'], co['nonresponders'], co['timepoints'], co['total_samples'],
             m['mixed_model']['random_effects']],
            [10, 5, 5, 8, 80, ['Subject_ID']])
    c.contains('labels', 'MaAsLin2', 'Subject', '80')
    c.contains('article', '80', 'MaAsLin2', 'LinDA', 'Subject_ID')


def qmp_reversal(c, m):
    loads = m['qmp']['total_load_cells_per_g']
    for taxon_name, exp_rel_ch, exp_abs_ch in [('Bacteroides', 50.0, -70.0), ('Clostridium', -50.0, -90.0)]:
        row = m['taxa'][taxon_name]
        calc_abs = [loads[i] * row['relative_abundance_pct'][i] / 100.0 for i in range(2)]
        c.close(f'{taxon_name} QMP absolute cell calculation & reversal',
                row['absolute_cells_per_g'] + [row['relative_change_pct'], row['absolute_change_pct']],
                calc_abs + [exp_rel_ch, exp_abs_ch])
    c.equal('5x microbial load drop', [loads[0] // loads[1]], [m['qmp']['fold_drop']])
    c.contains('labels', '40%', '60%', '-70%', '-90%')
    c.contains('article', '40%', '60%', '-70%', '-90%', 'Salinibacter ruber')


def ride_mock_qc(c, m):
    c.equal('RIDE 3 negative blanks + 4 checkpoints & ZymoBIOMICS Mock >=1 per batch',
            [m['RIDE']['negative_blank_count'], m['RIDE']['checkpoint_count'],
             m['mock']['product'], m['mock']['minimum_per_sequencing_batch']],
            [3, 4, 'ZymoBIOMICS Microbial Community Standard', 1])
    c.contains('labels', 'RIDE', 'ZymoBIOMICS')
    c.contains('article', 'RIDE', 'ZymoBIOMICS', 'NTC')


def picrust_causal(c, m):
    c.equal('PICRUSt2 blind spots vs HUMAnN3 & MMUPHin LODO + causal stages',
            [m['HUMAnN3']['measured_activity'], m['cross_cohort']['method'],
             len(m['causal_validation']['stages'])],
            [False, 'MMUPHin', 3])
    c.contains('labels', 'PICRUSt2', 'HUMAnN3', 'MMUPHin')
    c.contains('article', 'PICRUSt2', 'MMUPHin', 'LODO', 'adjust_batch')


AUDITS = {
    '09-01-otu-vs-asv-and-dada2-error-model': otu_vs_asv,
    '09-01-paired-end-truncation-merge-and-its': paired_end_merge,
    '09-01-16s-copy-number-bias-and-decontam': copy_number_decontam,
    '09-02-host-depletion-and-effective-depth': host_depletion,
    '09-02-kraken2-kmer-lca-and-bracken': kraken_bracken,
    '09-02-metaphlan4-sgb-vs-sequence-abundance': metaphlan_abundance,
    '09-03-metagenome-assembly-and-coassembly-tradeoff': assembly_tradeoff,
    '09-03-binning-tnf-and-differential-coverage': binning_features,
    '09-03-mimag-checkm2-and-drep-workflow': mag_quality_drep,
    '09-04-humann3-tiered-search-and-stratified': humann_tiers,
    '09-04-gene-catalog-rpk-cpm-and-rna-dna': gene_catalog_activity,
    '09-04-card-rgi-strict-vs-loose-and-mge': card_rgi_context,
    '09-05-strainphlan-vs-instrain-popani-vs-conani': strain_ani,
    '09-05-cooccurrence-pearson-trap-vs-spieceasi': cooccurrence_network,
    '09-05-longitudinal-mixed-effects-and-fmt-tracking': longitudinal_mixed,
    '09-06-relative-vs-qmp-absolute-load-reversal': qmp_reversal,
    '09-06-low-biomass-ride-and-mock-qc': ride_mock_qc,
    '09-06-picrust2-vs-shotgun-and-causal-validation': picrust_causal,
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
            if kind == 'Image' and source in article_images and target.parent == OUT and target.match('09-*.svg'):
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
        topic_09_article_image_link_count=sum(map(len, embeds.values())),
        topic_09_article_images=embeds, topic_09_article_image_errors=embed_errors,
        broken_links=broken, checks=checks,
    )


def audit_figures(articles, preview_dir):
    rows = []
    paths = sorted(OUT.glob('09-*.svg'))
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
    with tempfile.TemporaryDirectory(prefix='meta-figure-review-') as preview:
        figures = audit_figures(articles, Path(preview))
    markdown = audit_markdown(articles)
    geometry.write_json(OUT / 'meta-figures-validation.json', figures)
    geometry.write_json(OUT / 'markdown-links-validation.json', markdown)

    summary = figures['summary']
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    print(f"Markdown: {markdown['markdown_files']} files, {markdown['internal_link_count']} internal links "
          f"({markdown['internal_image_count']} images), {markdown['broken_internal_link_count']} broken, "
          f"{markdown['topic_09_article_image_link_count']} Topic 09 article embeds.")
    failed = (
        figures['missing_figures'] or figures['unexpected_figures']
        or summary['scientific_figures_passed'] != summary['expected_svg_count']
        or summary['rendered_count'] != summary['expected_svg_count']
        or any(summary[key] for key in ISSUES)
        or markdown['broken_links'] or markdown['topic_09_article_image_errors']
        or markdown['topic_09_article_image_link_count'] != summary['expected_svg_count']
    )
    if failed:
        print('FAIL: see meta-figures-validation.json and markdown-links-validation.json.')
        return 1
    print('PASS: all Topic 09 SVG checks and Wiki Markdown link checks passed.')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
