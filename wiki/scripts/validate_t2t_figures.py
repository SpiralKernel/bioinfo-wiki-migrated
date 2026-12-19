#!/usr/bin/env python3
"""Validate Topic 12 (T2T Genome & Pangenome Graph) SVGs and all Wiki Markdown links.

Run with /usr/bin/python3 (PyGObject, librsvg/Pango, cairo) and pandoc.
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

TOPIC = ROOT / '12-T2T基因组与图泛基因组'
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


def check_verkko(c, m):
    r = m['reads']
    c.equal('HiFi 15-20 kb Q30 + ONT UL >= 100 kb hybrid assembly',
            [r['hifi_kb'], r['hifi_q'], r['ont_ul_kb'], m['assemblers']],
            [[15, 20], 30, 100, ['Verkko', 'hifiasm --ul']])
    c.contains('labels', 'Verkko', 'hifiasm', '15–20 kb', 'Q30', '100 kb')
    c.contains('article', 'Verkko', 'hifiasm', '15–20 kb', '100 kb', 'Trio')


def check_phasing(c, m):
    p = m['phasing_example']
    sw = round(p['switches'] / (p['het_snps'] - 1) * 100, 4)
    hm = p['misassigned_snps'] / p['het_snps'] * 100
    c.close('1 switch in 10000 het SNPs -> 0.01% switch vs 50% hamming',
            [sw, hm], [p['switch_rate_pct'], p['hamming_error_pct']])
    c.contains('labels', '0.01%', '50%', 'Trio', 'Hi-C')
    c.contains('article', '0.01%', '50%', 'Switch Error', 'Hamming Error', 'yak')


def check_chm13_telomere(c, m):
    c.equal('CHM13v2.0 200 Mb added and telomere motifs',
            [m['chm13_added_mb'], m['telomere_motifs']['vertebrate'], m['telomere_motifs']['plant']],
            [200, 'TTAGGG', 'TTTAGGG'])
    c.contains('labels', '200 Mb', 'TTAGGG', 'TTTAGGG', 'tidk')
    c.contains('article', '200 Mb', 'TTAGGG', 'TTTAGGG', 'tidk', 'Ns = 0')


def check_polishing(c, m):
    c.equal('McCartney 2022 short-read polishing false error gene FAM156B',
            [m['paper'], m['example_gene']],
            ['McCartney et al., Nat Methods 2022', 'FAM156B'])
    c.contains('labels', 'McCartney', 'FAM156B', 'rDNA', 'HOR', '150 bp')
    c.contains('article', 'McCartney', 'FAM156B', 'Pilon', 'rDNA', 'HOR')


def check_merqury_flagger(c, m):
    for row in m['qv_table']:
        qv = row['qv']
        err = row['error_rate']
        acc = row['accuracy_pct']
        c.close(f'QV {qv} exact formula -10 log10(P)',
                [-10 * math.log10(err), (1 - err) * 100],
                [qv, acc])
    c.contains('labels', 'QV 50', '99.999%', 'Collapsed', '0.5 × D_hap')
    c.contains('article', 'Merqury', '99.999%', 'Flagger', 'Collapsed')


def check_centromere(c, m):
    c.equal('Alpha-satellite 171 bp monomer and StainedGlass/HumAS-HMMER',
            [m['monomer_bp'], m['tools']], [171, ['HumAS-HMMER', 'StainedGlass']])
    c.contains('labels', '171 bp', 'HOR', 'StainedGlass', 'HumAS-HMMER')
    c.contains('article', '171 bp', 'HOR', 'StainedGlass', 'HumAS-HMMER')


def check_dorado_mm_ml(c, m):
    ml = round(m['example_prob'] * m['ml_scale_max'])
    c.equal('ML 0-255 integer encoding 0.80 * 255 = 204', [ml, m['ml_scale_max']], [m['example_ml'], 255])
    c.contains('labels', '0–255', '204', '0.80', 'minimap2 -y', '5hmC')
    c.contains('article', '204', '0.80', 'minimap2 -y', '5hmC', 'MM')


def check_modkit(c, m):
    c.equal('modkit partition HP tag and 0.80 threshold',
            [m['tool'], m['partition_tag'], m['threshold']], ['modkit pileup', 'HP', 0.80])
    c.contains('labels', 'modkit pileup', '--partition-tag HP', '0.80', 'CDR')
    c.contains('article', 'modkit pileup', '--partition-tag HP', '0.80', 'CDR')


def check_fiberseq(c, m):
    c.equal('Fiber-seq 147 bp nucleosome footprint & WGA negative control',
            [m['method'], m['nucleosome_footprint_bp'], m['requires_wga_negative_control']],
            ['Fiber-seq', 147, True])
    c.contains('labels', 'Fiber-seq', 'Hia5', '147 bp', 'WGA')
    c.contains('article', 'Fiber-seq', 'Hia5', '147 bp', 'WGA')


def check_gfa_refbias(c, m):
    c.equal('HPRC 47 genomes, ~119 Mb added euchromatic, ~90 Mb SV',
            [m['hprc_genomes'], m['hprc_added_euchromatic_mb'], m['hprc_sv_mb']],
            [47, 119, 90])
    c.contains('labels', '47', '119 Mb', 'GFA', 'rGFA', 'SR=0')
    c.contains('article', '47', '119 Mb', '90 Mb', 'rGFA', 'Walk')


def check_mc_vs_pggb(c, m):
    c.equal('Minigraph-Cactus DAG vs PGGB cycle-capable pangenome builders',
            [m['minigraph_cactus']['dag'], m['minigraph_cactus']['sv_min_bp'], m['pggb']['cycle_capable']],
            [True, 50, True])
    c.contains('labels', 'Minigraph-Cactus', 'PGGB', 'DAG', '50 bp', 'seqwish')
    c.contains('article', 'Minigraph-Cactus', 'PGGB', 'DAG', '50 bp', 'seqwish')


def check_graph_cycles(c, m):
    c.equal('odgi inspection utilities and hairball traps',
            [len(m['topology_hazards']), m['odgi_commands']],
            [3, ['odgi stats', 'odgi sort', 'odgi viz']])
    c.contains('labels', 'odgi stats', 'odgi sort', 'odgi viz', '171 bp')
    c.contains('article', 'odgi stats', 'odgi sort', 'odgi viz', 'Hairball')


def check_giraffe_graphaligner(c, m):
    c.equal('10 biallelic bubbles -> 2^10 = 1024 path combinations',
            [2 ** 10, m['short_read_mapper'], m['long_read_mapper']],
            [m['combinatorial_example_10_bubbles'], 'vg giraffe (GBWT)', 'GraphAligner (GAF)'])
    c.contains('labels', 'vg giraffe', 'GBWT', '1,024', 'GraphAligner', 'GAF', 'vg surject')
    c.contains('article', 'vg giraffe', 'GBWT', '1,024', 'GraphAligner', 'GAF', 'vg surject')


def check_pangenie(c, m):
    c.equal('PanGenie alignment-free k-mer + Li-Stephens HMM details',
            [m['tool'], m['mechanism']],
            ['PanGenie', ['bubble_specific_kmer_counts', 'Li-Stephens_HMM']])
    c.contains('labels', 'PanGenie', '31-mer', 'HMM', '30×')
    c.contains('article', 'PanGenie', 'HMM', '30×', 'VNTR')


def check_heaps_pav(c, m):
    c.equal('False PAV rate range and Liftoff + raw depth verification',
            [m['false_pav_rate_example_pct'], m['verification_gates']],
            [[30, 70], ['Liftoff_or_miniprot_realignment', 'raw_reads_depth_check']])
    c.contains('labels', 'Heaps', '30%–70%', 'Liftoff', '>90%')
    c.contains('article', 'Heaps', '30%–70%', 'Liftoff', '>90%')


def check_liftover(c, m):
    c.equal('Liftover failure modes & Liftoff annotation safeguard',
            [len(m['liftover_failure_modes']), m['annotation_migration_tool']],
            [4, 'Liftoff'])
    c.contains('labels', 'liftOver', 'Liftoff', 'halLiftover', 'REF=A', '180°')
    c.contains('article', 'liftOver', 'Liftoff', 'halLiftover', 'SuSiE', '180°')


def check_sv_eqtl(c, m):
    c.equal('SV-eQTL & graph GWAS strategies',
            [len(m['mechanisms']), m['approaches']],
            [2, ['PanGenie_SV_GWAS_eQTL', 'graph_node_path_and_kmer_GWAS']])
    c.contains('labels', 'SV-eQTL', 'VNTR', 'PanGenie', 'k-mer')
    c.contains('article', 'SV-eQTL', 'VNTR', 'PanGenie', 'k-mer')


def check_t2t_audit(c, m):
    c.equal('T2T audit pipeline 5 gates, QV>=50, phasing<1%',
            [len(m['five_gates']), m['min_qv'], m['max_phasing_error_pct']],
            [5, 50, 1.0])
    c.contains('labels', 'Ns=0', 'QV ≥ 50', 'Flagger', '5mC', 'Liftoff')
    c.contains('article', 'Ns = 0', 'Merqury QV', 'Flagger', '5mC', 'Liftoff')


AUDITS = {
    '12-01-t2t-assembly-verkko-and-hifiasm-ul': check_verkko,
    '12-01-haplotype-phasing-switch-vs-hamming': check_phasing,
    '12-01-chm13-200mb-and-telomere-check': check_chm13_telomere,
    '12-02-short-read-polishing-false-errors': check_polishing,
    '12-02-merqury-qv-and-flagger-duplications': check_merqury_flagger,
    '12-02-centromere-hor-and-stainedglass': check_centromere,
    '12-03-nanopore-dorado-mm-ml-0to255': check_dorado_mm_ml,
    '12-03-modkit-pileup-and-phased-asm': check_modkit,
    '12-03-fiberseq-6ma-and-5mc-cooccupancy': check_fiberseq,
    '12-04-pangenome-gfa-rgfa-and-refbias': check_gfa_refbias,
    '12-04-minigraph-cactus-vs-pggb-topology': check_mc_vs_pggb,
    '12-04-graph-cycles-and-coordinate-anchoring': check_graph_cycles,
    '12-05-vg-giraffe-and-graphaligner-mapping': check_giraffe_graphaligner,
    '12-05-pangenie-kmer-sv-genotyping': check_pangenie,
    '12-05-heaps-law-and-false-pav-trap': check_heaps_pav,
    '12-06-grch38-chm13-liftover-pitfalls': check_liftover,
    '12-06-sv-eqtl-and-graph-gwas-heritability': check_sv_eqtl,
    '12-06-t2t-pangenome-qc-audit-pipeline': check_t2t_audit,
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
            if kind == 'Image' and source in article_images and target.parent == OUT and target.match('12-*.svg'):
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
        topic_12_article_image_link_count=sum(map(len, embeds.values())),
        topic_12_article_images=embeds, topic_12_article_image_errors=embed_errors,
        broken_links=broken, checks=checks,
    )


def audit_figures(articles, preview_dir):
    rows = []
    paths = sorted(OUT.glob('12-*.svg'))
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
    with tempfile.TemporaryDirectory(prefix='t2t-figure-review-') as preview:
        figures = audit_figures(articles, Path(preview))
    markdown = audit_markdown(articles)
    geometry.write_json(OUT / 't2t-figures-validation.json', figures)
    geometry.write_json(OUT / 'markdown-links-validation.json', markdown)

    summary = figures['summary']
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    print(f"Markdown: {markdown['markdown_files']} files, {markdown['internal_link_count']} internal links "
          f"({markdown['internal_image_count']} images), {markdown['broken_internal_link_count']} broken, "
          f"{markdown['topic_12_article_image_link_count']} Topic 12 article embeds.")
    failed = (
        figures['missing_figures'] or figures['unexpected_figures']
        or summary['scientific_figures_passed'] != summary['expected_svg_count']
        or summary['rendered_count'] != summary['expected_svg_count']
        or any(summary[key] for key in ISSUES)
        or markdown['broken_links'] or markdown['topic_12_article_image_errors']
        or markdown['topic_12_article_image_link_count'] != summary['expected_svg_count']
    )
    if failed:
        print('FAIL: see t2t-figures-validation.json and markdown-links-validation.json.')
        return 1
    print('PASS: all Topic 12 SVG checks and Wiki Markdown link checks passed.')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
