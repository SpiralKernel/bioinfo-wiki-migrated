#!/usr/bin/env python3
"""Validate Topic 10 (Spatial Omics & Multi-modal Integration) SVGs and all Wiki Markdown links.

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

TOPIC = ROOT / '10-空间组学与单细胞多模态整合'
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


def platforms_check(c, m):
    seq = {p['name']: p for p in m['sequencing_platforms']}
    img = {p['name']: p for p in m['imaging_platforms']}
    c.equal('Platform core pitch and pixel parameters',
            [seq['Visium_v1_v2']['spot_um'], seq['Visium_v1_v2']['pitch_um'], seq['Visium_v1_v2']['tissue_capture_pct'],
             seq['Visium_HD']['grid_um'], seq['Stereo-seq']['spot_nm'], seq['Stereo-seq']['pitch_nm'],
             img['Xenium']['pixel_um']],
            [55, 100, 27, 2, 220, 500, 0.2125])
    c.equal('Visium v1/v2 hex capture coverage ~27%',
            round(math.pi * (seq['Visium_v1_v2']['spot_um'] / 2) ** 2 / (seq['Visium_v1_v2']['pitch_um'] ** 2 * math.sqrt(3) / 2) * 100),
            seq['Visium_v1_v2']['tissue_capture_pct'])
    c.contains('labels', '55 µm', '100 µm', '27%', '2 µm', '220 nm', '500 nm', '0.2125 µm/px')
    c.contains('article', '55', '100', '4,992', 'Visium HD', 'Stereo-seq', 'Xenium')


def rctd_check(c, m):
    ex = m['rctd_worked_example']
    rate = sum(b * u for b, u in zip(ex['beta'], ex['mu']))
    expected = ex['N'] * rate * ex['exp_gamma']
    c.close('RCTD worked expectation arithmetic (0.75*0.02 + 0.25*0.002)*1000*1.2 = 18.6',
            [ex['mixed_rate'], ex['expected_count']], [rate, expected])
    c.equal('Cell2location conservative quantile & RCTD modes',
            [m['cell2location']['conservative_posterior'], ex['modes']['visium_55um']],
            ['q05_cell_abundance_w_sf', 'full'])
    c.contains('labels', '18.6', '0.0155', 'doublet', 'full', 'q05_cell_abundance_w_sf')
    c.contains('article', '18.6', '0.0155', 'q05_cell_abundance_w_sf')


def tangram_check(c, m):
    c.equal('Visium HD binning levels & Tangram zero lambda_d caveat',
            [m['visium_hd_bins_um'], m['tangram']['default_lambda_d_zero_bug'],
             m['tangram']['requires_positive_lambda_d']],
            [[2, 8, 16], True, True])
    c.contains('labels', '2 × 2 µm', '8 × 8 µm', '16 × 16 µm', 'lambda_d = 0')
    c.contains('article', 'lambda_d', 'density_prior', 'square_008um', 'square_016um')


def bleedover_check(c, m):
    radii = [mode['radius_um'] for mode in m['expansion_modes']]
    c.equal('Xenium nuclear expansion radii 15 / 5 / 0 um', radii, [15, 5, 0])
    c.contains('labels', '15 µm', '5 µm', '0 µm', 'Baysor', 'Proseg', 'EPCAM+CD3E+')
    c.contains('article', 'Baysor', 'Proseg', 'Cellpose', '--expansion-distance=0')


def moran_geary_check(c, m):
    x = m['x']
    n = len(x)
    s0 = m['S0']
    mean = sum(x) / n
    z = [v - mean for v in x]
    sum_z2 = sum(v * v for v in z)
    cross_prod = sum(2 * z[u] * z[v] for u, v in m['edges'])
    diff_sq = sum(2 * (x[u] - x[v]) ** 2 for u, v in m['edges'])
    moran = (n / s0) * (cross_prod / sum_z2)
    geary = ((n - 1) / (2 * s0)) * (diff_sq / sum_z2)
    c.close('Exact 4-node chain Moran I = 1/3 and Geary C = 1/2',
            [m['moran_i']['value'], m['geary_c']['value']],
            [round(moran, 4), round(geary, 4)])
    c.equal('6 balanced permutations yield {-1, -1/3, 1/3} twice each',
            m['exact_permutations']['counts_by_I'], {'-1': 2, '-1/3': 2, '1/3': 2})
    c.contains('labels', '1/3', '0.3333', '1/2', '0.5000', 'library_key', '0.001')
    c.contains('article', '0.3333', '0.5000', 'library_key', '0.001')


def ripley_check(c, m):
    a, pairs, n = m['area_um2'], m['ordered_pairs_within_r'], m['n_points']
    l_sq = math.sqrt((a * pairs) / (n * n * math.pi))
    l_std = math.sqrt((a * pairs) / (n * (n - 1) * math.pi))
    c.close('Square 4-point Ripley L(20): Squidpy N^2 vs unbiased n(n-1)',
            [m['squidpy_formula']['L_um'], m['standard_unbiased']['L_um']],
            [round(l_sq, 3), round(l_std, 3)])
    c.contains('labels', '7.979 µm', '9.213 µm', 'NaN', 'library_key')
    c.contains('article', '7.979', '9.213', 'NaN', 'library_key')


def svg_sparkx_check(c, m):
    sx = m['spark_x']
    c.equal('SPARK-X 11-kernel breakdown sums to 11',
            [sum(sx['kernel_breakdown'].values()), sx['total_kernels'], sx['complexity'], m['spatialde']['complexity']],
            [11, 11, 'O(N)', 'O(N^3)'])
    c.contains('labels', '11 个核', 'O(N)', 'O(N³)', 'Cauchy', 'NaiveDE.stabilize')
    c.contains('article', 'SPARK-X', 'SpatialDE', 'NaiveDE.stabilize', 'X_in')


def domains_check(c, m):
    c.equal('BANKSY lambda examples 0.2 vs 0.8',
            [item['lambda_val'] for item in m['banksy_lambda_examples']],
            [0.2, 0.8])
    c.contains('labels', 'BayesSpace', 'STAGATE', 'GraphST', 'BANKSY', 'λ = 0.2', 'λ = 0.8')
    c.contains('article', 'BayesSpace', 'STAGATE', 'GraphST', '0.2', '0.8')


def paste_stitch_check(c, m):
    c.equal('PASTE default alpha=0.1 and PASTE2/STitch3D flags',
            [m['paste']['default_alpha'], m['paste']['balanced_assumption_flaw'],
             m['paste2']['handles_missing_tissue_regions'], m['stitch3d']['requires_slice_dist_micron']],
            [0.1, True, True, True])
    c.contains('labels', 'PASTE', 'PASTE2', 'STitch3D', 'α = 0.1', 'slice_dist_micron')
    c.contains('article', 'PASTE', 'PASTE2', 'STitch3D', 'alpha = 0.1', 'slice_dist_micron')


def wnn_math_check(c, m):
    w = m['worked_example']
    a_r, a_a = w['A_rna'], w['A_adt']
    s_r = min(200.0, max(0.0, a_r[0] / (a_r[1] + 1e-4)))
    s_a = min(200.0, max(0.0, a_a[0] / (a_a[1] + 1e-4)))
    w_r = math.exp(s_r) / (math.exp(s_r) + math.exp(s_a))
    w_a = 1.0 - w_r
    c.close('Seurat WNN worked softmax weight arithmetic (0.7310 vs 0.2690)',
            [w['w_rna'], w['w_adt']], [round(w_r, 4), round(w_a, 4)], abs_tol=1e-4)
    c.contains('labels', '0.7310', '0.2690', 'LSI_1', '2:40', 'wsnn')
    c.contains('article', '0.7310', '0.2690', 'LSI_1', '2:40', 'FindMultiModalNeighbors')


def latent_models_check(c, m):
    names = [item['name'] for item in m['models']]
    c.equal('Three joint latent integration frameworks', names, ['totalVI', 'MultiVI', 'GLUE'])
    c.contains('labels', 'totalVI', 'MultiVI', 'GLUE', 'protein_counts', 'check_graph')
    c.contains('article', 'totalVI', 'MultiVI', 'GLUE', 'get_protein_foreground_probability', 'check_graph')


def peak2gene_check(c, m):
    c.equal('ArchR 250kb vs Signac 500kb and Promoter leakage 2kb window',
            [m['peak2gene_tools']['archr']['maxDist_bp'], m['peak2gene_tools']['signac']['distance_bp'],
             m['promoter_leakage_window_kb'], m['fragments_format']['tn5_cut_shift']],
            [250_000, 500_000, 2, dict(plus=4, minus=-5)])
    c.contains('labels', 'readSupport', '+4 / -5 bp', '250 kb', '500 kb', 'TSS ± 2 kb')
    c.contains('article', 'readSupport', 'start + 4 bp', 'end - 5 bp', '250', 'LinkPeaks')


def commot_cellchat_check(c, m):
    c.equal('COMMOT 50um cutoff & CellChat v2 range defaults',
            [m['commot']['dis_thr_um'], m['cellchat_v2']['interaction_range_um'],
             m['cellchat_v2']['scale_distance'], m['cellchat_v2']['k_min'],
             m['cellchat_v2']['contact_range_single_cell_um'], m['cellchat_v2']['contact_range_visium_um']],
            [50, 250, 0.01, 10, 10, 100])
    c.contains('labels', '50 µm', '20 µm', '120 µm', '250 µm', '0.01', '10 vs 100 µm')
    c.contains('article', 'dis_thr', '20', '120', '250', 'scale.distance', 'contact.range')


def misty_check(c, m):
    r2 = m['example_r2']
    c.close('MISTy R2 gain 0.30 -> 0.45 (+0.15 / +15pp)',
            [r2['full_multiview'] - r2['intraview_only'], r2['gain_pct_points']],
            [r2['gain_r2'], 15])
    c.contains('labels', 'intraview', 'juxtaview', 'paraview', '0.30', '0.45', '+15 百分点')
    c.contains('article', 'intraview', 'juxtaview', 'paraview', '0.30', '0.45', '+15')


def nichecompass_check(c, m):
    c.equal('NicheCompass core validation pillars & TLS focus',
            [m['model'], 'TLS' in m['representative_niches'], len(m['validation_pillars'])],
            ['NicheCompass', True, 3])
    c.contains('labels', 'NicheCompass', 'TLS', 'CXCL13')
    c.contains('article', 'NicheCompass', 'TLS', 'CXCL13')


def proteomics_check(c, m):
    c.equal('CODEX resolutions & IMC linear spillover rules',
            [m['codex']['pixel_size_um_by_obj'], m['imc']['ablation_resolution_um'],
             m['imc']['must_apply_before_asinh'], m['imc']['distinct_from_spatial_cell_boundary_bleedover']],
            [{'10x': 1.0, '20x': 0.5, '40x': 0.25}, 1.0, True, True])
    c.contains('labels', '1.0 µm / px', '0.5 µm / px', '0.25 µm / px', 'compCytof', 'asinh')
    c.contains('article', '0.25', 'compCytof', 'asinh', 'nnls')


def metabolomics_check(c, m):
    c.equal('MALDI range, paired files, ion suppression & MSI 1-4 levels',
            [m['maldi_teaching_range_um'], m['cardinal_paired_files'],
             m['ion_suppression_not_removed_by_tic'], m['msi_levels'], m['metaspace_example_fdr']],
            [[20, 50], ['.imzML', '.ibd'], True, [1, 2, 3, 4], 0.10])
    c.contains('labels', '20–50 µm', '.imzML', '.ibd', 'Level 1', '10%')
    c.contains('article', '20–50', 'imzML', 'ibd', 'TIC', '10%')


def spatialdata_cohort_check(c, m):
    ex = m['cohort_pseudoreplication_example']
    total = ex['patients'] * ex['slides_per_patient'] * ex['spots_per_slide']
    c.equal('6 patients x 2 slides x 1000 spots = 12000 obs vs independent n=6 & 5 SpatialData slots',
            [total, ex['total_spot_observations'], ex['true_independent_n'], m['spatialdata']['elements']],
            [12_000, 12_000, 6, ['images', 'labels', 'points', 'shapes', 'tables']])
    c.contains('labels', 'SpatialData', 'images', 'labels', 'points', 'shapes', 'tables', '12,000', 'n=6')
    c.contains('article', 'OME-NGFF', '12{,}000', 'n = 6', 'Pseudobulk')


AUDITS = {
    '10-01-spatial-platforms-resolution-and-capture': platforms_check,
    '10-01-spot-deconvolution-rctd-and-cell2location': rctd_check,
    '10-01-tangram-mapping-and-binning-pitfalls': tangram_check,
    '10-02-cell-segmentation-and-bleedover-artifact': bleedover_check,
    '10-02-spatial-autocorrelation-moran-geary': moran_geary_check,
    '10-02-ripley-l-and-nhood-enrichment-caveats': ripley_check,
    '10-03-svg-detection-sparkx-vs-spatialde': svg_sparkx_check,
    '10-03-spatial-domains-mrf-gnn-banksy': domains_check,
    '10-03-slice-alignment-paste-and-stitch3d': paste_stitch_check,
    '10-04-seurat-wnn-modality-weights-math': wnn_math_check,
    '10-04-totalvi-multivi-and-glue-integration': latent_models_check,
    '10-04-atac-peak2gene-and-promoter-leakage': peak2gene_check,
    '10-05-spatial-ccc-commot-and-cellchatv2': commot_cellchat_check,
    '10-05-misty-multiview-spatial-attribution': misty_check,
    '10-05-tissue-niches-nichecompass-and-tls': nichecompass_check,
    '10-06-spatial-proteomics-codex-and-imc': proteomics_check,
    '10-06-spatial-metabolomics-maldi-and-spacem': metabolomics_check,
    '10-06-spatialdata-zarr-and-cohort-design': spatialdata_cohort_check,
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
            if kind == 'Image' and source in article_images and target.parent == OUT and target.match('10-*.svg'):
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
        topic_10_article_image_link_count=sum(map(len, embeds.values())),
        topic_10_article_images=embeds, topic_10_article_image_errors=embed_errors,
        broken_links=broken, checks=checks,
    )


def audit_figures(articles, preview_dir):
    rows = []
    paths = sorted(OUT.glob('10-*.svg'))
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
    with tempfile.TemporaryDirectory(prefix='spatial-figure-review-') as preview:
        figures = audit_figures(articles, Path(preview))
    markdown = audit_markdown(articles)
    geometry.write_json(OUT / 'spatial-figures-validation.json', figures)
    geometry.write_json(OUT / 'markdown-links-validation.json', markdown)

    summary = figures['summary']
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    print(f"Markdown: {markdown['markdown_files']} files, {markdown['internal_link_count']} internal links "
          f"({markdown['internal_image_count']} images), {markdown['broken_internal_link_count']} broken, "
          f"{markdown['topic_10_article_image_link_count']} Topic 10 article embeds.")
    failed = (
        figures['missing_figures'] or figures['unexpected_figures']
        or summary['scientific_figures_passed'] != summary['expected_svg_count']
        or summary['rendered_count'] != summary['expected_svg_count']
        or any(summary[key] for key in ISSUES)
        or markdown['broken_links'] or markdown['topic_10_article_image_errors']
        or markdown['topic_10_article_image_link_count'] != summary['expected_svg_count']
    )
    if failed:
        print('FAIL: see spatial-figures-validation.json and markdown-links-validation.json.')
        return 1
    print('PASS: all Topic 10 SVG checks and Wiki Markdown link checks passed.')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
