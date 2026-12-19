#!/usr/bin/env python3
"""Validate Topic 04 (Transcriptomics & Multi-omics) SVGs and all Wiki Markdown links.

Run with /usr/bin/python3 (PyGObject, librsvg/Pango, cairo) and pandoc.
Both JSON reports are written before returning a failing status for audit issues.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations
import json
import math
from pathlib import Path
import re
from statistics import median
import subprocess
import tempfile
from urllib.parse import unquote, urlsplit
import xml.etree.ElementTree as ET

from gi.repository import GLib

from plot_popgen_figures import ROOT
from sequencing_markdown_links import anchors, prose
import validate_popgen_figures as geometry

TOPIC = ROOT / '04-转录组与多组学定量'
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
        self.results.append(dict(check=name, passed=bool(passed), **details))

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


def tpm_cpm(c, m):
    lengths, reads = [1, 5, 2], [1000, 1000, 2000]
    total = sum(reads)
    cpm = [r / total * 1e6 for r in reads]
    rpk = [r / l for r, l in zip(reads, lengths)]
    tpm = [x / sum(rpk) * 1e6 for x in rpk]
    c.close('CPM and TPM outputs', m['cpm'] + m['tpm'] + [m['tpm_sum']], cpm + tpm + [1e6])
    counts = [[200, 100], [200, 100], [200, 100], [200, 500]]
    geom = [math.sqrt(a * b) for a, b in counts]
    ratios = [[a / g for (a, _), g in zip(counts, geom)], [b / g for (_, b), g in zip(counts, geom)]]
    sfs = [median(r) for r in ratios]
    norm = [[a / sfs[0], b / sfs[1]] for a, b in counts]
    c.close('median-of-ratios factors and restored 5x', m['size_factors'] + m['restored_fc'], sfs + [1, 1, 1, 5])
    c.close('normalized G4', norm[3], m['normalized'][3])
    c.contains('labels', '250,000', '454,545.5', '90,909.1', '1.4142', '0.7071', '707.11', '5 : 1', '5×')
    c.contains('article', '454,545.5', '90,909.1', '1.4142', '0.7071', '707.11')


def nb_dispersion(c, m):
    expected_vars = [100 + a * 100**2 for a in (0, 0.01, 0.1)]
    c.close('NB variances at mu=100', [row['variance_at_100'] for row in m['variance_series']], expected_vars)
    a = 0.1
    c.close('CV limits', [m['cv_at_10'], m['cv_at_1000'], m['cv_limit']],
            [math.sqrt(1/10 + a), math.sqrt(1/1000 + a), math.sqrt(a)])
    c.contains('labels', '200', '1,100', '0.447', '0.318', '0.316')
    c.contains('article', '0.447', '0.318', '0.316', '1,100')


def vst_pca(c, m):
    r1, r2 = m['row_zscores']
    c.close('identical row z-scores for 10/12 and 10000/20000', r1, r2)
    c.close('expected z-score values', r1, [-1 / math.sqrt(2), 1 / math.sqrt(2)])
    c.contains('labels', 'VST', 'blind = FALSE', 'PCA', 'Z-score')
    c.contains('article', 'blind = FALSE', 'removeBatchEffect', 'scale="row"')


def design_contrast(c, m):
    c.equal('paired vs independent variance', [m['var_paired'], m['var_independent']], [40, 200])
    c.equal('interaction LFCs', [m['female_lfc'], m['male_lfc'], m['interaction_lfc'], m['ratio_of_ratios']], [1, 2, 1, 2])
    c.close('male SE with and without covariance', [m['male_se'], m['se_ignoring_covariance']],
            [math.sqrt(0.04 + 0.09 + 2 * (-0.02)), math.sqrt(0.04 + 0.09)])
    c.contains('labels', '40', '200', '0.30', '0.361')
    c.contains('article', '40', '200', '0.30', '0.361')


def shrinkage_threshold(c, m):
    tau2, b = 1.0, 3.0
    ses = [2.0, 0.25]
    post_mean = [b * tau2 / (tau2 + s * s) for s in ses]
    post_sd = [math.sqrt(tau2 * s * s / (tau2 + s * s)) for s in ses]
    c.close('normal shrinkage posterior', m['normal_posterior_mean'] + m['normal_posterior_sd'], post_mean + post_sd)
    c.close('lfc 50 pct', [m['lfc_50pct']], [math.log2(1.5)])
    c.contains('labels', '0.60', '2.824', '0.894', '0.243', '0.585')
    c.contains('article', '0.60', '2.824', '0.894', '0.243', '0.585')


def ora_gsea(c, m):
    ora, gsea = m['ora'], m['gsea']
    p_exact = (math.comb(5, 3) * math.comb(15, 1) + math.comb(5, 4) * math.comb(15, 0)) / math.comb(20, 4)
    c.close('ORA exact p-value and enrichment', [ora['expected_overlap'], ora['enrichment_fold'], ora['p_value']],
            [1.0, 3.0, p_exact])
    c.equal('GSEA leading edge', gsea['leading_edge'], [1, 2])
    c.close('GSEA running scores', gsea['running_scores'], [1/3, 2/3, 7/15, 4/15, 1/15, 2/5, 1/5, 0.0])
    c.contains('labels', '0.0320', '0.667', '3.0')
    c.contains('article', '0.0320', '0.667', 'gseaParam = 0')


def qc_ambient(c, m):
    coords = m['synthetic_cells']['healthy'] + m['synthetic_cells']['damaged']
    genes, mts = zip(*coords)
    gm = median(genes)
    gd = 5 * 1.4826 * median(abs(x - gm) for x in genes)
    mm = median(mts)
    md = 3 * 1.4826 * median(abs(x - mm) for x in mts)
    c.close('QC MAD bounds', m['mad']['log10_ngenes'] + [m['mad']['mt_upper_percent']], [gm - gd, gm + gd, mm + md])
    c.equal('doublet scaling example', [m['doublet_example']['cells'], m['doublet_example']['percent']], [10000, 8])
    c.contains('labels', 'MAD', 'CellBender', 'scDblFinder / Scrublet')
    c.contains('article', '1.4826', '--soloFeatures GeneFull', '--include-introns=true')


def knn_snn(c, m):
    c.equal('4-point 1D positions', m['positions'], [0, 0.1, 3, 3.1])
    c.equal('kNN connected components k=1 vs k=2', [r['components'] for r in m['knn']], [2, 1])
    n2 = [{1, 2}, {0, 2}, {1, 3}, {1, 2}]
    expected_edges = {
        (0, 1): float(Fraction(len(n2[0] & n2[1]), len(n2[0] | n2[1]))),
        (0, 2): float(Fraction(len(n2[0] & n2[2]), len(n2[0] | n2[2]))),
        (1, 2): float(Fraction(len(n2[1] & n2[2]), len(n2[1] | n2[2]))),
        (1, 3): float(Fraction(len(n2[1] & n2[3]), len(n2[1] | n2[3]))),
        (2, 3): float(Fraction(len(n2[2] & n2[3]), len(n2[2] | n2[3]))),
    }
    actual_edges = {(e['source'], e['target']): e['weight'] for e in m['snn_edges']}
    c.equal('exact 5 SNN pairs present', sorted(actual_edges.keys()), sorted(expected_edges.keys()))
    for pair in sorted(expected_edges):
        c.close(f'SNN weight edge {pair}', [actual_edges[pair]], [expected_edges[pair]])
    c.close('central bridge 1-2 weight is 0 and others 1/3',
            [actual_edges[(1, 2)], actual_edges[(0, 1)], actual_edges[(0, 2)], actual_edges[(1, 3)], actual_edges[(2, 3)]],
            [0.0, 1/3, 1/3, 1/3, 1/3])
    c.contains('labels', '1/3', 'Leiden')
    c.contains('article', '0.0, 0.1, 3.0, 3.1', '1/3', '19')


def umap_integration(c, m):
    c.equal('umap 2d and integration count', [m['umap_dimensions'], len(m['integration_cases'])], [2, 3])
    c.contains('labels', 'UMAP', '过度整合')
    c.contains('article', 'UMAP', 'Harmony', 'scVI')


def pseudoreplication(c, m):
    c.close('pooled vs equal donor means',
            m['pooled_means'] + m['donor_equal_means'] + [m['pooled_fold']],
            [190 / 110, 460 / 110, 5.0, 5.0, (460 / 110) / (190 / 110)])
    c.equal('raw integer UMI requirement', m['raw_integer_umi'], True)
    c.contains('labels', '1.73', '4.18', '5.00', '2.42')
    c.contains('article', '1.73', '4.18', '5.00', '2.42', 'sparse.model.matrix')


def differential_abundance(c, m):
    c.close('closure proportions and +16.7 pp shift',
            m['proportions'][0] + m['proportions'][1] + [m['a_change_percentage_points']],
            [0.5, 0.5, 2/3, 1/3, (2/3 - 0.5) * 100])
    c.contains('labels', '66.7%', '33.3%', 'Milo', 'SpatialFDR')
    c.contains('article', '66.7%', '16.7', 'samples = "sample_id"', 'cell.sizes')


def trajectory_velocity(c, m):
    c.equal('trajectory orderings', m['orderings'], ['ABC', 'CBA'])
    c.check('shutoff phase wording corrected', '关闭转录后的相位' in c.labels and '转录关闭后衰减' not in c.labels,
            labels_excerpt='关闭转录后的相位')
    c.contains('article', '关闭转录后的衰减阶段', r'\frac{du}{dt}')


def epigenomics(c, m):
    c.close('methylation binomial SE 5x ratio',
            m['binomial_se'] + [m['se_ratio']],
            [math.sqrt(0.25 / 4), math.sqrt(0.25 / 100), 5.0])
    c.check('no methylKit beta-binomial mislabel in SVG', 'methylKit' not in c.labels)
    c.contains('labels', '0.25', '0.05', 'DSS Beta-binomial')
    c.contains('article', '0.25', '0.05', 'overdispersion="MN"', 'callDML(')


def proteomics_metabolomics(c, m):
    c.close('target-decoy and UV/Pareto deltas',
            [m['target_decoy']['ratio'], *m['sample_sd'], *m['endpoint_delta']['raw'], *m['endpoint_delta']['UV'], *m['endpoint_delta']['Pareto']],
            [0.02, 1.0, 100.0, 2.0, 200.0, 2.0, 2.0, 2.0, 20.0])
    c.contains('labels', 'PSM', 'MNAR', 'Pareto', 'OPLS-DA', 'dM/dt')
    c.contains('article', 'MNAR', 'Pareto', 'OPLS-DA', 'MSI')


def microbiome(c, m):
    c.close('CLR, Bray-Curtis, Aitchison',
            m['clr'][0] + m['clr'][1] + [m['bray_curtis'], m['aitchison']],
            [0.0, 0.0, math.log(2)/2, -math.log(2)/2, 1/6, math.sqrt(2)*math.log(2)/2])
    c.contains('labels', '+0.3466', '-0.3466', '1/6', 'betadisper')
    c.contains('article', '+0.3466', '-0.3466', '1/3', '1/12', 'stats::dist', 'group = "condition"')


def kinetics_pairing(c, m):
    c.close('steady state and reliability attenuation',
            [m['fold']['P_star'], m['rho_obs']],
            [1.0, math.sqrt(0.25 * 0.64)])
    c.contains('labels', '0.40', 'Multiome')
    c.contains('article', '0.40', 'Multiome', 'CITE-seq')


def mofa_integration(c, m):
    expected_rec = [[-2, -1, -3, 1], [0, 0, 0, 0], [2, 1, 3, -1]]
    c.equal('MOFA reconstruction and sign flip', m['reconstruction'], expected_rec)
    c.equal('flipped product invariant', [[zv * lv for lv in m['sign_flipped_loadings']] for zv in m['sign_flipped_z']], expected_rec)
    c.equal('negative covariance -6 example', [m['cov_example']['covariance'], m['block_variance_ratio']], [-6, 50])
    c.check('SVG clarifies scale_views does not equalize feature counts',
            'scale_views 仅按视图全局 SD 缩放，不抵消特征数差' in c.labels)
    c.contains('article', 'weight_views', 'samples_metadata(', 'data_opts$scale_views <- FALSE')


def diablo_roadmap(c, m):
    c.equal('leakage example and qpcr bounds', [m['leakage']['auc'], m['qpcr']['efficiency_percent']], [0.99, [90, 110]])
    c.check('no unconditional scale_views=TRUE on roadmap card', 'scale_views = TRUE' not in c.labels)
    c.contains('labels', '0.99', '90', '110', 'RT-qPCR')
    c.contains('article', '90%–110%', 'outer_preds[[k]]', '0.99')


AUDITS = {
    '04-01-tpm-cpm-and-composition-bias': tpm_cpm,
    '04-01-nb-dispersion-and-cv2': nb_dispersion,
    '04-01-vst-rlog-and-pca-traps': vst_pca,
    '04-02-design-matrix-and-interaction-contrast': design_contrast,
    '04-02-apeglm-shrinkage-and-lfc-threshold': shrinkage_threshold,
    '04-02-ora-background-and-gsea-walk': ora_gsea,
    '04-03-scrna-qc-ambient-and-doublets': qc_ambient,
    '04-03-knn-snn-and-leiden-resolution': knn_snn,
    '04-03-umap-geometry-and-batch-integration': umap_integration,
    '04-04-pseudoreplication-vs-pseudobulk': pseudoreplication,
    '04-04-differential-abundance-and-milo': differential_abundance,
    '04-04-trajectory-and-rna-velocity-traps': trajectory_velocity,
    '04-05-epigenomics-peaks-and-methylation-bb': epigenomics,
    '04-05-proteomics-fdr-missingness-and-metabolomics': proteomics_metabolomics,
    '04-05-microbiome-closure-clr-and-distances': microbiome,
    '04-06-multiomics-kinetics-and-pairing': kinetics_pairing,
    '04-06-early-mid-late-and-mofa-factors': mofa_integration,
    '04-06-diablo-leakage-and-omics-roadmap': diablo_roadmap,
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
            if kind == 'Image' and source in article_images and target.parent == OUT and target.match('04-*.svg'):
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
        topic_04_article_image_link_count=sum(map(len, embeds.values())),
        topic_04_article_images=embeds, topic_04_article_image_errors=embed_errors,
        broken_links=broken, checks=checks,
    )


def audit_figures(articles, preview_dir):
    rows = []
    paths = sorted(OUT.glob('04-*.svg'))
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
    with tempfile.TemporaryDirectory(prefix='omics-figure-review-') as preview:
        figures = audit_figures(articles, Path(preview))
    markdown = audit_markdown(articles)
    geometry.write_json(OUT / 'omics-figures-validation.json', figures)
    geometry.write_json(OUT / 'markdown-links-validation.json', markdown)

    summary = figures['summary']
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    print(f"Markdown: {markdown['markdown_files']} files, {markdown['internal_link_count']} internal links "
          f"({markdown['internal_image_count']} images), {markdown['broken_internal_link_count']} broken, "
          f"{markdown['topic_04_article_image_link_count']} Omics article embeds.")
    failed = (
        figures['missing_figures'] or figures['unexpected_figures']
        or summary['scientific_figures_passed'] != summary['expected_svg_count']
        or summary['rendered_count'] != summary['expected_svg_count']
        or any(summary[key] for key in ISSUES)
        or markdown['broken_links'] or markdown['topic_04_article_image_errors']
        or markdown['topic_04_article_image_link_count'] != summary['expected_svg_count']
    )
    if failed:
        print('FAIL: see omics-figures-validation.json and markdown-links-validation.json.')
        return 1
    print('PASS: all Topic 04 SVG checks and Wiki Markdown link checks passed.')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
