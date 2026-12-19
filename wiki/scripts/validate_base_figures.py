#!/usr/bin/env python3
"""Validate Topic 00 (Public Foundation) SVGs and all Wiki Markdown links.

Run with /usr/bin/python3 (PyGObject, librsvg/Pango, cairo) and pandoc.
Both JSON reports are written before returning a failing status for audit issues.
"""
from collections import Counter
from fractions import Fraction
import json
import math
from pathlib import Path
import re
from statistics import mean, stdev
import subprocess
import tempfile
from urllib.parse import unquote, urlsplit
import xml.etree.ElementTree as ET

from gi.repository import GLib

from plot_popgen_figures import ROOT
from sequencing_markdown_links import anchors, prose
import validate_popgen_figures as geometry

TOPIC = ROOT / '00-公共基座'
OUT = TOPIC / 'assets'
ISSUES = ('text_collisions', 'text_graphic_collisions', 'outside_canvas', 'graphics_outside_canvas')

ARTICLE_MAP = {
    '00-coordinate-0based-vs-1based': TOPIC / '格式与数据资源/基因组坐标体系与注释解析.md',
    '00-bedtools-intersect-and-sort-trap': TOPIC / '格式与数据资源/命令行文本流与区间运算_awk_samtools_bedtools.md',
    '00-sparse-matrix-csr-csc-and-chunking': TOPIC / '格式与数据资源/大矩阵二进制存储与列式工程_HDF5_Zarr_Parquet.md',
    '00-design-replication-and-power': TOPIC / '实验设计与统计基础/实验设计与生物学重复及统计功效.md',
    '00-testing-fdr-and-resampling': TOPIC / '实验设计与统计基础/假设检验与多重比较及重采样.md',
    '00-glm-roc-pr-and-leakage': TOPIC / '实验设计与统计基础/线性模型与分类评估及过拟合防线.md',
    '00-survival-censoring-and-mixed-deff': TOPIC / '实验设计与统计基础/成分数据_生存分析KM_Cox与线性混合效应模型.md',
    '00-pca-vs-umap-tsne-geometry-trap': TOPIC / '实验设计与统计基础/降维可视化几何_PCA_UMAP_tSNE与距离度量陷阱.md',
    '00-visualization-encoding-and-traps': TOPIC / '生信计算与工程规范/生信数据可视化与出版级制图规范.md',
    '00-hpc-slurm-memory-io-and-containers': TOPIC / '生信计算与工程规范/容器化Apptainer_Docker与HPC调度SLURM工程.md',
    '00-git-nextflow-and-pipeline-testing': TOPIC / '生信计算与工程规范/生信代码工程化Git版本控制、Nextflow与单元测试.md',
    '00-orthology-and-graph-formats': TOPIC / '格式与数据资源/跨物种直系同源映射与图格式GFA.md',
    '00-longitudinal-rrm-and-skew-norm': TOPIC / '实验设计与统计基础/纵向随机回归RRM、反应规范与极偏斜转录校正.md',
    '00-gpu-pipeline-and-leakage-audit': TOPIC / '生信计算与工程规范/GPU加速计算、深度学习数据管线与基准防泄漏.md',
}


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


def check_coordinates(c, m):
    for row in m['intervals']:
        a, b = row['one_based_closed']
        x, y = row['zero_based_half_open']
        c.equal('1-based vs 0-based length invariance', [b - a + 1, y - x, x - a, y - b],
                [row['length_bp'], row['length_bp'], -1, 0])
    c.equal('CDS phases for 100 and 102 bp', [(p['upstream_cds_bp'], p['phase']) for p in m['phases']],
            [(100, 2), (102, 0)])
    c.contains('labels', '[9, 10)', '[10, 10]', 'revcomp(E2) + revcomp(E1)', 'phase = (3 − 1) mod 3 = 2')
    c.contains('article', '100', '102', 'revcomp(E2) + revcomp(E1)', 'MANE Plus Clinical')


def check_design_power(c, m):
    ctrl, trt = m['control'], m['treatment']
    diffs = [b - a for a, b in zip(ctrl, trt)]
    sd_c, sd_t, sd_d = stdev(ctrl), stdev(trt), stdev(diffs)
    se_u = math.sqrt((sd_c ** 2 + sd_t ** 2) / 3)
    se_p = sd_d / math.sqrt(3)
    d_bar = mean(diffs)
    c.close('paired vs unpaired SD, SE, t',
            [sd_c, sd_t, sd_d, m['SE_unpaired'], m['t_unpaired'], m['SE_paired'], m['t_paired']],
            [4.0, 4.2, 0.2, se_u, d_bar / se_u, se_p, d_bar / se_p])
    pw = m['power']
    c.equal('power crosses 0.80 at n=24',
            [pw['first_integer_n_at_target'], pw['values'][pw['n_per_group'].index(23)] < 0.80 <= pw['values'][pw['n_per_group'].index(24)]],
            [24, True])
    c.contains('labels', '3.3486', '0.2986', '0.1155', '8.6603', '24')
    c.contains('article', '3.3486', '0.2986', '0.1155', '8.6603', '0.7550')


def check_testing_fdr(c, m):
    ps = [Fraction(str(p)) for p in m['p_raw']]
    n = len(ps)
    bonf = [min(Fraction(1), n * p) for p in ps]
    ratios = [min(Fraction(1), n * p / (i + 1)) for i, p in enumerate(ps)]
    bh = [min(ratios[i:]) for i in range(n)]
    c.close('Bonferroni & BH adjusted p-values', m['bonferroni_adjusted'] + m['bh_adjusted'],
            list(map(float, bonf + bh)))
    c.equal('Bonferroni rejects 1, BH rejects 3, MC perm p=1/1001',
            [m['bonferroni_rejected_ranks'], m['bh_rejected_ranks'], m['permutation']['p']],
            [[1], [1, 2, 3], 1 / 1001])
    c.contains('labels', '0.020', '0.030', '0.050', '1/1001')
    c.contains('article', '0.020', '0.030', '0.050', 'PRDS', 'split')


def check_glm_roc_pr(c, m):
    cm = m['confusion_matrix']
    tp, fp, fn, tn = cm['TP'], cm['FP'], cm['FN'], cm['TN']
    c.close('ROC & PR operating point',
            [m['TPR'], m['FPR'], m['specificity'], m['precision'], m['false_alert_fraction'], m['pr_random_auc']],
            [tp / (tp + fn), fp / (fp + tn), tn / (fp + tn), tp / (tp + fp), fp / (tp + fp), (tp + fn) / (tp + fp + fn + tn)])
    c.contains('labels', '90.0%', '4.14%', '95.86%', '18.0%', '82%')
    c.contains('article', '0.9000', '0.0414', '95.86%', '0.1800', '18.0%', 'clf__alpha')


def check_visualization(c, m):
    for gname, vals in m['groups'].items():
        c.equal(f'group {gname} n=8', len(vals), 8)
        c.close(f'group {gname} mean=5.0, sample_SD=2.0', [mean(vals), stdev(vals)], [5.0, 2.0])
    bc = m['bar_comparison']
    c.close('truncated Y axis 4x vs true 1/27', [bc['relative_difference'], bc['truncated_height_ratio']],
            [1 / 27, 4])
    c.contains('labels', '5.0', '2.0', '9.9', '3.7%', '4×', 'Viridis', 'Okabe–Ito')
    c.contains('article', '5.0', '2.0', '9.9', '3.70%', '4×', 'Viridis', 'Okabe–Ito')


def check_bedtools_sort(c, m):
    a0, a1 = m['interval_a']
    b0, b1 = m['interval_b']
    o0, o1 = m['overlap']
    ov = max(0, min(a1, b1) - max(a0, b0))
    c.equal('bedtools overlap length and fractions 0.20 vs 0.50',
            [ov, o1 - o0, ov / (a1 - a0), ov / (b1 - b0), m['decisions']],
            [m['overlap_bp'], m['overlap_bp'], m['frac_a'], m['frac_b'],
             dict(f_05=False, F_05=True, f_05_reciprocal=False)])
    c.contains('labels', '0.20', '0.50', '-f 0.5', '-F 0.5', '-r', 'LC_ALL=C')
    c.contains('article', '0.20', '0.50', '-sorted', 'LC_ALL=C')


def check_sparse_parquet(c, m):
    rows, cols = m['matrix_dims']
    total = rows * cols
    dense_gb = total * 8 / 1e9
    ratio = dense_gb * 1e3 / m['sparse_csr_approx_mb']
    c.close('Matrix sizing 100k x 20k -> 16 GB dense vs 800 MB sparse (20x)',
            [total, dense_gb, ratio],
            [m['total_entries'], m['dense_float64_gb'], m['compression_ratio_fold']])
    c.contains('labels', '16 GB', '800 MB', 'CSR', 'CSC', 'Parquet', 'DuckDB')
    c.contains('article', '16', '800 MB', 'CSR', 'CSC', 'Parquet', 'DuckDB')


def check_survival_deff(c, m):
    cl = m['clr_example']
    s1, s2 = cl['s1'], cl['s2']
    diff1 = math.log(s1[1] / s1[0])
    diff2 = math.log(s2[1] / s2[0])
    de = m['deff_example']
    deff = 1 + (de['m_per_cluster'] - 1) * de['icc']
    n_eff = round(de['nominal_n'] / deff, 1)
    c.close('CLR ln(2) invariance & Kish DEFF = 20.8 / N_eff = 28.8',
            [round(diff1, 4), round(diff2, 4), deff, n_eff],
            [cl['log_ratio_b_to_a'], cl['log_ratio_b_to_a'], de['deff'], de['effective_n']],
            )
    c.contains('labels', '0.6931', '90 天', '20.8', '28.8', 'cox.zph')
    c.contains('article', '0.6931', '20.8', '28.8', 'cox.zph')


def check_pca_umap(c, m):
    p = m['pca_scale_dominance']
    pc1_pct = round(p['var_f1'] / (p['var_f1'] + p['var_f2']) * 100, 2)
    c.close('Unscaled PCA variance dominance 100.0 / 100.01 = 99.99%',
            [p['unscaled_pc1_pct']], [pc1_pct])
    c.contains('labels', '99.99%', 'UMAP', 'Aitchison', '0.85')
    c.contains('article', '99.99%', 'UMAP', 'Aitchison', '0.85')


def check_hpc_slurm(c, m):
    ov = m['oversubscription_example']
    ec = m['exit_codes']
    c.equal('SLURM thread oversubscription 16x16=256 and OOM Exit 137 = 128+9',
            [ov['workers'] * ov['blas_threads'], 128 + ec['signal'], ec['timeout']],
            [ov['total_threads'], ec['oom'], 140])
    c.contains('labels', '256', 'Exit 137', '140', '--containall', 'OMP_NUM_THREADS=1')
    c.contains('article', '256', '137', '140', '--containall', 'OMP_NUM_THREADS=1')


def check_git_nextflow(c, m):
    ut = m['golden_unit_tests']
    c.equal('Nextflow copy safety & 0-based [9,10) -> 1-based [10,10]',
            [m['nextflow_publish_default'], m['nextflow_safe_mode'], ut['bed0'][0] + 1, ut['bed0'][1]],
            ['symlink', 'copy', ut['gff1'][0], ut['gff1'][1]])
    c.contains('labels', '.gitignore', '-resume', 'symlink', 'copy', 'pytest')
    c.contains('article', '.gitignore', '-resume', 'symlink', 'copy', 'pytest')


def check_orthology_gfa(c, m):
    c.equal('1-to-4 paralog expansion factor and GFA tags',
            [m['example_1to4_inflation'], len(m['gfa_tags'])], [4, 4])
    c.contains('labels', '1-to-many', 'GFA', 'rGFA', 'GAF', 'SR=0')
    c.contains('article', '1-to-many', 'GFA', 'rGFA', 'GAF', 'SR')


def check_longitudinal_rrm_skew(c, m):
    se = m['skew_example']
    c.close('Skew math 40 / 90 = 0.444 and log2(40/90) = -1.17',
            [round(se['active_other_pct'] / se['ctrl_other_pct'], 3),
             round(math.log2(se['active_other_pct'] / se['ctrl_other_pct']), 2)],
            [se['fake_fc'], se['fake_log2fc']])
    c.contains('labels', 'Legendre', '0.444×', 'ERCC', 'pe')
    c.contains('article', 'Legendre', '0.444×', '-1.17', 'ERCC', 'pe')


def check_gpu_leakage(c, m):
    c.equal('GPU training 8-9x inference, 16x->256x attention, MMseqs2 <=30%',
            [m['gpu_multiplier'], m['attention_blowup'], m['mmseqs_cutoff_pct']],
            [[8, 9], 256, 30])
    c.contains('labels', 'BF16', '8–9', '256×', 'MMseqs2', '30%')
    c.contains('article', 'BF16', '8–9', '256×', 'MMseqs2', '30%')


AUDITS = {
    '00-coordinate-0based-vs-1based': check_coordinates,
    '00-bedtools-intersect-and-sort-trap': check_bedtools_sort,
    '00-sparse-matrix-csr-csc-and-chunking': check_sparse_parquet,
    '00-design-replication-and-power': check_design_power,
    '00-testing-fdr-and-resampling': check_testing_fdr,
    '00-glm-roc-pr-and-leakage': check_glm_roc_pr,
    '00-survival-censoring-and-mixed-deff': check_survival_deff,
    '00-pca-vs-umap-tsne-geometry-trap': check_pca_umap,
    '00-visualization-encoding-and-traps': check_visualization,
    '00-hpc-slurm-memory-io-and-containers': check_hpc_slurm,
    '00-git-nextflow-and-pipeline-testing': check_git_nextflow,
    '00-orthology-and-graph-formats': check_orthology_gfa,
    '00-longitudinal-rrm-and-skew-norm': check_longitudinal_rrm_skew,
    '00-gpu-pipeline-and-leakage-audit': check_gpu_leakage,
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


def audit_markdown():
    files = sorted(ROOT.rglob('*.md'))
    nodes = {source: parse_markdown(source) for source in files}
    headings = {
        source: {node['c'][1][0] for node in doc if node['t'] == 'Header'}
        | anchors(prose(source.read_text(encoding='utf-8')))
        for source, doc in nodes.items()
    }
    checks, broken = [], []
    ignored_http = ignored_other_urls = 0
    article_images = {source: [] for source in ARTICLE_MAP.values()}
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
            if kind == 'Image' and source in article_images and target.parent == OUT and target.match('00-*.svg'):
                article_images[source].append(target_name)

    embed_errors, embeds = [], {}
    for stem, source in ARTICLE_MAP.items():
        expected = [str((OUT / f'{stem}.svg').relative_to(ROOT))]
        found = article_images[source]
        source_name = str(source.relative_to(ROOT))
        embeds[source_name] = found
        if Counter(found) != Counter(expected):
            embed_errors.append(dict(source=source_name, expected=expected, found=found))
    return dict(
        parser='Pandoc CommonMark X', markdown_files=len(files), internal_link_count=len(checks),
        internal_image_count=sum(row['kind'] == 'image' for row in checks),
        fragment_link_count=sum(bool(row['fragment']) for row in checks),
        ignored_http_links=ignored_http, ignored_other_urls=ignored_other_urls,
        valid_internal_link_count=len(checks) - len(broken), broken_internal_link_count=len(broken),
        topic_00_article_image_link_count=sum(map(len, embeds.values())),
        topic_00_article_images=embeds, topic_00_article_image_errors=embed_errors,
        broken_links=broken, checks=checks,
    )


def audit_figures(preview_dir):
    rows = []
    paths = sorted(OUT.glob('00-*.svg'))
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
            article = ARTICLE_MAP[path.stem]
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
    with tempfile.TemporaryDirectory(prefix='base-figure-review-') as preview:
        figures = audit_figures(Path(preview))
    markdown = audit_markdown()
    geometry.write_json(OUT / 'base-figures-validation.json', figures)
    geometry.write_json(OUT / 'markdown-links-validation.json', markdown)

    summary = figures['summary']
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    print(f"Markdown: {markdown['markdown_files']} files, {markdown['internal_link_count']} internal links "
          f"({markdown['internal_image_count']} images), {markdown['broken_internal_link_count']} broken, "
          f"{markdown['topic_00_article_image_link_count']} Base article embeds.")
    failed = (
        figures['missing_figures'] or figures['unexpected_figures']
        or summary['scientific_figures_passed'] != summary['expected_svg_count']
        or summary['rendered_count'] != summary['expected_svg_count']
        or any(summary[key] for key in ISSUES)
        or markdown['broken_links'] or markdown['topic_00_article_image_errors']
        or markdown['topic_00_article_image_link_count'] != summary['expected_svg_count']
    )
    if failed:
        print('FAIL: see base-figures-validation.json and markdown-links-validation.json.')
        return 1
    print('PASS: all Topic 00 SVG checks and Wiki Markdown link checks passed.')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
