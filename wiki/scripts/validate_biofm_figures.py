#!/usr/bin/env python3
"""Validate Topic 11 (Biological Foundation Models & Transformers) SVGs and all Wiki Markdown links.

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

TOPIC = ROOT / '11-生物基础模型与Transformer应用'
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


def check_quadratic(c, m):
    fold = m['l2'] // m['l1']
    c.equal('Attention L=1024 -> L=16384 yields 16x length and 256x matrix growth',
            [fold, fold ** 2, m['l1'] ** 2, m['l2'] ** 2],
            [m['length_fold'], m['matrix_ratio'], m['entries_l1'], m['entries_l2']])
    c.contains('labels', '256×', '1,024', '16,384', 'FlashAttention', 'StripedHyena 2')
    c.contains('article', '256', '1,024', '16,384', 'FlashAttention', 'Hyena')


def check_tokenization(c, m):
    c.equal('6-mer compute compression 6^2 = 36x and 100% indel shift',
            [6 ** 2, m['dnabert2_params_m'], m['indel_6mer_shift_pct']],
            [m['kmer_6_attn_compute_reduction'], 117, 100])
    c.contains('labels', '6-mer', 'BPE', '117M', '36×', '100%')
    c.contains('article', '6-mer', 'BPE', '117M', '36', '100%')


def check_rope_lora(c, m):
    ex = m['lora_example']
    full_p = ex['dim'] ** 2
    lora_p = 2 * ex['dim'] * ex['rank']
    c.equal('LoRA r=8 on 4096x4096 matrix yields 65536 params and 256x compression',
            [full_p, lora_p, full_p // lora_p],
            [ex['full_params'], ex['lora_params'], ex['reduction_fold']])
    c.contains('labels', 'RoPE', 'ALiBi', '65,536', '256×', '16.78M')
    c.contains('article', 'RoPE', 'ALiBi', '65{,}536', '256', '16.78M')


def check_enformer_borzoi(c, m):
    c.equal('Enformer 196608/128/5313 and Borzoi 524288/32 parameters',
            [m['enformer']['input_bp'], m['enformer']['bin_bp'], m['enformer']['tracks'],
             m['borzoi']['input_bp'], m['borzoi']['bin_bp']],
            [196608, 128, 5313, 524288, 32])
    c.contains('labels', '196,608 bp', '128 bp', '5,313', '524,288 bp', '32 bp')
    c.contains('article', '196,608 bp', '128 bp', '5,313', '524,288 bp', '32 bp')


def check_eqtl_failure(c, m):
    c.equal('Sasse & Huang 2023 personal eQTL failure benchmark details',
            [m['baseline_benchmark'], len(m['critiques'])],
            ['PrediXcan linear eQTL model', 2])
    c.contains('labels', 'Sasse', 'Huang', 'PrediXcan', 'eQTL')
    c.contains('article', 'Sasse', 'Huang', 'PrediXcan', 'ROSMAP')


def check_dna_fms(c, m):
    c.equal('DNA FMs parameters and 1M context lengths',
            [m['models'][0]['max_params_b'], m['models'][1]['context_bp'], m['models'][2]['context_bp']],
            [2.5, 1_000_000, 1_000_000])
    c.contains('labels', '2.5B', 'Evo 2', '1,000,000 bp', 'AlphaGenome')
    c.contains('article', '2.5B', 'Evo 2', 'AlphaGenome', '1,000,000 bp')


def check_spliceai(c, m):
    sp = m['spliceai']
    c.equal('SpliceAI ±5000 nt = 10000 nt total context and Pangolin 4 tissues',
            [2 * sp['flank_each_side_nt'], sp['delta_thresholds'], len(m['pangolin']['tissues'])],
            [sp['total_context_nt'], [0.2, 0.5, 0.8], 4])
    c.contains('labels', '5,000 nt', '10,000 nt', 'Pangolin', '0.2', '0.5', '0.8')
    c.contains('article', '5,000 nt', '10,000 nt', 'Pangolin', '0.2', '0.5', '0.8')


def check_rna_entropy(c, m):
    c.close('RNA 2.00 bits vs Protein 4.32 bits and 6/16 = 37.5% random pairs',
            [math.log2(m['rna_alphabet']), round(math.log2(m['protein_alphabet']), 2), 6 / 16 * 100],
            [m['rna_entropy_bits'], m['protein_entropy_bits'], m['rna_random_pair_pct']])
    c.contains('labels', '2.00 bits', '4.32 bits', '37.5%', 'RiNALMo')
    c.contains('article', '2.00', '4.32', '37.5%', 'RiNALMo')


def check_splicing_vs_rmats(c, m):
    c.equal('rMATS & WASP comparison dimensions',
            [m['transcriptome_tools'], len(m['invisible_to_seq_models'])],
            [['rMATS', 'WASP_ASE'], 3])
    c.contains('labels', 'SpliceAI', 'rMATS', 'WASP', 'NMD')
    c.contains('article', 'SpliceAI', 'rMATS', 'WASP', 'NMD')


def check_scfm_encoding(c, m):
    c.equal('Geneformer 2048->4096 and scGPT 51 bins',
            [m['geneformer']['max_tokens_v1'], m['geneformer']['max_tokens_v2'], m['scgpt']['default_bins']],
            [2048, 4096, 51])
    c.contains('labels', '2,048', '4,096', '51', 'Genecorpus-30M')
    c.contains('article', '2,048', '4,096', '51', 'Genecorpus-30M')


def check_scfm_zeroshot(c, m):
    c.equal('Kedzierska 2025 benchmarked scGPT/Geneformer vs scVI/Harmony',
            [m['tested_zero_shot'], m['outperforming_light_baselines']],
            [['Geneformer', 'scGPT'], ['HVG + PCA + Harmony', 'scVI']])
    c.contains('labels', 'Kedzierska', 'scVI', 'Harmony', 'Boiarsky')
    c.contains('article', 'Kedzierska', 'scVI', 'Harmony', 'Boiarsky')


def check_perturbation_baseline(c, m):
    c.equal('Ahlmann-Eltze 2025 models & 95% unchanged invariant',
            [m['models_benchmarked'], m['unchanged_genes_typical_pct']],
            [['scGPT', 'Geneformer', 'scFoundation', 'GEARS'], 95])
    c.contains('labels', 'Ahlmann-Eltze', '95%', 'Pearson Δ', 'GEARS')
    c.contains('article', 'Ahlmann-Eltze', '95%', 'Pearson', 'GEARS')


def check_esm3(c, m):
    c.equal('ESM3 3 tracks & esmGFP generation example',
            [m['tracks'], m['example_generated_protein']],
            [['sequence', 'structure_VQVAE', 'function'], 'esmGFP'])
    c.contains('labels', 'ESM3', 'VQ-VAE', 'esmGFP', 'scRMSD')
    c.contains('article', 'ESM3', 'VQ-VAE', 'esmGFP', 'Science')


def check_molecular_lm(c, m):
    c.equal('SMILES fragility vs SELFIES 100% validity',
            [m['representations']['smiles_validity_guaranteed'],
             m['representations']['selfies_validity_guaranteed'],
             m['representations']['selfies_pct']],
            [False, True, 100])
    c.contains('labels', 'SMILES', 'SELFIES', '100%', 'ChemBERTa', 'MolFormer')
    c.contains('article', 'SMILES', 'SELFIES', '100%', 'ChemBERTa', 'MolFormer')


def check_pathology(c, m):
    c.equal('Pathology UNI/CONCH & BLEEP/HisToGene modules',
            [m['pathology_fms'], m['he_to_spatial_models']],
            [['UNI', 'CONCH'], ['HisToGene', 'BLEEP']])
    c.contains('labels', 'UNI', 'CONCH', 'BLEEP', 'HisToGene')
    c.contains('article', 'UNI', 'CONCH', 'BLEEP', 'HisToGene')


def check_leakage(c, m):
    c.equal('MMseqs2 <=30% protein identity cluster & Chr holdout rules',
            [m['mmseqs_threshold_pct'], m['split_policies']['dna']],
            [30, 'chromosome_holdout'])
    c.contains('labels', 'MMseqs2', '0.30', 'Chr8', 'Bemis–Murcko')
    c.contains('article', 'MMseqs2', '30%', 'chr8', 'Bemis–Murcko')


def check_attention(c, m):
    c.equal('Jain & Wallace 2019 title and 4-step attribution pipeline',
            [m['title'], len(m['recommended_attribution'])],
            ['Attention is not Explanation', 4])
    c.contains('labels', 'Jain & Wallace', '2019', 'Integrated Gradients', 'TF-MoDISco')
    c.contains('article', 'Jain', 'Wallace', 'Integrated Gradients', 'TF-MoDISco')


def check_calibration(c, m):
    c.equal('OOD calibration methods & LoRA active learning loop',
            [len(m['calibration_methods']), m['wet_lab_batch_example'], m['fine_tuning']],
            [3, [48, 96], 'LoRA'])
    c.contains('labels', 'Conformal Prediction', 'UCB', '48–96', 'LoRA')
    c.contains('article', 'Conformal Prediction', 'UCB', '48', '96', 'LoRA')


AUDITS = {
    '11-01-transformer-attention-and-quadratic-scaling': check_quadratic,
    '11-01-bio-tokenization-1mer-kmer-bpe-frameshift': check_tokenization,
    '11-01-positional-encoding-rope-and-lora-math': check_rope_lora,
    '11-02-enformer-and-borzoi-regulatory-windows': check_enformer_borzoi,
    '11-02-personal-genome-eqtl-sign-failure': check_eqtl_failure,
    '11-02-dna-foundation-models-nt-hyena-evo2': check_dna_fms,
    '11-03-spliceai-10kb-context-and-pangolin': check_spliceai,
    '11-03-rna-language-models-entropy-and-rinalmo': check_rna_entropy,
    '11-03-in-silico-splicing-vs-experimental-rmats': check_splicing_vs_rmats,
    '11-04-scfm-encoding-geneformer-rank-vs-scgpt-bins': check_scfm_encoding,
    '11-04-scfm-zeroshot-benchmark-vs-scvi-baselines': check_scfm_zeroshot,
    '11-04-perturbation-prediction-linear-baseline-reality': check_perturbation_baseline,
    '11-05-esm3-multimodal-protein-token-unification': check_esm3,
    '11-05-molecular-lm-smiles-vs-selfies-and-dti': check_molecular_lm,
    '11-05-pathology-fm-uni-conch-and-bleep-spatial': check_pathology,
    '11-06-data-leakage-mmseqs30-and-chr-holdout': check_leakage,
    '11-06-attention-not-explanation-and-saliency': check_attention,
    '11-06-calibration-uncertainty-and-active-learning': check_calibration,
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
            if kind == 'Image' and source in article_images and target.parent == OUT and target.match('11-*.svg'):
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
        topic_11_article_image_link_count=sum(map(len, embeds.values())),
        topic_11_article_images=embeds, topic_11_article_image_errors=embed_errors,
        broken_links=broken, checks=checks,
    )


def audit_figures(articles, preview_dir):
    rows = []
    paths = sorted(OUT.glob('11-*.svg'))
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
    with tempfile.TemporaryDirectory(prefix='biofm-figure-review-') as preview:
        figures = audit_figures(articles, Path(preview))
    markdown = audit_markdown(articles)
    geometry.write_json(OUT / 'biofm-figures-validation.json', figures)
    geometry.write_json(OUT / 'markdown-links-validation.json', markdown)

    summary = figures['summary']
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    print(f"Markdown: {markdown['markdown_files']} files, {markdown['internal_link_count']} internal links "
          f"({markdown['internal_image_count']} images), {markdown['broken_internal_link_count']} broken, "
          f"{markdown['topic_11_article_image_link_count']} Topic 11 article embeds.")
    failed = (
        figures['missing_figures'] or figures['unexpected_figures']
        or summary['scientific_figures_passed'] != summary['expected_svg_count']
        or summary['rendered_count'] != summary['expected_svg_count']
        or any(summary[key] for key in ISSUES)
        or markdown['broken_links'] or markdown['topic_11_article_image_errors']
        or markdown['topic_11_article_image_link_count'] != summary['expected_svg_count']
    )
    if failed:
        print('FAIL: see biofm-figures-validation.json and markdown-links-validation.json.')
        return 1
    print('PASS: all Topic 11 SVG checks and Wiki Markdown link checks passed.')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
