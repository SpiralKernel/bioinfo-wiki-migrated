#!/usr/bin/env python3
"""Validate Topic 14 (Epigenomics & 3D Chromatin Architecture) SVGs and all Wiki Markdown links.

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

TOPIC = ROOT / '14-表观基因组与三维染色质架构'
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


def check_tn5_shift(c, m):
    c.equal('Tn5 9 bp stagger and +4 / -5 shift centering',
            [m['tn5_stagger_bp'], m['plus_strand_shift_bp'], m['minus_strand_shift_bp']],
            [9, 4, -5])
    c.contains('labels', '9 bp', '+4 bp', '-5 bp', '--shift -100', '--extsize 200')
    c.contains('article', '9 bp', '+4 bp', '-5 bp', '--shift -100', '--extsize 200')


def check_nucleosome(c, m):
    c.equal('NFR <100 bp, mono ~180-200 bp, di ~380-400 bp',
            [m['nfr_lt_bp'], m['mononucleosome_bp'], m['dinucleosome_bp']],
            [100, [180, 200], [380, 400]])
    c.contains('labels', '< 100 bp', '180–200 bp', '380–400 bp', 'NFR')
    c.contains('article', '< 100 bp', '180–200 bp', '380–400 bp', 'NFR')


def check_encode_qc(c, m):
    t = m['tss_thresholds']
    c.equal('ENCODE TSS <5 fail, >7 pass, >10 ideal; FRiP >0.2',
            [t['fail_lt'], t['acceptable_gt'], t['ideal_gt'], m['frip_gt']],
            [5, 7, 10, 0.2])
    c.contains('labels', 'TSS Enrichment', '< 5', '> 7', '> 10', '0.2', 'chrM')
    c.contains('article', 'TSS Enrichment', '< 5', '> 7', '> 10', '0.2', 'chrM')


def check_chip_cuttag(c, m):
    c.equal('ChIP-seq vs CUT&RUN vs CUT&Tag (Kaya-Okur 2019)',
            [m['methods'], m['cuttag_ref']],
            [['ChIP-seq', 'CUT&RUN (pA-MNase)', 'CUT&Tag (pA-Tn5)'], 'Kaya-Okur et al., Nat Commun 2019'])
    c.contains('labels', 'CUT&Tag', 'CUT&RUN', 'pA-Tn5', 'pA-MNase', 'Kaya-Okur')
    c.contains('article', 'CUT&Tag', 'CUT&RUN', 'pA-Tn5', 'pA-MNase', 'Kaya-Okur')


def check_spikein(c, m):
    c.equal('1-5% E. coli carry-over DNA & 80% global depletion example',
            [m['ecoli_carryover_pct'], m['global_depletion_example_pct']],
            [[1, 5], 80])
    c.contains('labels', '1%–5%', 'E. coli', 'CPM', '80%')
    c.contains('article', '1%–5%', 'E. coli', 'CPM', '80%')


def check_seacr(c, m):
    c.equal('SEACR sparse peak caller with IgG & Blacklist',
            [m['peak_caller'], len(m['safeguards'])], ['SEACR', 3])
    c.contains('labels', 'SEACR', 'MACS2', 'IgG', 'Blacklist')
    c.contains('article', 'SEACR', 'MACS2', 'IgG', 'Blacklist')


def check_wgbs_emseq(c, m):
    c.equal('WGBS 100 ng-1 ug vs EM-seq 10 pg-10 ng (TET2 + APOBEC3A)',
            [m['wgbs_input'], m['emseq_input'], m['emseq_enzymes']],
            ['100 ng - 1 ug', '10 pg - 10 ng', ['TET2 (protection)', 'APOBEC3A (deamination)']])
    c.contains('labels', 'TET2', 'APOBEC3A', '10 pg', '100 ng', 'cfDNA')
    c.contains('article', 'TET2', 'APOBEC3A', '10 pg', '100 ng', 'cfDNA')


def check_bismark(c, m):
    c.equal('Bismark >=99% conversion & cannot split 5mC vs 5hmC',
            [m['aligners'], m['min_conversion_rate_pct'], m['cannot_distinguish']],
            [['Bismark', 'bwa-meth'], 99, ['5mC', '5hmC']])
    c.contains('labels', 'Bismark', '99%', 'λ-DNA', '5mC', '5hmC')
    c.contains('article', 'Bismark', '99%', 'λ-DNA', '5mC', '5hmC')


def check_dmr_dss(c, m):
    c.equal('DSS hierarchical Beta-Binomial min 3 CpGs, delta_beta 0.20',
            [m['dmr_filters']['min_cpgs'], m['dmr_filters']['min_delta_beta']], [3, 0.20])
    c.contains('labels', 'DSS', 'bsseq', 'β-二项', '2×')
    c.contains('article', 'DSS', 'bsseq', 'β-二项', '2×')


def check_hic_formats(c, m):
    c.equal('Micro-C 150 bp, cis 60-75%, Cooler & Juicer formats',
            [m['microc_resolution_bp'], m['cis_ratio_threshold_pct'], len(m['formats'])],
            [150, [60, 75], 2])
    c.contains('labels', '150 bp', '60%–75%', 'Cooler', 'Juicer', 'Pairtools')
    c.contains('article', '150 bp', '60%–75%', 'Cooler', 'Juicer', 'Pairtools')


def check_ice_ps(c, m):
    c.equal('ICE & KR matrix balancing and O/E P(s) scaling',
            [len(m['balancing_methods']), m['scaling_law']], [2, 'P(s) ~ s^-1 (fractal globule)'])
    c.contains('labels', 'ICE', 'KR', 'P(s)', 'O/E')
    c.contains('article', 'ICE', 'KR', 'P(s)', 'O/E')


def check_ab_pc1(c, m):
    c.equal('A/B compartment bin 100-500 kb & phasing PC1 sign',
            [m['compartment_bin_kb'], len(m['compartments'])], [[100, 500], 2])
    c.contains('labels', 'PC1', '100 kb', 'H3K27ac', 'H3K9me3')
    c.contains('article', 'PC1', '100 kb', 'H3K27ac', 'H3K9me3')


def check_tad_insulation(c, m):
    c.equal('TAD 100 kb - 2 Mb & Insulation Score minima',
            [m['tad_size_range'], m['boundary_metric']], [['100 kb', '2 Mb'], 'Insulation Score local minima'])
    c.contains('labels', 'TAD', '100 kb', '2 Mb', 'Insulation Score', 'Enhancer Hijacking')
    c.contains('article', 'TAD', '100 kb', '2 Mb', 'Insulation Score', 'enhancer hijacking')


def check_ctcf_mustache(c, m):
    c.equal('Chromatin loop 10-300 kb, Convergent CTCF, HiCCUPS vs Mustache',
            [m['loop_size_kb'], m['callers']], [[10, 300], ['HiCCUPS', 'Mustache']])
    c.contains('labels', '10–300 kb', 'CTCF', 'Cohesin', 'HiCCUPS', 'Mustache')
    c.contains('article', '10–300 kb', 'CTCF', 'Cohesin', 'HiCCUPS', 'Mustache')


def check_abc_model(c, m):
    c.equal('ABC model 5 Mb window, cutoff >= 0.02 (Fulco 2019)',
            [m['window_mb'], m['recommended_cutoff'], m['reference']],
            [5, 0.02, 'Fulco et al., Nat Genet 2019'])
    c.contains('labels', 'ABC', '5 Mb', '0.02', 'H3K27ac')
    c.contains('article', 'ABC', '5 Mb', '0.02', 'H3K27ac')


def check_scatac_lsi(c, m):
    c.equal('scATAC 95-99% sparsity, 3000-15000 frags, LSI_1 depth bias',
            [m['sparsity_pct'], m['fragments_per_cell'], m['lsi1_depth_corr_example']],
            [[95, 99], [3000, 15000], 0.93])
    c.contains('labels', '95%–99%', 'TF-IDF', 'LSI_1', '0.85–0.98')
    c.contains('article', '95%–99%', 'TF-IDF', 'LSI_1', '0.85–0.98')


def check_archr_snapatac2(c, m):
    c.equal('500 bp bin, ArchR vs SnapATAC2 million-cell scale',
            [m['bin_size_bp'], len(m['engines']), m['scale_cells_million']], [500, 2, 1])
    c.contains('labels', '500 bp', 'ArchR', 'SnapATAC2', 'Iterative LSI', '.h5ad')
    c.contains('article', '500 bp', 'ArchR', 'SnapATAC2', 'Iterative LSI', '.h5ad')


def check_amulet_genescore(c, m):
    c.equal('Diploid max 2 copies, AMULET overlap > 2, Gene Activity Score',
            [m['diploid_max_copies'], m['amulet_overlap_gt'], len(m['downstream_tools'])], [2, 2, 3])
    c.contains('labels', 'AMULET', '>2 个', 'Gene Activity Score', 'chromVAR')
    c.contains('article', 'AMULET', 'Gene Activity Score', 'chromVAR', '2')


AUDITS = {
    '14-01-atac-tn5-9bp-shift': check_tn5_shift,
    '14-01-atac-nucleosome-periodicity': check_nucleosome,
    '14-01-encode-atac-qc-frip-tss': check_encode_qc,
    '14-02-chip-cutrun-cuttag-comparison': check_chip_cuttag,
    '14-02-cuttag-ecoli-spikein-norm': check_spikein,
    '14-02-seacr-sparse-peaks-and-input': check_seacr,
    '14-03-wgbs-bisulfite-vs-emseq': check_wgbs_emseq,
    '14-03-bismark-conversion-and-5hmc': check_bismark,
    '14-03-dmr-beta-binomial-dss': check_dmr_dss,
    '14-04-hic-workflow-cooler-juicer': check_hic_formats,
    '14-04-ice-kr-normalization-ps': check_ice_ps,
    '14-04-ab-compartments-pc1-sign': check_ab_pc1,
    '14-05-tad-insulation-score': check_tad_insulation,
    '14-05-ctcf-convergent-loop-mustache': check_ctcf_mustache,
    '14-05-abc-enhancer-target-model': check_abc_model,
    '14-06-scatac-sparsity-tfidf-lsi': check_scatac_lsi,
    '14-06-archr-vs-snapatac2': check_archr_snapatac2,
    '14-06-amulet-doublets-and-gene-score': check_amulet_genescore,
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
                topic14_image_embeds=embeds, broken_links=broken, checks=checks)


def run():
    OUT.mkdir(parents=True, exist_ok=True)
    articles = {}
    for ch in TOPIC.glob('0[1-6]-*.md'):
        txt = ch.read_text(encoding='utf-8')
        for m in re.finditer(r'assets/(14-[^)]+?)\.svg', txt):
            articles[m.group(1)] = txt

    svgs = sorted(OUT.glob('14-*.svg'))
    expected = sorted(AUDITS)
    actual = [p.stem for p in svgs]
    missing = [name for name in expected if name not in actual]
    unexpected = [name for name in actual if name not in expected]
    previews = Path(tempfile.mkdtemp(prefix='epi3d-svg-audit-'))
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
    (OUT / 'epi3d-figures-validation.json').write_text(
        json.dumps(dict(renderer='librsvg / Pango (fc-match=Noto Sans CJK SC)', summary=summary,
                        missing_figures=missing, unexpected_figures=unexpected, checks=results),
                   ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    md = audit_markdown(ROOT)
    (OUT / 'markdown-links-validation.json').write_text(json.dumps(md, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')

    print(json.dumps(summary, ensure_ascii=False, indent=2))
    print(f"Markdown: {md['markdown_files']} files, {md['internal_link_count']} internal links "
          f"({md['image_embed_count']} images), {len(md['broken_links'])} broken, "
          f"{md['topic14_image_embeds']} Topic 14 article embeds.")
    ok = (not missing and not unexpected and summary['scientific_figures_passed'] == len(expected)
          and summary['audit_error_count'] == 0 and all(summary[k] == 0 for k in ISSUES)
          and not md['broken_links'] and md['topic14_image_embeds'] == len(expected))
    print('PASS: all Topic 14 SVG checks and Wiki Markdown link checks passed.' if ok
          else 'FAIL: see epi3d-figures-validation.json and markdown-links-validation.json.')
    return 0 if ok else 1


if __name__ == '__main__':
    raise SystemExit(run())
