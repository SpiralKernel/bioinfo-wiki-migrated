#!/usr/bin/env python3
"""Validate Topic 21 (Cancer Somatic Genomics & Precision Oncology) SVGs and all Wiki Markdown links.

Run with /usr/bin/python3 (PyGObject, librsvg/Pango, cairo) and pandoc.
"""
import json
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

TOPIC = ROOT / '21-肿瘤体细胞基因组与精准肿瘤'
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


def check_mutect2_contam(c, m):
    c.equal('Mutect2 (Cibulskis 2013) 1-5% VAF, 1-2% contam trap',
            [m['mutect_ref'], m['low_vaf_pct'], m['contamination_trap_pct']],
            ['Cibulskis et al., Nat Biotechnol 2013', [1, 5], [1, 2]])
    c.contains('labels', 'Mutect2', 'TLOD', 'CalculateContamination', 'CrosscheckFingerprints')
    c.contains('article', 'Mutect2', 'TLOD', 'CalculateContamination', 'CrosscheckFingerprints')


def check_ffpe(c, m):
    c.equal('Costello 2013 8-oxoG C>A, FFPE C>T, LearnReadOrientationModel',
            [m['artifact_ref'], m['ffpe_signature'], m['oxog_signature'], m['filter_step']],
            ['Costello et al., Nucleic Acids Res 2013', 'C>T / G>A', 'C>A / G>T', 'LearnReadOrientationModel'])
    c.contains('labels', 'FFPE', '8-oxoG', 'F1R2', 'F2R1', 'LearnReadOrientationModel')
    c.contains('article', 'FFPE', '8-oxoG', 'F1R2', 'F2R1', 'LearnReadOrientationModel')


def check_pon(c, m):
    c.equal('PoN >= 40 normals, gnomAD 1e-4 to 1e-3',
            [m['pon_min_samples'], m['gnomad_af_bounds'], m['tumor_only_risk']],
            [40, [1e-4, 1e-3], 'Private germline SNPs & TMB inflation'])
    c.contains('labels', 'Panel of Normals', '40', 'Tumor-Only', 'gnomAD', 'TMB')
    c.contains('article', 'Panel of Normals', '40', 'Tumor-Only', 'gnomAD', 'TMB')


def check_ascat_purple(c, m):
    c.equal('ASCAT (Van Loo 2010), min purity 15-20%, cnLOH 2+0',
            [m['ascat_ref'], m['min_reliable_purity_pct'], m['cnloh_state']],
            ['Van Loo et al., PNAS 2010', [15, 20], '2+0'])
    c.contains('labels', 'ASCAT', 'PURPLE', 'BAF', 'LogR', 'GRIDSS')
    c.contains('article', 'ASCAT', 'PURPLE', 'BAF', 'LogR', 'GRIDSS')


def check_vaf_ccf(c, m):
    c.equal('Example purity 0.40 -> VAF 0.20 when CCF 1.0, clonal 0.8-1.0',
            [m['example_purity'], m['example_vaf'], m['example_ccf'], m['clonal_cutoff']],
            [0.40, 0.20, 1.0, [0.8, 1.0]])
    c.contains('labels', 'CCF', 'VAF', '0.20', 'WGD', 'Multiplicity')
    c.contains('article', 'CCF', 'VAF', '0.20', 'WGD', 'Multiplicity')


def check_pyclone(c, m):
    c.equal('PyClone-VI (Gillis & Roth 2020) Variational Inference',
            [m['pyclone_vi_ref'], m['inference_engine'], m['multi_region_guards']],
            ['Gillis & Roth, BMC Bioinformatics 2020', 'Variational Inference (VI)', 'Illusion of Clonal Dominance'])
    c.contains('labels', 'PyClone-VI', 'Clonal', 'Subclonal', 'TRACERx')
    c.contains('article', 'PyClone-VI', 'Clonal', 'Subclonal', 'TRACERx')


def check_cosmic(c, m):
    c.equal('COSMIC (Alexandrov 2020) 96 SBS / 78 DBS / 83 ID',
            [m['cosmic_ref'], m['sbs_channels'], m['dbs_channels'], m['id_channels']],
            ['Alexandrov et al., Nature 2020', 96, 78, 83])
    c.contains('labels', 'SBS-96', 'DBS-78', 'ID-83', 'CC>TT', 'ID6')
    c.contains('article', 'SBS-96', 'DBS-78', 'ID-83', 'CC>TT', 'ID6')


def check_sigprofiler(c, m):
    c.equal('SigProfilerExtractor (Islam 2022) NMF min cosine 0.85',
            [m['sigprofiler_ref'], m['decomposition'], m['min_cosine_refit']],
            ['Islam et al., Cell Genomics 2022', 'V = W x H (NMF)', 0.85])
    c.contains('labels', 'SigProfilerExtractor', 'NMF', 'Refitting', 'SigProfilerAssignment')
    c.contains('article', 'SigProfilerExtractor', 'NMF', 'Refitting', 'SigProfilerAssignment')


def check_signatures(c, m):
    c.equal('SBS1/5 clocks, TpCpW APOBEC, SBS3/ID6 BRCAness, POLE > 100',
            [m['clock_sigs'], m['apobec_motif'], m['brcaness_sigs'], m['pole_tmb_gt_mut_mb']],
            [['SBS1', 'SBS5'], 'TpCpW', ['SBS3', 'ID6'], 100])
    c.contains('labels', 'SBS1', 'APOBEC', 'Kataegis', 'POLE', 'BRCAness')
    c.contains('article', 'SBS1', 'APOBEC', 'Kataegis', 'POLE', 'BRCAness')


def check_shatterseek(c, m):
    c.equal('ShatterSeek (Cortes-Ciriano 2020) 2 states, 7-10 segs, 25% balance',
            [m['shatterseek_ref'], m['oscillating_states'], m['min_oscillating_segments'], m['sv_orientation_balance_pct']],
            ['Cortes-Ciriano et al., Nat Genetics 2020', 2, [7, 10], 25])
    c.contains('labels', 'Chromothripsis', 'ShatterSeek', '25%', '7–10')
    c.contains('article', 'Chromothripsis', 'ShatterSeek', '25%', '7–10')


def check_ecdna(c, m):
    c.equal('AmpliconArchitect (Deshpande 2019) >100-500 ecDNA copies',
            [m['amplicon_ref'], m['ecdna_copy_surge'], m['graph_type']],
            ['Deshpande et al., Nat Commun 2019', [100, 500], 'Copy-Number-Aware Breakpoint Graph'])
    c.contains('labels', 'ecDNA', 'AmpliconArchitect', 'HSR', 'Enhancer Hijacking')
    c.contains('article', 'ecDNA', 'AmpliconArchitect', 'HSR', 'Enhancer Hijacking')


def check_bfb(c, m):
    c.equal('BFB 16->8->4->2 ladder, fold-back < 20 kb, WGS 30-60x',
            [m['bfb_ladder'], m['foldback_gap_kb'], m['min_wgs_depth_x']],
            [[16, 8, 4, 2], 20, [30, 60]])
    c.contains('labels', 'BFB', 'Fold-back', '20 kb', 'AmpliconClassifier')
    c.contains('article', 'BFB', 'Fold-back', '20 kb', '30–60×')


def check_tmb(c, m):
    c.equal('FDA >= 10 mut/Mb, min panel 1.0-1.5 Mb',
            [m['fda_cutoff_mut_mb'], m['min_panel_mb'], len(m['key_confounders'])],
            [10, [1.0, 1.5], 3])
    c.contains('labels', 'TMB', '10 mut/Mb', '1.0–1.5 Mb', 'FoundationOneCDx')
    c.contains('article', 'TMB', '10 mut/Mb', '1.0–1.5 Mb', 'FoundationOneCDx')


def check_msi(c, m):
    c.equal('MSIsensor (Niu 2014) WES 3.5%, panel 10-20%, ideal 10-25 bp',
            [m['msisensor_ref'], m['wes_cutoff_pct'], m['panel_cutoff_pct'], m['ideal_locus_len_bp']],
            ['Niu et al., Bioinformatics 2014', 3.5, [10, 20], [10, 25]])
    c.contains('labels', 'MSIsensor', 'dMMR', 'MSI-H', '3.5%', '10–25 bp')
    c.contains('article', 'MSIsensor', 'dMMR', 'MSI-H', '3.5%', '10–25 bp')


def check_hrd(c, m):
    c.equal('HRDetect (Davies 2017) >= 0.7 & HRD score >= 42 (LOH/TAI/LST)',
            [m['hrdetect_ref'], m['hrd_score_cutoff'], m['hrdetect_prob_cutoff'], m['scars']],
            ['Davies et al., Nat Med 2017', 42, 0.7, ['HRD-LOH (>15 Mb)', 'TAI', 'LST (>=10 Mb)']])
    c.contains('labels', 'HRDetect', '42', 'TAI', 'LST', 'Reversion')
    c.contains('article', 'HRDetect', '42', 'TAI', 'LST', 'Reversion')


def check_cfdna(c, m):
    c.equal('cfDNA 167 bp vs ctDNA 135-150 bp & Matched WBC CHIP guard',
            [m['wbc_peak_bp'], m['ctdna_peak_range_bp'], m['chip_genes'], m['required_control']],
            [167, [135, 150], ['DNMT3A', 'TET2', 'ASXL1', 'TP53'], 'Matched Buffy Coat WBCs'])
    c.contains('labels', '167 bp', '135–150 bp', 'CHIP', 'Buffy Coat')
    c.contains('article', '167 bp', '135–150 bp', 'CHIP', 'Buffy Coat')


def check_duplex(c, m):
    c.equal('Duplex UMI (Schmitt 2012) < 1e-5 to 1e-6 & 0.01% VAF MRD',
            [m['duplex_ref'], m['error_floor_dcs'], m['ultralow_vaf_target_pct']],
            ['Schmitt et al., PNAS 2012', '< 1e-5 to 1e-6', 0.01])
    c.contains('labels', 'Duplex', 'SSCS', 'MRD', '0.01%')
    c.contains('article', 'Duplex', 'SSCS', 'MRD', '0.01%')


def check_ichorcna(c, m):
    c.equal('ichorCNA (Adalsteinsson 2017) 0.1x ULP-WGS 1 Mb TFx >= 3%',
            [m['ichorcna_ref'], m['ulp_wgs_depth_x'], m['bin_size_mb'], m['reliable_tfx_lod_pct']],
            ['Adalsteinsson et al., Nat Commun 2017', 0.1, 1, 3])
    c.contains('labels', 'ichorCNA', '0.1×', '1 Mb', 'HMM', '3%')
    c.contains('article', 'ichorCNA', '0.1×', '1 Mb', 'HMM', '3%')


AUDITS = {
    '21-01-mutect2-somatic-vs-germline-contamination': check_mutect2_contam,
    '21-01-ffpe-deamination-8oxog-orientation-bias': check_ffpe,
    '21-01-panel-of-normals-and-tumor-only-traps': check_pon,
    '21-02-ascat-purple-purity-ploidy-baf-logr': check_ascat_purple,
    '21-02-vaf-to-ccf-copynumber-correction': check_vaf_ccf,
    '21-02-pyclone-vi-subclonal-reconstruction': check_pyclone,
    '21-03-cosmic-96-trinucleotide-sbs-framework': check_cosmic,
    '21-03-sigprofiler-nmf-denovo-vs-refitting': check_sigprofiler,
    '21-03-endogenous-apobec-mmr-vs-exogenous-uv': check_signatures,
    '21-04-chromothripsis-shatterseek-cn-oscillation': check_shatterseek,
    '21-04-ecdna-ampliconarchitect-oncogene-hubs': check_ecdna,
    '21-04-sv-breakpoint-complex-rearrangement-bfb': check_bfb,
    '21-05-tmb-wes-vs-panel-ffpe-calibration': check_tmb,
    '21-05-msisensor-dmmr-microsatellite-instability': check_msi,
    '21-05-hrd-loh-tai-lst-and-hrdetect-brcaness': check_hrd,
    '21-06-cfdna-fragmentomics-167bp-vs-145bp': check_cfdna,
    '21-06-duplex-umi-error-suppression-ultralow-vaf': check_duplex,
    '21-06-ichorcna-ulpwgs-tumor-fraction-monitoring': check_ichorcna,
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
                topic21_image_embeds=embeds, broken_links=broken, checks=checks)


def run():
    OUT.mkdir(parents=True, exist_ok=True)
    articles = {}
    for ch in TOPIC.glob('0[1-6]-*.md'):
        txt = ch.read_text(encoding='utf-8')
        for m in re.finditer(r'assets/(21-[^)]+?)\.svg', txt):
            articles[m.group(1)] = txt

    svgs = sorted(OUT.glob('21-*.svg'))
    expected = sorted(AUDITS)
    actual = [p.stem for p in svgs]
    missing = [name for name in expected if name not in actual]
    unexpected = [name for name in actual if name not in expected]
    previews = Path(tempfile.mkdtemp(prefix='cancer-svg-audit-'))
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
    (OUT / 'cancer-figures-validation.json').write_text(
        json.dumps(dict(renderer='librsvg / Pango (fc-match=Noto Sans CJK SC)', summary=summary,
                        missing_figures=missing, unexpected_figures=unexpected, checks=results),
                   ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    md = audit_markdown(ROOT)
    (OUT / 'markdown-links-validation.json').write_text(json.dumps(md, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')

    print(json.dumps(summary, ensure_ascii=False, indent=2))
    print(f"Markdown: {md['markdown_files']} files, {md['internal_link_count']} internal links "
          f"({md['image_embed_count']} images), {len(md['broken_links'])} broken, "
          f"{md['topic21_image_embeds']} Topic 21 article embeds.")
    ok = (not missing and not unexpected and summary['scientific_figures_passed'] == len(expected)
          and summary['audit_error_count'] == 0 and all(summary[k] == 0 for k in ISSUES)
          and not md['broken_links'] and md['topic21_image_embeds'] == len(expected))
    print('PASS: all Topic 21 SVG checks and Wiki Markdown link checks passed.' if ok
          else 'FAIL: see cancer-figures-validation.json and markdown-links-validation.json.')
    return 0 if ok else 1


if __name__ == '__main__':
    raise SystemExit(run())
