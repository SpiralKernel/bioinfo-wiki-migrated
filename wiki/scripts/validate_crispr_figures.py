#!/usr/bin/env python3
"""Validate Topic 20 (CRISPR Functional Screens & Perturb-seq) SVGs and all Wiki Markdown links.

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

TOPIC = ROOT / '20-CRISPR功能筛选与PerturbSeq'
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


def check_ko_i_a(c, m):
    c.equal('KO 5-65%, CRISPRi TSS -50..+300, CRISPRa -400..-50',
            [m['ko_exon_pct'], m['crispri_tss_bp'], m['crispra_tss_bp']],
            [[5, 65], [-50, 300], [-400, -50]])
    c.contains('labels', 'CRISPR-KO', 'CRISPRi', 'CRISPRa', 'H3K9me3', 'DSB')
    c.contains('article', 'CRISPR-KO', 'CRISPRi', 'CRISPRa', 'H3K9me3', 'DSB')


def check_coverage_gini(c, m):
    c.equal('MOI <= 0.3, 300-500x, Gini < 0.1-0.2, gDNA 160-240 ug',
            [m['safe_moi'], m['coverage_range_x'], m['gini_max'], m['gdna_ug_for_80k']],
            [0.3, [300, 500], [0.1, 0.2], [160, 240]])
    c.contains('labels', 'MOI', '0.3', '300–500×', 'Gini', '41.8%')
    c.contains('article', 'MOI', '0.3', '300–500×', 'Gini', '41.8%')


def check_azimuth_cfd(c, m):
    c.equal('4-6 sgRNAs/gene, CFD <= 0.2, TTTT terminator, 500-1000 NTC',
            [m['sgrnas_per_gene'], m['cfd_threshold'], m['pol3_terminator'], m['ntc_count']],
            [[4, 6], 0.2, 'TTTT', [500, 1000]])
    c.contains('labels', 'Azimuth', 'CFD', 'TTTT', '4–6', 'Seed')
    c.contains('article', 'Azimuth', 'CFD', 'TTTT', '4–6', 'Seed')


def check_mageck_rra(c, m):
    c.equal('MAGeCK (Li 2014) median/control norm, RRA alpha 0.25',
            [m['mageck_ref'], m['norm_methods'], m['rra_alpha_cutoff']],
            ['Li et al., Genome Biology 2014', ['median', 'control'], 0.25])
    c.contains('labels', 'MAGeCK', 'RRA', 'Median', '0.25')
    c.contains('article', 'MAGeCK', 'RRA', 'Median', '0.25')


def check_mle_bagel2(c, m):
    c.equal('BAGEL2 (Kim & Hart 2021) CEG2 684 vs NEG1 927 BF 5-10',
            [m['bagel2_ref'], m['ceg2_count'], m['neg1_count'], m['bf_high_conf']],
            ['Kim & Hart, Genome Med 2021', 684, 927, [5, 10]])
    c.contains('labels', 'MAGeCK MLE', 'BAGEL2', 'CEG2', 'NEG1', 'Bayes Factor')
    c.contains('article', 'MAGeCK MLE', 'BAGEL2', 'CEG2', 'NEG1', 'Bayes Factor')


def check_ceg_qc(c, m):
    c.equal('ROC-AUC pass >= 0.90, fail < 0.75',
            [m['roc_auc_pass'], m['roc_auc_fail'], m['metrics']],
            [0.90, 0.75, ['PR-AUC', 'ROC-AUC']])
    c.contains('labels', 'CEG2', 'NEG1', '0.90', '0.75', 'ROC-AUC')
    c.contains('article', 'CEG2', 'NEG1', '0.90', '0.75', 'ROC-AUC')


def check_cnv_dsb(c, m):
    c.equal('Aguirre 2016 CNV DSB toxicity 10-30x G2/M arrest CRISPRi safe',
            [m['mechanism_ref'], m['amplified_copies_example'], m['arrest_phase'], m['immune_modality']],
            ['Aguirre et al., Cancer Discov 2016', [10, 30], 'G2/M', 'CRISPRi (dCas9-KRAB)'])
    c.contains('labels', 'CNV', 'DSB', 'G2/M', 'CRISPRi', 'TPM')
    c.contains('article', 'CNV', 'DSB', 'G2/M', 'CRISPRi', 'TPM')


def check_crisprcleanr_chronos(c, m):
    c.equal('CRISPRcleanR (Iorio 2018) vs Chronos (Dempster 2021) lag 2-4 days',
            [m['crisprcleanr_ref'], m['chronos_ref'], m['lag_days']],
            ['Iorio et al., Nat Commun 2018', 'Dempster et al., Genome Biol 2021', [2, 4]])
    c.contains('labels', 'CRISPRcleanR', 'Chronos', 'CERES', 'CBS')
    c.contains('article', 'CRISPRcleanR', 'Chronos', 'CERES', 'CBS')


def check_depmap_scale(c, m):
    c.equal('DepMap scale 0 vs -1.0, strong <= -0.5, WRN exemplar',
            [m['nonessential_scale'], m['common_essential_scale'], m['strong_dependency_cutoff'], m['exemplar_selective_gene']],
            [0.0, -1.0, -0.5, 'WRN'])
    c.contains('labels', 'DepMap', '-1.0', '-0.5', 'WRN', 'MSI-H')
    c.contains('article', 'DepMap', '-1.0', '-0.5', 'WRN', 'MSI-H')


def check_crop_direct(c, m):
    c.equal('CROP-seq (Datlinger 2017), template switching 10-50%',
            [m['cropseq_ref'], m['template_switching_loss_pct'], m['capture_method']],
            ['Datlinger et al., Nat Methods 2017', [10, 50], ['CROP-seq 3-prime LTR', 'Direct Capture CS1']])
    c.contains('labels', 'CROP-seq', '3′ LTR', 'CS1', '10–50%')
    c.contains('article', 'CROP-seq', '3′ `LTR`', 'CS1', '10%–50%')


def check_mixscape(c, m):
    c.equal('Mixscape (Papalexi 2021) 30-70% escapers K=20 GMM',
            [m['mixscape_ref'], m['escaper_pct_range'], m['k_neighbors'], m['model']],
            ['Papalexi et al., Nat Genetics 2021', [30, 70], 20, 'Gaussian Mixture Model (GMM)'])
    c.contains('labels', 'Mixscape', 'GMM', '30–70%', 'K = 20')
    c.contains('article', 'Mixscape', 'GMM', '30%–70%', 'K=20')


def check_sceptre(c, m):
    c.equal('SCEPTRE (Barry 2021) NTC QQ-Plot calibration',
            [m['sceptre_ref'], m['calibration_diagnostic'], m['confounders']],
            ['Barry et al., Genome Biol 2021', 'NTC QQ-Plot y=x', ['Total UMI depth', 'Mitochondrial pct', 'Batch']])
    c.contains('labels', 'SCEPTRE', 'QQ Plot', 'Wilcoxon', 'UMI')
    c.contains('article', 'SCEPTRE', 'QQ Plot', 'Wilcoxon', 'UMI')


def check_dms_design(c, m):
    c.equal('SGE (Findlay 2018) Synonymous vs Nonsense anchors',
            [m['sge_ref'], m['anchors'], m['readouts']],
            ['Findlay et al., Nature 2018', ['Synonymous (Neutral)', 'Nonsense (Loss-of-Function)'], ['Growth selection', 'FACS Bins (VAMP-seq)', 'Display binding']])
    c.contains('labels', 'SGE', 'NNK / NNS', 'Subassembly', 'Synonymous', 'Nonsense')
    c.contains('article', 'SGE', 'NNK', 'Subassembly', 'Synonymous', 'Nonsense')


def check_enrich2(c, m):
    c.equal('Enrich2 (Rubin 2017) WLS & DerSimonian-Laird Random Effects',
            [m['enrich2_ref'], m['stage1_method'], m['stage2_method']],
            ['Rubin et al., Genome Biology 2017', 'Weighted Least Squares (WLS)', 'DerSimonian-Laird Random Effects'])
    c.contains('labels', 'Enrich2', 'WLS', 'DerSimonian', 'SE')
    c.contains('article', 'Enrich2', 'WLS', 'DerSimonian', 'SE')


def check_oddspath(c, m):
    c.equal('Brnich 2019 OddsPath 18.7 / 4.3 / 2.1 / 0.053',
            [m['clingen_ref'], m['ps3_strong_oddspath'], m['ps3_moderate_oddspath'], m['ps3_supporting_oddspath'], m['bs3_strong_oddspath']],
            ['Brnich et al., 2019', 18.7, 4.3, 2.1, 0.053])
    c.contains('labels', 'OddsPath', 'PS3 Strong', '18.7', 'ClinVar', 'Indeterminate')
    c.contains('article', 'OddsPath', 'PS3_Strong', '18.7', 'ClinVar', 'Indeterminate')


def check_be_bystander(c, m):
    c.equal('Hanna & Cuella-Martin (Cell 2021) 4-8 nt window CBE/ABE',
            [m['be_refs'], m['editing_window_nt'], m['editors']],
            [['Hanna et al., Cell 2021', 'Cuella-Martin et al., Cell 2021'], [4, 8], ['CBE (C->T)', 'ABE (A->G)']])
    c.contains('labels', 'CBE', 'ABE', '4–8 nt', 'D10A', 'SpRY')
    c.contains('article', 'CBE', 'ABE', '4–8 nt', 'D10A', 'SpRY')


def check_pe_pegrna(c, m):
    c.equal('PE pegRNA PBS 10-15, RTT 10-20, 12 substitutions, evopreQ1',
            [m['pe_lengths_nt'], m['all_substitutions'], m['protection_motif']],
            [dict(pbs=[10, 15], rtt=[10, 20]), 12, 'evopreQ1'])
    c.contains('labels', 'pegRNA', 'PBS', 'RTT', 'PAM', 'PRIDICT')
    c.contains('article', 'pegRNA', 'PBS', 'RTT', 'PAM-blocking', 'PRIDICT')


def check_cis_sensor(c, m):
    c.equal('Sensor 40-60 bp, >= 5-10% cutoff, 0.5-85% efficiency range',
            [m['sensor_length_bp'], m['min_efficiency_pct'], m['efficiency_span_pct']],
            [[40, 60], [5, 10], [0.5, 85]])
    c.contains('labels', 'In-cis', '40–60 bp', '%Editing', '5%–10%')
    c.contains('article', 'In-cis', '40–60 bp', '%Editing', '10%')


AUDITS = {
    '20-01-crispr-ko-vs-crispri-crispra-mechanisms': check_ko_i_a,
    '20-01-library-coverage-500x-gini-qc': check_coverage_gini,
    '20-01-ontarget-azimuth-vs-offtarget-cfd': check_azimuth_cfd,
    '20-02-mageck-rra-negative-binomial-dispersion': check_mageck_rra,
    '20-02-mageck-mle-vs-bagel2-bayes-factor': check_mle_bagel2,
    '20-02-core-vs-nonessential-pr-auc-qc': check_ceg_qc,
    '20-03-cnv-amplification-dsb-false-positive': check_cnv_dsb,
    '20-03-crisprcleanr-segment-vs-chronos-dynamics': check_crisprcleanr_chronos,
    '20-03-depmap-gene-effect-scale-and-bias': check_depmap_scale,
    '20-04-perturbseq-feature-barcoding-vs-cropseq': check_crop_direct,
    '20-04-mixscape-escaper-gmm-classification': check_mixscape,
    '20-04-sceptre-conditional-glm-calibration': check_sceptre,
    '20-05-dms-mave-saturating-mutagenesis-design': check_dms_design,
    '20-05-enrich2-random-effects-wls-score': check_enrich2,
    '20-05-acmg-ps3-bs3-oddspath-calibration': check_oddspath,
    '20-06-base-editing-abe-cbe-activity-window-bystander': check_be_bystander,
    '20-06-prime-editing-pegrna-pbs-rtt-sensor': check_pe_pegrna,
    '20-06-cis-sensor-empirical-efficiency-qc': check_cis_sensor,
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
                topic20_image_embeds=embeds, broken_links=broken, checks=checks)


def run():
    OUT.mkdir(parents=True, exist_ok=True)
    articles = {}
    for ch in TOPIC.glob('0[1-6]-*.md'):
        txt = ch.read_text(encoding='utf-8')
        for m in re.finditer(r'assets/(20-[^)]+?)\.svg', txt):
            articles[m.group(1)] = txt

    svgs = sorted(OUT.glob('20-*.svg'))
    expected = sorted(AUDITS)
    actual = [p.stem for p in svgs]
    missing = [name for name in expected if name not in actual]
    unexpected = [name for name in actual if name not in expected]
    previews = Path(tempfile.mkdtemp(prefix='crispr-svg-audit-'))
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
    (OUT / 'crispr-figures-validation.json').write_text(
        json.dumps(dict(renderer='librsvg / Pango (fc-match=Noto Sans CJK SC)', summary=summary,
                        missing_figures=missing, unexpected_figures=unexpected, checks=results),
                   ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    md = audit_markdown(ROOT)
    (OUT / 'markdown-links-validation.json').write_text(json.dumps(md, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')

    print(json.dumps(summary, ensure_ascii=False, indent=2))
    print(f"Markdown: {md['markdown_files']} files, {md['internal_link_count']} internal links "
          f"({md['image_embed_count']} images), {len(md['broken_links'])} broken, "
          f"{md['topic20_image_embeds']} Topic 20 article embeds.")
    ok = (not missing and not unexpected and summary['scientific_figures_passed'] == len(expected)
          and summary['audit_error_count'] == 0 and all(summary[k] == 0 for k in ISSUES)
          and not md['broken_links'] and md['topic20_image_embeds'] == len(expected))
    print('PASS: all Topic 20 SVG checks and Wiki Markdown link checks passed.' if ok
          else 'FAIL: see crispr-figures-validation.json and markdown-links-validation.json.')
    return 0 if ok else 1


if __name__ == '__main__':
    raise SystemExit(run())
