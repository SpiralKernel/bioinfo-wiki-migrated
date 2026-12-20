#!/usr/bin/env python3
"""Validate Topic 15 (Proteomics & Untargeted Metabolomics) SVGs and all Wiki Markdown links.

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

TOPIC = ROOT / '15-质谱蛋白组与非靶向代谢组全流程'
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


def check_dda_dia(c, m):
    c.equal('DDA Top-10/20 vs DIA 10-25 m/z windows over 400-1200 m/z',
            [m['dda_top_n'], m['dia_scan_range_mz'], m['dia_window_mz']],
            [[10, 20], [400, 1200], [10, 25]])
    c.contains('labels', 'DDA', 'DIA', 'Top-10', '400–1200 m/z', '10–25 m/z')
    c.contains('article', 'Top-10', '400–1200 m/z', '10–25 m/z', 'Chimeric')


def check_msfragger_diann(c, m):
    c.equal('MSFragger (Kong 2017) & DIA-NN (Demichev 2020), open [-150, 500] Da',
            [m['msfragger_ref'], m['diann_ref'], m['open_search_da']],
            ['Kong et al., Nat Methods 2017', 'Demichev et al., Nat Methods 2020', [-150, 500]])
    c.contains('labels', 'MSFragger', 'DIA-NN', 'Percolator', 'QuantUMS', '[-150, +500] Da')
    c.contains('article', 'MSFragger', 'DIA-NN', 'Percolator', 'QuantUMS', '[-150, +500] Da')


def check_dia_lib(c, m):
    c.equal('DDA fractions 6-24, VarMod max 2, 1% FDR',
            [m['dda_fractions'], m['safe_var_mods_max'], m['protein_fdr_threshold']],
            [[6, 24], 2, 0.01])
    c.contains('labels', 'GPF-DIA', 'Library-free', '6–24', '1% FDR')
    c.contains('article', 'GPF-DIA', 'Library-free', '6–24', '1% FDR')


def check_fdr_inflation(c, m):
    c.equal('PSM 1% FDR (100/10000) inflates to 9.1% protein FDR (100/1100)',
            [m['psm_total'], m['psm_fdr'], m['true_proteins'], m['false_proteins'], m['inflated_protein_fdr_pct']],
            [10000, 0.01, 1000, 100, 9.1])
    c.contains('labels', 'Target–Decoy', '10,000', '9,900', '1,000', '9.1%')
    c.contains('article', 'Target-Decoy', '10,000', '9,900', '1,000', '9.1%')


def check_protein_inference(c, m):
    c.equal('Unique, Razor, Shared with parsimony',
            [m['peptide_classes'], m['parsimony_principle']],
            [['Unique', 'Razor', 'Shared'], True])
    c.contains('labels', 'Unique', 'Razor', 'Shared', 'Protein Group')
    c.contains('article', 'Unique Peptide', 'Razor', 'Shared Peptide', 'Protein Group')


def check_crap(c, m):
    c.equal('cRAP contaminants and >=2 peptide filter',
            [m['crap_sources'], m['min_peptides_recommended']],
            [['Keratin', 'BSA', 'Trypsin'], 2])
    c.contains('labels', 'cRAP', 'BSA', 'Trypsin', 'One-hit wonders', '≥ 2')
    c.contains('article', 'cRAP', 'BSA', 'Trypsin', 'One-hit wonders', '≥ 2')


def check_maxlfq(c, m):
    c.equal('MaxLFQ (Cox 2014) median pairwise ratio + delayed normalization',
            [m['maxlfq_ref'], m['median_pairwise_ratio'], m['delayed_normalization']],
            ['Cox et al., MCP 2014', True, True])
    c.contains('labels', 'MaxLFQ', 'Cox', '2014', '延迟归一化')
    c.contains('article', 'MaxLFQ', 'Cox', '2014', 'Delayed Normalization')


def check_tmt_sps(c, m):
    c.equal('True 10:1 compressed to 2.5:1 in MS2, restored to 8-10x in SPS-MS3',
            [m['true_fold_change'], m['ms2_compressed_fold_change'], m['sps_ms3_restored_range']],
            [10.0, 2.5, [8.0, 10.0]])
    c.contains('labels', '10.0×', '2.5×', 'SPS-MS3', 'McAlister')
    c.contains('article', '10:1', '2.5:1', 'SPS-MS3', 'McAlister')


def check_mbr_bridge(c, m):
    c.equal('Max 18-plex TMT, Bridge required, MBR requires transfer FDR',
            [m['tmt_plex_max'], m['bridge_channel_required'], m['mbr_requires_transfer_fdr']],
            [18, True, True])
    c.contains('labels', 'MBR', 'Transfer FDR', 'Bridge', '126')
    c.contains('article', 'MBR', 'Transfer FDR', 'Bridge', '126')


def check_ptm_flr(c, m):
    c.equal('Phospho +79.9663 Da, Class I p >= 0.75, naive 5-15% -> 1% FLR',
            [m['phospho_mass_shift_da'], m['class_i_prob_threshold'], m['naive_flr_range_pct'], m['target_flr_pct']],
            [79.9663, 0.75, [5, 15], 1])
    c.contains('labels', '+79.9663 Da', '0.75', 'Class I', '1% FLR')
    c.contains('article', '+79.9663 Da', '0.75', 'Class I', '1% FLR')


def check_ptm_norm(c, m):
    c.equal('4x total protein & 4x raw PTM -> 1.0x norm occupancy; acute 1-15 min',
            [m['false_scenario_total_fc'], m['false_scenario_ptm_raw_fc'], m['false_scenario_norm_fc'], m['acute_exception_min']],
            [4.0, 4.0, 1.0, [1, 15]])
    c.contains('labels', '4.0×', '1.0×', 'MSstatsPTM', '1–15')
    c.contains('article', '4.0', 'MSstatsPTM', '1–15 min')


def check_phospho_ksea(c, m):
    c.equal('+-7 aa (15-mer), Class I 0.75, KSEA/RoKAI',
            [m['flanking_aa'], m['window_mer'], m['class_i_threshold']],
            [7, 15, 0.75])
    c.contains('labels', '±7 aa', '15-mer', 'KSEA', 'PhosphoSitePlus', 'RoKAI')
    c.contains('article', '±7', '15-mer', 'KSEA', 'PhosphoSitePlus', 'RoKAI')


def check_xcms(c, m):
    c.equal('XCMS centWave vs MZmine, 5-15 ppm, 5-30s peakwidth, Obiwarp',
            [m['engines'], m['ppm_range'], m['peakwidth_sec'], m['rt_alignment']],
            [['XCMS (centWave)', 'MZmine (ADAP)'], [5, 15], [5, 30], 'Obiwarp'])
    c.contains('labels', 'centWave', 'MZmine', 'Obiwarp', 'fillChromPeaks', '5–15 ppm')
    c.contains('article', 'centWave', 'MZmine', 'Obiwarp', 'fillChromPeaks', 'ppm = 5–15')


def check_esi_camera(c, m):
    c.equal('CAMERA adducts, 13C +1.00335 Da, Na-H +21.9819 Da, r > 0.85',
            [m['isotope_delta_da'], m['na_minus_h_da'], m['correlation_cutoff']],
            [1.00335, 21.9819, 0.85])
    c.contains('labels', '[M+H]+', '[M+Na]+', '1.00335 Da', '21.9819 Da', 'CAMERA', '0.85')
    c.contains('article', '[M+H]+', '[M+Na]+', '1.00335 Da', '21.9819 Da', 'CAMERA', '0.85')


def check_pooled_qc(c, m):
    c.equal('Pooled QC every 6-10 runs, Blank >=3x, RSD >20-30%, LOESS/SERRF',
            [m['qc_interval_samples'], m['blank_ratio_min'], m['qc_rsd_cutoff_pct']],
            [[6, 10], 3, [20, 30]])
    c.contains('labels', 'Pooled QC', '6–10', 'LOESS', 'SERRF', '20%–30%')
    c.contains('article', 'Pooled QC', '6–10', 'LOESS', 'SERRF', '20%–30%')


def check_msi_levels(c, m):
    c.equal('MSI Levels 1-4, authentic standard Level 1, no MS1-only Level 1',
            [m['msi_levels'], m['ms1_only_prohibited_as_level1']],
            [[1, 2, 3, 4], True])
    c.contains('labels', 'Level 1', 'Level 2', 'Level 3', 'Level 4', 'MS1')
    c.contains('article', 'Level 1', 'Level 2', 'Level 3', 'Level 4', 'MS1')


def check_gnps_fbmn(c, m):
    c.equal('GNPS FBMN (Nothias 2020), 80-90% dark matter, modified cosine 0.7',
            [m['fbmn_ref'], m['dark_matter_pct'], m['modified_cosine_default']],
            ['Nothias et al., Nat Methods 2020', [80, 90], 0.7])
    c.contains('labels', 'FBMN', 'Nothias', '2020', '80%–90%', '+15.99 Da')
    c.contains('article', 'FBMN', 'Nothias', '2020', '80%–90%', '0.7')


def check_sirius_canopus(c, m):
    c.equal('SIRIUS (2019), CSI:FingerID (2015), CANOPUS (2021) MSI Level 3',
            [m['sirius_ref'], m['csi_fingerid_ref'], m['canopus_ref'], m['canopus_output_msi_level']],
            ['Dührkop et al., Nat Methods 2019', 'Dührkop et al., PNAS 2015', 'Dührkop et al., Nat Biotechnol 2021', 3])
    c.contains('labels', 'SIRIUS', 'CSI:FingerID', 'CANOPUS', 'ClassyFire', 'Level 3')
    c.contains('article', 'SIRIUS', 'CSI:FingerID', 'CANOPUS', 'ClassyFire', 'Level 3')


AUDITS = {
    '15-01-dda-topn-vs-dia-windows': check_dda_dia,
    '15-01-msfragger-and-diann-pipeline': check_msfragger_diann,
    '15-01-dia-library-free-vs-dda-lib': check_dia_lib,
    '15-02-target-decoy-fdr-inflation': check_fdr_inflation,
    '15-02-protein-inference-razor-peptides': check_protein_inference,
    '15-02-crap-contaminants-and-filtering': check_crap,
    '15-03-maxlfq-delayed-normalization': check_maxlfq,
    '15-03-tmt-ratio-compression-sps-ms3': check_tmt_sps,
    '15-03-mbr-fdr-and-tmt-bridge': check_mbr_bridge,
    '15-04-ptm-localization-075-vs-flr': check_ptm_flr,
    '15-04-ptm-vs-total-protein-norm': check_ptm_norm,
    '15-04-phospho-kinase-motif-enrichment': check_phospho_ksea,
    '15-05-xcms-centwave-and-mzmine': check_xcms,
    '15-05-esi-adducts-camera-grouping': check_esi_camera,
    '15-05-pooled-qc-drift-and-rsd': check_pooled_qc,
    '15-06-metabolite-msi-levels-1to4': check_msi_levels,
    '15-06-gnps-fbmn-molecular-network': check_gnps_fbmn,
    '15-06-sirius-csifingerid-canopus': check_sirius_canopus,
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
                topic15_image_embeds=embeds, broken_links=broken, checks=checks)


def run():
    OUT.mkdir(parents=True, exist_ok=True)
    articles = {}
    for ch in TOPIC.glob('0[1-6]-*.md'):
        txt = ch.read_text(encoding='utf-8')
        for m in re.finditer(r'assets/(15-[^)]+?)\.svg', txt):
            articles[m.group(1)] = txt

    svgs = sorted(OUT.glob('15-*.svg'))
    expected = sorted(AUDITS)
    actual = [p.stem for p in svgs]
    missing = [name for name in expected if name not in actual]
    unexpected = [name for name in actual if name not in expected]
    previews = Path(tempfile.mkdtemp(prefix='msomics-svg-audit-'))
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
    (OUT / 'msomics-figures-validation.json').write_text(
        json.dumps(dict(renderer='librsvg / Pango (fc-match=Noto Sans CJK SC)', summary=summary,
                        missing_figures=missing, unexpected_figures=unexpected, checks=results),
                   ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    md = audit_markdown(ROOT)
    (OUT / 'markdown-links-validation.json').write_text(json.dumps(md, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')

    print(json.dumps(summary, ensure_ascii=False, indent=2))
    print(f"Markdown: {md['markdown_files']} files, {md['internal_link_count']} internal links "
          f"({md['image_embed_count']} images), {len(md['broken_links'])} broken, "
          f"{md['topic15_image_embeds']} Topic 15 article embeds.")
    ok = (not missing and not unexpected and summary['scientific_figures_passed'] == len(expected)
          and summary['audit_error_count'] == 0 and all(summary[k] == 0 for k in ISSUES)
          and not md['broken_links'] and md['topic15_image_embeds'] == len(expected))
    print('PASS: all Topic 15 SVG checks and Wiki Markdown link checks passed.' if ok
          else 'FAIL: see msomics-figures-validation.json and markdown-links-validation.json.')
    return 0 if ok else 1


if __name__ == '__main__':
    raise SystemExit(run())
