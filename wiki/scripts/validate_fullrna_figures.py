#!/usr/bin/env python3
"""Validate Topic 17 (Full-Length Isoforms & Epitranscriptomics) SVGs and all Wiki Markdown links.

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

TOPIC = ROOT / '17-全长异构体与表观转录组'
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


def check_isoseq_pipe(c, m):
    c.equal('Iso-Seq steps & Pychopper ONT equivalent',
            [m['steps'], m['ont_equivalent'], m['flag']],
            [['HiFi CCS', 'lima', 'isoseq refine', 'FLNC'], 'Pychopper', '--require-polya'])
    c.contains('labels', 'lima', 'isoseq refine', 'FLNC', 'Pychopper', '--require-polya')
    c.contains('article', 'lima', 'isoseq refine', 'FLNC', 'Pychopper', '--require-polya')


def check_intrapriming(c, m):
    c.equal('20 bp downstream >=60-75% A cutoff, immune ONT DRS',
            [m['downstream_window_bp'], m['genomic_a_cutoff_pct'], m['immune_platform']],
            [20, [60, 75], 'ONT Direct RNA (DRS)'])
    c.contains('labels', 'Intrapriming', '20 bp', '60%–75%', 'ONT Direct RNA')
    c.contains('article', 'Intrapriming', '20 bp', '60%–75%', 'Direct RNA')


def check_platforms(c, m):
    c.equal('Iso-Seq Q20-Q30+ vs ONT RNA004',
            [m['hifi_quality'], m['drs_chemistry']],
            ['Q20-Q30+', 'RNA004'])
    c.contains('labels', 'Iso-Seq', 'Kinnex', 'Q20–Q30+', 'RNA004')
    c.contains('article', 'Iso-Seq', 'Kinnex', 'Q20–Q30+', 'RNA004')


def check_sqanti3(c, m):
    c.equal('SQANTI3 FSM ISM NIC NNC & 40-70% unfiltered artifact',
            [m['categories'], m['artifact_fraction_unfiltered_pct'], m['canonical_splice_signal']],
            [['FSM', 'ISM', 'NIC', 'NNC'], [40, 70], 'GT-AG'])
    c.contains('labels', 'FSM', 'ISM', 'NIC', 'NNC', 'GT-AG', '40%–70%')
    c.contains('article', 'FSM', 'ISM', 'NIC', 'NNC', 'GT-AG', '40%–70%')


def check_rt_switching(c, m):
    c.equal('4-10 bp direct repeats, canonical GT-AG/GC-AG/AT-AC',
            [m['direct_repeat_bp'], m['canonical_junctions'], m['sqanti_flag']],
            [[4, 10], ['GT-AG', 'GC-AG', 'AT-AC'], 'RT_switching'])
    c.contains('labels', '4–10 bp', 'GT-AG', 'RT_switching')
    c.contains('article', '4–10 bp', 'GT-AG', 'RT_switching')


def check_isoquant(c, m):
    c.equal('IsoQuant (Prjibelski 2023), Bambu (Chen 2023), FLAIR (Tang 2020)',
            [m['isoquant_ref'], m['bambu_ref'], m['flair_ref'], m['intron_graph']],
            ['Prjibelski et al., Nat Biotechnol 2023', 'Chen et al., Nat Methods 2023', 'Tang et al., Nat Commun 2020', True])
    c.contains('labels', 'IsoQuant', 'Prjibelski', 'Bambu', 'NDR', 'FLAIR')
    c.contains('article', 'IsoQuant', 'Prjibelski', 'Bambu', 'NDR', 'FLAIR')


def check_mas_isoseq(c, m):
    c.equal("MAS-ISO-seq (Al'Khafaji 2023) 8-16 concatenation, 12-32x gain",
            [m['mas_ref'], m['concatenation_fold'], m['throughput_gain_fold'], m['deconcat_tool']],
            ["Al'Khafaji et al., Nat Biotechnol 2023", [8, 16], [12, 32], 'skera'])
    c.contains('labels', 'MAS-ISO-seq', 'Kinnex', '8–16', '12–32×', 'skera')
    c.contains('article', 'MAS-ISO-seq', 'Kinnex', '12–32', 'skera')


def check_sc_barcode(c, m):
    c.equal('16 bp CB, 10-12 bp UMI, edit distance <= 1-2',
            [m['cb_length_bp'], m['umi_length_bp'], m['edit_distance_cutoff']],
            [16, [10, 12], [1, 2]])
    c.contains('labels', '16 bp', '10–12 bp', 'Edit Distance ≤ 1–2', 'wf-single-cell', 'FLAMES')
    c.contains('article', '16 bp', '10–12 bp', 'Edit Distance ≤ 1–2', 'wf-single-cell', 'FLAMES')


def check_isoform_switch(c, m):
    c.equal('BCL2L1 100->100 (log2FC 0.0) DTU tools',
            [m['example_gene'], m['gene_total_count_ctrl'], m['gene_total_count_trt'], m['gene_log2fc']],
            ['BCL2L1', 100, 100, 0.0])
    c.contains('labels', 'BCL2L1', 'Bcl-xL', 'Bcl-xS', 'IsoformSwitchAnalyzeR', 'satuRn')
    c.contains('article', 'BCL2L1', 'Bcl-xL', 'Bcl-xS', 'IsoformSwitchAnalyzeR', 'satuRn')


def check_apa_escape(c, m):
    c.equal('>70% genes with multiple PAS, tandem & IPA',
            [m['genes_with_multiple_pas_pct'], m['apa_types'], m['miRNA_escape']],
            [70, ['Tandem 3′ UTR APA', 'Intronic APA (IPA)'], True])
    c.contains('labels', '70%', 'Proximal PAS', 'Distal PAS', 'let-7', 'IPA')
    c.contains('article', '70%', 'Proximal PAS', 'Distal PAS', 'let-7', 'IPA')


def check_dapars_qapa(c, m):
    c.equal('DaPars (2014), QAPA (2018), APAlyzer (2020), <150 bp blind spot',
            [m['dapars_ref'], m['qapa_ref'], m['apalyzer_ref'], m['short_read_blind_distance_bp']],
            ['Xia et al., Nat Commun 2014', 'Ha et al., Genome Biol 2018', 'Wang & Tian, Bioinformatics 2020', 150])
    c.contains('labels', 'DaPars', 'QAPA', 'APAlyzer', 'PDUI', 'PAU')
    c.contains('article', 'DaPars', 'QAPA', 'APAlyzer', 'PDUI', 'PAU')


def check_pas_hexamer(c, m):
    c.equal('AAUAAA/AUUAAA -30 to -10 nt (~70-80%), 20-30 nt cluster',
            [m['hexamers'], m['upstream_window_nt'], m['canonical_pas_pct'], m['cluster_window_nt']],
            [['AAUAAA', 'AUUAAA'], [-30, -10], [70, 80], [20, 30]])
    c.contains('labels', 'AAUAAA', 'AUUAAA', '70%–80%', '20–30 nt')
    c.contains('article', 'AAUAAA', 'AUUAAA', '70%–80%', '20–30 nt')


def check_merip_drs(c, m):
    c.equal('MeRIP 100-200 nt peak width, m6Am cross-reactivity, DRS stoichiometry',
            [m['merip_peak_width_nt'], m['drs_stoichiometry'], m['antibody_cross_reactivity']],
            [[100, 200], True, 'm6Am'])
    c.contains('labels', 'MeRIP-seq', '100–200 nt', 'm6Am', 'Stoichiometry', 'GLORI')
    c.contains('article', 'MeRIP-seq', 'm6Am', 'Stoichiometry', 'GLORI')


def check_m6anet(c, m):
    c.equal('m6Anet (Hendra 2022) MIL DRACH min 20 reads',
            [m['m6anet_ref'], m['algorithm'], m['motif'], m['min_coverage_reads']],
            ['Hendra et al., Nat Methods 2022', 'Multiple Instance Learning (MIL)', 'DRACH', 20])
    c.contains('labels', 'm6Anet', 'MIL', 'DRACH', 'Stoichiometry')
    c.contains('article', 'm6Anet', 'MIL', 'DRACH', 'Stoichiometry')


def check_dorado(c, m):
    c.equal('RNA004 Dorado MM/ML 5-9 nt window SNV/A-to-I confounders',
            [m['chemistry'], m['basecaller'], m['bam_tags'], m['kmer_pore_window_nt']],
            ['RNA004', 'Dorado', ['MM', 'ML'], [5, 9]])
    c.contains('labels', 'RNA004', 'Dorado', 'MM/ML', 'pseU', 'A-to-I')
    c.contains('article', 'RNA004', 'Dorado', 'MM/ML', 'pseU', 'A-to-I')


def check_riboseq(c, m):
    c.equal('Ingolia 2009 28-30 nt RPF, 12-13 nt P-site, 60-80% Frame 0',
            [m['riboseq_ref'], m['rpf_length_nt'], m['psite_offset_nt'], m['healthy_frame0_pct']],
            ['Ingolia et al., Science 2009', [28, 30], [12, 13], [60, 80]])
    c.contains('labels', '28–30 nt', 'P-site', '12–13 nt', 'Ingolia')
    c.contains('article', '28–30 nt', 'P-site', '12–13 nt', 'Ingolia')


def check_te_glm(c, m):
    c.equal('Interaction GLM + anota2seq / Xtail + Translational Buffering',
            [m['glm_formula'], m['tools'], m['confounding_phenomenon']],
            ['~ Condition + Assay + Condition:Assay', ['anota2seq', 'Xtail', 'DESeq2'], 'Translational Buffering'])
    c.contains('labels', 'Condition:Assay', 'anota2seq', 'Xtail', 'DESeq2')
    c.contains('article', 'Condition:Assay', 'anota2seq', 'Xtail', 'DESeq2')


def check_uorf(c, m):
    c.equal('uORF near-cognate starts, smORF <100 aa, RiboCode/ORFquant/PRICE',
            [m['near_cognate_starts'], m['smorf_max_aa'], m['tools']],
            [['CUG', 'GUG', 'UUG'], 100, ['RiboCode', 'ORFquant', 'PRICE']])
    c.contains('labels', 'uORF', 'smORF', 'RiboCode', 'ORFquant', 'Harringtonine')
    c.contains('article', 'uORF', 'smORF', 'RiboCode', 'ORFquant', 'Harringtonine')


AUDITS = {
    '17-01-isoseq-lima-refine-pipeline': check_isoseq_pipe,
    '17-01-internal-oligodt-intrapriming': check_intrapriming,
    '17-01-pacbio-hifi-vs-ont-drs-cdna': check_platforms,
    '17-02-sqanti3-fsm-ism-nic-nnc': check_sqanti3,
    '17-02-rt-switching-noncanonical-splice': check_rt_switching,
    '17-02-isoquant-bambu-flair-benchmark': check_isoquant,
    '17-03-mas-isoseq-kinnex-concatenation': check_mas_isoseq,
    '17-03-sc-longread-barcode-umi-rescue': check_sc_barcode,
    '17-03-isoform-switching-masks-gene-fc': check_isoform_switch,
    '17-04-apa-proximal-distal-mirna-escape': check_apa_escape,
    '17-04-dapars-vs-qapa-apalyzer-short-read': check_dapars_qapa,
    '17-04-longread-direct-pas-hexamer': check_pas_hexamer,
    '17-05-meripseq-antibody-bias-vs-drs': check_merip_drs,
    '17-05-m6anet-mil-drach-stoichiometry': check_m6anet,
    '17-05-dorado-rna004-m6a-pseudouridine': check_dorado,
    '17-06-riboseq-28nt-3nt-periodicity-psite': check_riboseq,
    '17-06-translation-efficiency-interaction-glm': check_te_glm,
    '17-06-uorf-ribosome-stalling-smorf': check_uorf,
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
                topic17_image_embeds=embeds, broken_links=broken, checks=checks)


def run():
    OUT.mkdir(parents=True, exist_ok=True)
    articles = {}
    for ch in TOPIC.glob('0[1-6]-*.md'):
        txt = ch.read_text(encoding='utf-8')
        for m in re.finditer(r'assets/(17-[^)]+?)\.svg', txt):
            articles[m.group(1)] = txt

    svgs = sorted(OUT.glob('17-*.svg'))
    expected = sorted(AUDITS)
    actual = [p.stem for p in svgs]
    missing = [name for name in expected if name not in actual]
    unexpected = [name for name in actual if name not in expected]
    previews = Path(tempfile.mkdtemp(prefix='fullrna-svg-audit-'))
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
    (OUT / 'fullrna-figures-validation.json').write_text(
        json.dumps(dict(renderer='librsvg / Pango (fc-match=Noto Sans CJK SC)', summary=summary,
                        missing_figures=missing, unexpected_figures=unexpected, checks=results),
                   ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    md = audit_markdown(ROOT)
    (OUT / 'markdown-links-validation.json').write_text(json.dumps(md, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')

    print(json.dumps(summary, ensure_ascii=False, indent=2))
    print(f"Markdown: {md['markdown_files']} files, {md['internal_link_count']} internal links "
          f"({md['image_embed_count']} images), {len(md['broken_links'])} broken, "
          f"{md['topic17_image_embeds']} Topic 17 article embeds.")
    ok = (not missing and not unexpected and summary['scientific_figures_passed'] == len(expected)
          and summary['audit_error_count'] == 0 and all(summary[k] == 0 for k in ISSUES)
          and not md['broken_links'] and md['topic17_image_embeds'] == len(expected))
    print('PASS: all Topic 17 SVG checks and Wiki Markdown link checks passed.' if ok
          else 'FAIL: see fullrna-figures-validation.json and markdown-links-validation.json.')
    return 0 if ok else 1


if __name__ == '__main__':
    raise SystemExit(run())
