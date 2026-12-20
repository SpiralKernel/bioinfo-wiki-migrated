#!/usr/bin/env python3
"""Validate Topic 19 (Immunoinformatics & AIRR-seq) SVGs and all Wiki Markdown links.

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

TOPIC = ROOT / '19-免疫信息学与适应性免疫组库'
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


def check_optitype(c, m):
    c.equal('OptiType (Szolek 2014) 4-digit ILP',
            [m['optitype_ref'], m['resolution'], m['algorithm']],
            ['Szolek et al., Bioinformatics 2014', '4-digit (2-field)', 'Integer Linear Programming (ILP)'])
    c.contains('labels', 'OptiType', '4-digit', 'ILP', 'arcasHLA', 'HLA-HD')
    c.contains('article', 'OptiType', '4-digit', 'ILP', 'arcasHLA', 'HLA-HD')


def check_lohhla(c, m):
    c.equal('LOHHLA (McGranahan Cell 2017) ~40% NSCLC cnLOH 0+2',
            [m['lohhla_ref'], m['nsclc_hla_loh_pct'], m['cnloh_copy_state']],
            ['McGranahan et al., Cell 2017', 40, '0+2'])
    c.contains('labels', 'LOHHLA', 'cnLOH', '40%', 'McGranahan', 'A*02:01')
    c.contains('article', 'LOHHLA', 'cnLOH', '40%', 'McGranahan', 'A*02:01')


def check_hla_qc(c, m):
    c.equal('15-20x depth & full cis-phasing',
            [m['min_depth_x'], m['longread_advantage']],
            [[15, 20], 'Full cis-phasing across exon 2 & 3'])
    c.contains('labels', 'OptiType', 'LOHHLA', 'arcasHLA', '15–20×')
    c.contains('article', 'OptiType', 'LOHHLA', 'arcasHLA', '6–8 digit')


def check_mixcr(c, m):
    c.equal('MiXCR (Bolotin 2015) Cys104-Phe/Trp118 UMI dedup',
            [m['mixcr_ref'], m['cdr3_anchors'], m['umi_dedup']],
            ['Bolotin et al., Nat Methods 2015', ['Cys104', 'Phe/Trp118'], True])
    c.contains('labels', 'MiXCR', 'IMGT', 'CDR3', 'Cys104', 'UMI')
    c.contains('article', 'MiXCR', 'IMGT', 'CDR3', '104', 'UMI')


def check_trust4(c, m):
    c.equal('TRUST4 (Song 2021) Bulk TME RNA-seq de novo',
            [m['trust4_ref'], m['source_data'], m['captures_unmapped_cdr3']],
            ['Song et al., Nat Methods 2021', 'Bulk RNA-seq (TME)', True])
    c.contains('labels', 'TRUST4', 'Bulk RNA-seq', 'Unmapped', 'de novo')
    c.contains('article', 'TRUST4', 'Bulk RNA-seq', 'Unmapped', 'de novo')


def check_airr(c, m):
    c.equal('AIRR rearrangement.tsv productive == TRUE',
            [m['airr_file'], m['filter_col'], len(m['metrics'])],
            ['rearrangement.tsv', 'productive == TRUE', 3])
    c.contains('labels', 'rearrangement.tsv', 'productive == TRUE', 'Rarefaction', 'Clonality', 'Gini')
    c.contains('article', 'rearrangement.tsv', 'productive == TRUE', 'Rarefaction', 'Clonality', 'Gini')


def check_changeo(c, m):
    c.equal('Change-O (Gupta 2015) Immcantation valley 0.1-0.2',
            [m['changeo_ref'], m['valley_distance_cutoff'], m['framework']],
            ['Gupta et al., Bioinformatics 2015', [0.1, 0.2], 'Immcantation'])
    c.contains('labels', 'Change-O', 'TIgGER', 'Immcantation', 'CDR', 'FWR')
    c.contains('article', 'Change-O', 'TIgGER', 'Immcantation', '0.1–0.2', 'CDR')


def check_dandelion(c, m):
    c.equal('Dandelion (Suo 2024) dual TRA 10-30% & 2 IGH doublet',
            [m['dandelion_ref'], m['dual_tra_allowed_pct'], m['doublet_signature']],
            ['Suo et al., Nat Biotechnol 2024', [10, 30], '2 IGH / >1 full pairs'])
    c.contains('labels', 'Dandelion', 'V(D)J Feature Space', 'Doublet', '10–30%')
    c.contains('article', 'Dandelion', 'V(D)J Feature Space', 'Doublet', '10%–30%')


def check_screpertoire(c, m):
    c.equal('scRepertoire Morisita/Jaccard & STARTRAC',
            [m['screpertoire_tool'], m['overlap_metrics'], m['startrac_dimensions']],
            ['scRepertoire', ['Morisita', 'Jaccard'], ['Expansion', 'Migration', 'Transition']])
    c.contains('labels', 'scRepertoire', 'Morisita', 'Jaccard', 'STARTRAC')
    c.contains('article', 'scRepertoire', 'Morisita', 'Jaccard', 'STARTRAC')


def check_netmhcpan(c, m):
    c.equal('NetMHCpan-4.1 (Reynisson 2020) BA/EL NNAlign_MA 8-11mer',
            [m['netmhcpan_ref'], m['data_types'], m['algorithm'], m['class1_lengths']],
            ['Reynisson et al., Nucleic Acids Res 2020', ['BA (Binding Affinity)', 'EL (Eluted Ligand)'], 'NNAlign_MA', [8, 11]])
    c.contains('labels', 'NetMHCpan-4.1', 'NNAlign_MA', 'TAP', '8–11')
    c.contains('article', 'NetMHCpan-4.1', 'NNAlign_MA', 'TAP', 'EL')


def check_rank_bias(c, m):
    c.equal('Strong <=0.5%, Weak <=2.0% vs legacy 500 nM',
            [m['strong_binder_rank_pct'], m['weak_binder_rank_pct'], m['legacy_ic50_cutoff_nm']],
            [0.5, 2.0, 500])
    c.contains('labels', '0.5%', '2.0%', '500 nM', 'Percentile Rank')
    c.contains('article', '0.5%', '2.0%', '500 nM', 'Percentile Rank')


def check_dai(c, m):
    c.equal('Anchor P2/P9 vs TCR-facing P4-P7 DAI',
            [m['anchor_positions'], m['tcr_facing_positions']],
            [[2, 9], [4, 5, 6, 7]])
    c.contains('labels', 'P2', 'P9', 'DAI', 'TCR')
    c.contains('article', 'P2', 'P9', 'DAI', 'P4–P8')


def check_gliph2(c, m):
    c.equal('GLIPH2 (Huang 2020) 3-4 aa motifs million-scale',
            [m['gliph2_ref'], m['motif_lengths_aa'], m['scale_tcr']],
            ['Huang et al., Nat Biotechnol 2020', [3, 4], 'million-scale'])
    c.contains('labels', 'GLIPH2', '3–4 aa', 'Fisher', 'HLA')
    c.contains('article', 'GLIPH2', '3–4 aa', 'Fisher', 'HLA')


def check_tcrdist(c, m):
    c.equal('TCRdist CDR3 3x vs CDR1/2 1x, FPR 1e-5',
            [m['cdr3_weight'], m['cdr1_cdr2_weight'], m['background_fpr_threshold']],
            [3, 1, 1e-5])
    c.contains('labels', 'TCRdist', 'tcrdist3', '3×', 'Meta-clonotypes', 'BLOSUM')
    c.contains('article', 'TCRdist', 'tcrdist3', '3×', 'Meta-clonotypes', 'BLOSUM')


def check_unseen_wall(c, m):
    c.equal('Grazioli 2022 random 0.92-0.95 vs unseen 0.50-0.62, ~90% bias',
            [m['benchmark_ref'], m['random_split_auc'], m['unseen_epitope_auc'], m['well_known_bias_pct']],
            ['Grazioli et al., Brief Bioinform 2022', [0.92, 0.95], [0.50, 0.62], 90])
    c.contains('labels', 'Unseen-Epitope', '0.50–0.62', '0.92–0.95', 'VDJdb', '90%')
    c.contains('article', 'Unseen-Epitope', '0.50–0.62', '0.95', 'VDJdb', '90%')


def check_5gate(c, m):
    c.equal('5 gates, cis-phasing required, 10-20 final candidates',
            [m['gates'], m['cis_phasing_required'], m['final_candidates_typical']],
            [5, True, [10, 20]])
    c.contains('labels', 'CIS-Phasing', 'RNA-seq', 'LOHHLA', '10–20', 'WhatsHap')
    c.contains('article', 'CIS-Phasing', 'RNA-seq', 'LOHHLA', '10–20', 'WhatsHap')


def check_unexpressed(c, m):
    c.equal('TPM >= 1-5, RNA alt >= 2-3 reads, NMD 50 nt',
            [m['min_tpm_range'], m['min_rna_alt_reads'], m['nmd_rule_nt']],
            [[1, 5], [2, 3], 50])
    c.contains('labels', 'TPM ≥ 1–5', 'NMD', '50–55 nt', 'RNA VAF > 0')
    c.contains('article', 'TPM ≥ 1–5', 'NMD', 'RNA VAF > 0')


def check_ccf_priority(c, m):
    c.equal('Clonal CCF >= 0.8-1.0, subclonal 15%, 25-30 aa vaccine peptides',
            [m['clonal_ccf_cutoff'], m['subclonal_example_pct'], m['vaccine_peptide_length_aa']],
            [[0.8, 1.0], 15, [25, 30]])
    c.contains('labels', 'CCF', '15%', 'BLASTP', '25–30', 'Titin')
    c.contains('article', 'CCF', '15%', 'BLASTP', 'Class I + II')


AUDITS = {
    '19-01-hlapolymorphism-and-optitype-ilp': check_optitype,
    '19-01-lohhla-allele-specific-loss': check_lohhla,
    '19-01-hla-typing-qc-pitfalls': check_hla_qc,
    '19-02-mixcr-vdj-cdr3-assembly': check_mixcr,
    '19-02-trust4-bulk-rnaseq-de-novo': check_trust4,
    '19-02-airr-productive-clonality-diversity': check_airr,
    '19-03-changeo-immcantation-shm-lineage': check_changeo,
    '19-03-dandelion-scvdj-doublet-filter': check_dandelion,
    '19-03-screpertoire-clonal-trajectory': check_screpertoire,
    '19-04-netmhcpan41-ba-vs-el-architecture': check_netmhcpan,
    '19-04-percentile-rank-vs-ic50-bias': check_rank_bias,
    '19-04-dai-mutant-vs-wildtype-anchors': check_dai,
    '19-05-gliph2-local-global-clustering': check_gliph2,
    '19-05-tcrdist-cdr123-metaclonotype': check_tcrdist,
    '19-05-tcr-pmhc-unseen-epitope-wall': check_unseen_wall,
    '19-06-neoantigen-5gate-funnel': check_5gate,
    '19-06-unexpressed-dna-mutation-trap': check_unexpressed,
    '19-06-clonal-ccf-lohhla-priority': check_ccf_priority,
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
                topic19_image_embeds=embeds, broken_links=broken, checks=checks)


def run():
    OUT.mkdir(parents=True, exist_ok=True)
    articles = {}
    for ch in TOPIC.glob('0[1-6]-*.md'):
        txt = ch.read_text(encoding='utf-8')
        for m in re.finditer(r'assets/(19-[^)]+?)\.svg', txt):
            articles[m.group(1)] = txt

    svgs = sorted(OUT.glob('19-*.svg'))
    expected = sorted(AUDITS)
    actual = [p.stem for p in svgs]
    missing = [name for name in expected if name not in actual]
    unexpected = [name for name in actual if name not in expected]
    previews = Path(tempfile.mkdtemp(prefix='immuno-svg-audit-'))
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
    (OUT / 'immuno-figures-validation.json').write_text(
        json.dumps(dict(renderer='librsvg / Pango (fc-match=Noto Sans CJK SC)', summary=summary,
                        missing_figures=missing, unexpected_figures=unexpected, checks=results),
                   ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    md = audit_markdown(ROOT)
    (OUT / 'markdown-links-validation.json').write_text(json.dumps(md, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')

    print(json.dumps(summary, ensure_ascii=False, indent=2))
    print(f"Markdown: {md['markdown_files']} files, {md['internal_link_count']} internal links "
          f"({md['image_embed_count']} images), {len(md['broken_links'])} broken, "
          f"{md['topic19_image_embeds']} Topic 19 article embeds.")
    ok = (not missing and not unexpected and summary['scientific_figures_passed'] == len(expected)
          and summary['audit_error_count'] == 0 and all(summary[k] == 0 for k in ISSUES)
          and not md['broken_links'] and md['topic19_image_embeds'] == len(expected))
    print('PASS: all Topic 19 SVG checks and Wiki Markdown link checks passed.' if ok
          else 'FAIL: see immuno-figures-validation.json and markdown-links-validation.json.')
    return 0 if ok else 1


if __name__ == '__main__':
    raise SystemExit(run())
