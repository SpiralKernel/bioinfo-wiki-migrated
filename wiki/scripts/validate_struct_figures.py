#!/usr/bin/env python3
"""Validate Topic 08 (Protein Structure Prediction & Functional Design) SVGs and all Wiki Markdown links.

Run with /usr/bin/python3 (PyGObject, librsvg/Pango, cairo) and pandoc.
Both JSON reports are written before returning a failing status for audit issues.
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

TOPIC = ROOT / '08-蛋白质结构预测与功能设计'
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


def ramachandran_twilight(c, m):
    rama = m['ramachandran']
    regs = rama['regions']
    c.equal('Ramachandran helical/sheet centers',
            [regs['right_handed_alpha']['center'], regs['beta_sheet']['center'], regs['left_handed_alpha']['center']],
            [[-57, -47], [-130, 135], [60, 45]])
    c.equal('Proline phi lock & twilight zone interval',
            [rama['exceptions']['Pro_phi_deg'], m['twilight_zone']['identity_pct']], [-60, [20, 35]])
    c.check('Twilight schematic flags set',
            bool(m['twilight_zone']['alignment_length_dependent']) and bool(m['twilight_zone']['schematic']))
    c.contains('labels', '-57', '-130', '20', '35')
    c.contains('article', '-57', '-130', '20%–35%', 'cis')


def rmsd_vs_tmscore(c, m):
    dists = m['alignment']['distances_A']
    rmsd = math.sqrt(sum(d * d for d in dists) / len(dists))
    d0 = m['tm_score']['d0_A']
    contribs = [1.0 / (1.0 + (d / d0) ** 2) for d in dists]
    tm = sum(contribs) / len(dists)
    gdt = sum(m['gdt_ts']['hit_pct']) / 4.0

    c.close('RMSD, TM-score contribs/total, GDT_TS exact values',
            [m['rmsd']['rmsd_A'], m['tm_score']['score'], m['gdt_ts']['score_pct']] + m['tm_score']['contributions'],
            [rmsd, tm, gdt] + contribs)
    c.equal('Site 5 C-terminus and toy-vs-threshold scope',
            [m['alignment']['tail_terminus'], m['tm_score']['fold_thresholds_apply_to_toy_example']],
            ['C', False])
    c.contains('labels', '4.4944', '0.7606', '80.0%', '位点 5 (C 端柔性示例)')
    c.contains('article', '4.4944', '0.7606', '80.0%', '\\frac{16}{17}', 'C 端柔性游离尾巴')


def homology_vs_dl(c, m):
    mol = m['molprobity']
    c.equal('MolProbity reference targets & MODELLER metric',
            [mol['favored_pct']['value'], mol['outliers_pct']['value'], mol['clashscore']['value'],
             m['template_modeling']['model_selection']['metric']],
            [98, 0.2, 5, 'DOPE'])
    c.contains('labels', '98%', '0.2%', 'DOPE', 'MolProbity')
    c.contains('article', '98%', '0.2%', 'Clashscore', 'DOPE', 'GMQE', 'QMEANDisCo')


def af2_af3_arch(c, m):
    c.equal('AF2 Evoformer blocks & AF3 Pairformer trunk',
            [m['alphafold2']['evoformer']['blocks'], m['alphafold2']['structure_module']['method'], m['alphafold3']['trunk']],
            [48, 'IPA', 'Pairformer'])
    c.contains('labels', '48', 'Evoformer', 'IPA', 'Pairformer')
    c.contains('article', '48 层', 'Evoformer', 'Pairformer', '三角乘法更新')


def plddt_pae(c, m):
    bands = [(b['min'], b['max']) for b in m['plddt']['bands']]
    c.equal('pLDDT four contiguous partitions [100..0]', bands, [(90, 100), (70, 90), (50, 70), (0, 50)])
    pae = m['pae']
    c.equal('PAE axis convention, domain pLDDT & block bounds',
            [pae['axes']['x'], pae['axes']['y'], pae['domain_plddt']['D1'], pae['domain_plddt']['D2'],
             pae['within_domain']['value_A'], pae['across_domains']['value_A']],
            ['scored residue', 'alignment reference residue', 93, 93, 2, 25])
    c.contains('labels', '93', '25', 'pLDDT')
    c.contains('article', '93', '25 Å', '< 2 Å', '横轴为待评估残基')


def iptm_ranking_trap(c, m):
    r = m['ranking']
    a, b = r['complexes']['A'], r['complexes']['B']
    exp_a = 0.8 * a['ipTM'] + 0.2 * a['pTM']
    exp_b = 0.8 * b['ipTM'] + 0.2 * b['pTM']
    c.close('AF2-Multimer 0.8*ipTM + 0.2*pTM ranking calculation',
            [a['ranking'], b['ranking']], [exp_a, exp_b])
    c.equal('AF3 extra ranking separated & max-msa 16:32 flag',
            [r['af3_complex_ranking']['applied_to_examples'], m['msa_subsampling']['colabfold_max_msa']],
            [False, '16:32'])
    c.contains('labels', '0.370', '0.844', '16:32', '低界面置信')
    c.contains('article', '0.370', '0.844', '16:32', 'fraction\\_disordered', '低界面置信候选')


def esm_llr(c, m):
    ex = m['zero_shot']['examples']
    expected_llrs = [math.log(row['p_mut'] / row['p_wt']) for row in ex]
    c.close('Zero-shot LLR ln(P_mut/P_wt) exact match', [row['llr'] for row in ex], expected_llrs)
    c.equal('Site 4 illustrative label & relative-compatibility interpretations',
            [m['mlm']['masked_position_label'], ex[0]['interpretation'], ex[1]['interpretation']],
            ['第 4 位示例', '模型显著不偏好', '高上下文相容'])
    c.contains('labels', '-2.7726', '+0.6931', '第 4 位示例')
    c.contains('article', '-2.7726', '+0.6931', 'masked-marginals')


def orphan_esmfold(c, m):
    pp = m['precision_plot']
    c.equal('Positive MSA=1 axis tick (no log 0) & MSA-free ESMFold',
            [pp['depth_ticks'][0], pp['display_tick_labels'][0], pp['esmfold_input_msa']],
            [1, '仅查询/无额外同源 (MSA=1)', False])
    c.contains('labels', 'MSA=1', 'ESMFold', '1,500')
    c.contains('article', 'ESMFold', '仅查询序列')


def foldseek_3di(c, m):
    enc, sp, tw = m['encoding'], m['speedup'], m['twilight']
    c.equal('3Di 20-state alphabet, 1e4-1e5x speedup & TM-score normalization',
            [enc['alphabet_sizes']['AA'], enc['alphabet_sizes']['three_di'], sp['factor_range'],
             tw['evalue_lt'], tw['tm_score_min'], tw['tm_score_normalization']],
            [20, 20, [10000, 100000], 0.001, 0.5, {'qtmscore': 'query length', 'ttmscore': 'target length'}])
    c.contains('labels', '3Di', '20', '0.50')
    c.contains('article', '3Di', '虚拟中心', '有损离散化', 'qtmscore', '1e-3')


def diffdock_posebusters(c, m):
    c.equal('DiffDock confidence != Kd & PoseBusters -l RMSD validation scope',
            [m['diffdock']['confidence_is_kd'], m['posebusters']['geometric_reference_rmsd_A_lt'],
             m['posebusters']['rmsd_validation']['reference_ligand_option']],
            [False, 2, '-l'])
    c.contains('labels', 'Vina', 'DiffDock', 'PoseBusters')
    c.contains('article', 'DiffDock', 'PoseBusters', 'smina', '-l')


def docking_thermo(c, m):
    t = m['thermodynamics']
    rt = t['R_kcal_per_mol_K'] * t['temperature_K']
    c0 = t['standard_state_M']
    dgs = [rt * math.log(kd / c0) for kd in t['Kd_M']]
    diff = dgs[1] - dgs[0]
    c.close('Exact RT=0.59248368, dG (-8.1855, -12.2782) & diff (-4.0927)',
            [t['RT_kcal_per_mol'], t['deltaG_kcal_per_mol'][0], t['deltaG_kcal_per_mol'][1],
             t['deltaG_difference_kcal_per_mol']],
            [rt, dgs[0], dgs[1], diff])
    c.equal('Standard state 1 M, Kd ratio 1000 & four scoring limits',
            [c0, t['Kd_ratio'], len(m['receptor']) >= 2 and len(m['scoring_limits'])],
            [1.0, 1000, 5])
    c.contains('labels', '0.5925', '-8.1855', '-12.2782', '4.0927')
    c.contains('article', '0.59248368', '0.5925', '-8.1855', '-12.2782', '4.0927')


def vs_ef1_pains(c, m):
    r = m['ranking']
    ef = (r['top_actives'] / r['top_count']) / (r['known_actives'] / r['library_size'])
    rand_exp = r['top_count'] * (r['known_actives'] / r['library_size'])
    c.close('EF1% = 40.0x and random expectation = 0.5',
            [r['ef_1_percent'], r['random_expected_actives']], [ef, rand_exp])
    c.equal('PAINS policy alert+log without automatic blind exclusion',
            m['workflow']['pains']['automatic_exclusion'], False)
    c.contains('labels', '40.0', 'PAINS', 'PoseBusters')
    c.contains('article', '40.0', '0.5', 'PAINS', 'BEDROC')


def md_forcefield(c, m):
    s = m['sampling']
    step_fs = m['integration']['step_fs']
    steps = int(round((s['duration_ns'] * 1e-9) / (step_fs * 1e-15)))
    frames = int(round((s['duration_ns'] * 1000) / s['save_interval_ps']))
    c.equal('MD 100 ns @ 2 fs = 50,000,000 steps & 10 ps interval = 10,000 frames',
            [s['integration_steps'], s['trajectory_frames'], m['integration']['empirical_rule']['step_fs_above']],
            [steps, frames, 1])
    c.equal('NPT keeps heavy_atom_restraints=True; Production False; both keep HBonds',
            [(st['name'], st.get('heavy_atom_restraints'), st.get('bond_constraints')) for st in m['stages'][-2:]],
            [('NPT', True, 'HBonds'), ('Production', False, 'HBonds')])
    c.contains('labels', '10,000', 'HBonds', 'NPT')
    c.contains('article', '50,000,000', '10,000', 'MonteCarloBarostat', 'CustomExternalForce')


def md_pbc_rmsd(c, m):
    coords = m['coordinates']
    c.equal('Illustrative 101-point curve with PBC artifact 45->2 at 56 ns',
            [len(coords['time_ns']), coords['ligand_rmsd_raw_A'][56], coords['ligand_rmsd_corrected_A'][56],
             m['illustrative_sampling']['production_example_save_interval_ps'],
             m['alignment']['rmsd_axis_label'], m['pbc_order']],
            [101, 45, 2.0, 10, '骨架叠合后配体 RMSD (Å)', ['unwrap', 'center', 'wrap']])
    c.contains('labels', '骨架叠合后配体 RMSD (Å)', '45', 'PBC')
    c.contains('article', '45 Å', '101 点', '骨架叠合', 'nojump')


def mmgbsa_vs_fep(c, m):
    c.equal('MM/GBSA cannot convert to Kd; FEP lambda [0,1] RMSE ~1.0 kcal/mol',
            [m['endpoint']['convert_directly_to_Kd'], m['alchemical']['lambda_interval'],
             m['alchemical']['approximate_relative_RMSE_kcal_mol']],
            [False, [0, 1], 1.0])
    c.contains('labels', 'MM/GBSA', 'FEP', '-50', '1.0')
    c.contains('article', 'MM/GBSA', 'FEP', '~1.0 kcal/mol', 'BAR/MBAR')


def rfdiff_mpnn_loop(c, m):
    ds = m['design_scale']
    c.equal('1000 x 8 = 8000 design scale (separate from 100 CLI script)',
            [ds['backbones'] * ds['sequences_per_backbone'], ds['total_sequences'],
             ds['separate_script_example_backbones'], m['stages'][2]['scRMSD_lt_A'],
             m['stages'][2]['pLDDT_gt'], m['stages'][2]['binder_interface']['method']],
            [8000, 8000, 100, 2.0, 85, 'AF2-Multimer'])
    c.contains('labels', '8,000', 'scRMSD', 'ipTM')
    c.contains('article', '8,000', '100', 'scRMSD', 'RoseTTAFold', '--chain_id_jsonl')


def ddg_tradeoff(c, m):
    f = m['folding']
    wt = f['wild_type']
    calc = [v['dG'] - wt for v in f['variants']]
    c.close('ddG_fold = dG_mut - dG_wt gives -2.5 and +3.5 kcal/mol',
            [v['ddG'] for v in f['variants']], calc)
    c.equal('Protected radius illustrative & tool sign reversal warning',
            [f['tool_sign_can_be_reversed'], m['tradeoff']['protected_radius_is_illustrative']],
            [True, True])
    c.contains('labels', '-2.5', '+3.5', '85')
    c.contains('article', '-2.5', '+3.5', '5–8 Å', 'RepairPDB')


def dms_wetlab_gate(c, m):
    preds = {tuple(p['methods']): p for p in m['predictors']}
    gate0 = m['wet_lab_gates'][0]
    c.equal('AlphaMissense classified separately & soluble yield separated from SEC',
            [preds[('AlphaMissense',)]['score'], gate0['soluble_expression']['readouts'],
             gate0['size_exclusion']['checks']],
            ['human missense variant pathogenicity', ['soluble yield', 'soluble titer'],
             ['aggregation', 'oligomeric state']])
    c.contains('labels', 'AlphaMissense', 'SEC', 'nanoDSF', 'SPR')
    c.contains('article', 'AlphaMissense', 'ProteinGym', 'nanoDSF', 'SPR / BLI')


AUDITS = {
    '08-01-ramachandran-and-twilight-zone': ramachandran_twilight,
    '08-01-rmsd-vs-tmscore-math': rmsd_vs_tmscore,
    '08-01-homology-modeling-vs-dl-era': homology_vs_dl,
    '08-02-af2-evoformer-and-af3-diffusion': af2_af3_arch,
    '08-02-plddt-bands-and-pae-blocks': plddt_pae,
    '08-02-iptm-ranking-trap-and-msa-subsampling': iptm_ranking_trap,
    '08-03-esm-plm-and-zero-shot-llr': esm_llr,
    '08-03-orphan-genes-esmfold-vs-af2': orphan_esmfold,
    '08-03-foldseek-3di-alphabet-and-speed': foldseek_3di,
    '08-04-diffdock-vs-vina-and-posebusters': diffdock_posebusters,
    '08-04-docking-search-vs-scoring-trap': docking_thermo,
    '08-04-virtual-screening-ef1-and-pains': vs_ef1_pains,
    '08-05-md-forcefield-and-nvt-npt-pipeline': md_forcefield,
    '08-05-pbc-wrapping-rmsd-rmsf-rg': md_pbc_rmsd,
    '08-05-mmgbsa-vs-fep-binding-energy': mmgbsa_vs_fep,
    '08-06-rfdiffusion-proteinmpnn-af2-loop': rfdiff_mpnn_loop,
    '08-06-ddg-stability-sign-and-tradeoff': ddg_tradeoff,
    '08-06-variant-effect-dms-and-wetlab-gate': dms_wetlab_gate,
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
            if kind == 'Image' and source in article_images and target.parent == OUT and target.match('08-*.svg'):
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
        topic_08_article_image_link_count=sum(map(len, embeds.values())),
        topic_08_article_images=embeds, topic_08_article_image_errors=embed_errors,
        broken_links=broken, checks=checks,
    )


def audit_figures(articles, preview_dir):
    rows = []
    paths = sorted(OUT.glob('08-*.svg'))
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
    with tempfile.TemporaryDirectory(prefix='struct-figure-review-') as preview:
        figures = audit_figures(articles, Path(preview))
    markdown = audit_markdown(articles)
    geometry.write_json(OUT / 'struct-figures-validation.json', figures)
    geometry.write_json(OUT / 'markdown-links-validation.json', markdown)

    summary = figures['summary']
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    print(f"Markdown: {markdown['markdown_files']} files, {markdown['internal_link_count']} internal links "
          f"({markdown['internal_image_count']} images), {markdown['broken_internal_link_count']} broken, "
          f"{markdown['topic_08_article_image_link_count']} Topic 08 article embeds.")
    failed = (
        figures['missing_figures'] or figures['unexpected_figures']
        or summary['scientific_figures_passed'] != summary['expected_svg_count']
        or summary['rendered_count'] != summary['expected_svg_count']
        or any(summary[key] for key in ISSUES)
        or markdown['broken_links'] or markdown['topic_08_article_image_errors']
        or markdown['topic_08_article_image_link_count'] != summary['expected_svg_count']
    )
    if failed:
        print('FAIL: see struct-figures-validation.json and markdown-links-validation.json.')
        return 1
    print('PASS: all Topic 08 SVG checks and Wiki Markdown link checks passed.')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
