#!/usr/bin/env python3
"""Validate Topic 18 (Systems Biology & Metabolic Flux Modeling) SVGs and all Wiki Markdown links.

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

TOPIC = ROOT / '18-系统生物学与代谢通量建模'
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


def check_carveme(c, m):
    c.equal('CarveMe (Machado 2018), top-down, BiGG',
            [m['carveme_ref'], m['approach'], m['namespace']],
            ['Machado et al., Nucleic Acids Res 2018', 'Top-down carving', 'BiGG Models'])
    c.contains('labels', 'CarveMe', 'BiGG', 'DIAMOND', 'HMMER')
    c.contains('article', 'CarveMe', 'BiGG', 'DIAMOND', 'HMMER')


def check_gpr(c, m):
    c.equal('GPR AND/OR min/max-sum',
            [m['operators'], m['complex_expression'], m['isoenzyme_expression']],
            [['AND', 'OR'], 'min', 'max / sum'])
    c.contains('labels', 'GPR', 'AND', 'OR', 'min', 'SBML')
    c.contains('article', 'GPR', 'AND', 'OR', 'min', 'SBML')


def check_memote(c, m):
    c.equal('MEMOTE (Lieven 2020) mass balance & EGC detection',
            [m['memote_ref'], m['test_name'], m['sbml_spec'], m['detects_egc']],
            ['Lieven et al., Nat Biotechnol 2020', 'test_reaction_mass_balance', 'SBML Level 3 fbc', True])
    c.contains('labels', 'MEMOTE', 'test_reaction_mass_balance', 'EGC', 'SBML Level 3 fbc')
    c.contains('article', 'MEMOTE', 'test_reaction_mass_balance', 'EGC', 'SBML Level 3 fbc')


def check_fba_sv0(c, m):
    c.equal('COBRApy (Ebrahim 2013), Sv=0, BOF',
            [m['cobrapy_ref'], m['steady_state_eq'], m['objective']],
            ['Ebrahim et al., BMC Syst Biol 2013', 'S*v = 0', 'BOF (Biomass Objective Function)'])
    c.contains('labels', 'COBRApy', 'S·v = 0', 'BOF', 'Ebrahim')
    c.contains('article', 'COBRApy', 'BOF', 'Ebrahim')


def check_pfba(c, m):
    c.equal('pFBA min sum(|v_i|), GECKO/ecModel',
            [m['method'], m['pfba_objective'], m['advanced_model']],
            ['pFBA', 'min sum(|v_i|)', 'GECKO / ecModel'])
    c.contains('labels', 'pFBA', 'Alternative Optima', 'min Σ |v_i|', 'GECKO')
    c.contains('article', 'pFBA', 'Alternative Optima', 'GECKO')


def check_fva(c, m):
    c.equal('FVA 0.90-0.99 fraction of optimum, loopless=True',
            [m['fraction_of_optimum_range'], m['loopless_flag'], m['unbounded_loop_bounds']],
            [[0.90, 0.99], 'loopless=True', [-1000, 1000]])
    c.contains('labels', 'FVA', 'loopless', '[-1000, +1000]')
    c.contains('article', 'FVA', 'loopless', '[-1000, +1000]')


def check_sl_ko(c, m):
    c.equal('Essentiality <5-10% WT, Gap-filling BLASTP/Pfam',
            [m['essentiality_cutoff_pct'], m['synthetic_lethality'], m['gapfilling_requires']],
            [[5, 10], True, ['BLASTP', 'Pfam']])
    c.contains('labels', '5%–10%', 'Synthetic Lethality', 'BLASTP', 'Pfam')
    c.contains('article', '5%–10%', 'Synthetic Lethality', 'BLASTP', 'Pfam')


def check_optknock(c, m):
    c.equal('OptKnock (Burgard 2003) 2-5 knockouts, growth coupling',
            [m['optknock_ref'], m['knockouts_typical'], m['growth_coupled']],
            ['Burgard et al., Biotechnol Bioeng 2003', [2, 5], True])
    c.contains('labels', 'OptKnock', 'Burgard', '2–5', 'Production Envelope')
    c.contains('article', 'OptKnock', 'Burgard', '2–5', 'Production Envelope')


def check_flux_sampling(c, m):
    c.equal('ACHR & OptGpSampler (Megchelenbrink 2014), 5000-10000 samples',
            [m['samplers'], m['sampler_ref'], m['typical_n_samples']],
            [['ACHR', 'OptGpSampler'], 'Megchelenbrink et al., PLoS One 2014', [5000, 10000]])
    c.contains('labels', 'ACHR', 'OptGpSampler', '5,000–10,000', 'Megchelenbrink')
    c.contains('article', 'ACHR', 'OptGpSampler', '5,000–10,000', 'Megchelenbrink')


def check_13c_splitting(c, m):
    c.equal('[1,2-13C2]-Glucose EMP M+2 vs oxPPP M+1',
            [m['tracer'], m['emp_signature'], m['oxppp_signature']],
            ['[1,2-13C2]-Glucose', 'M+2', 'M+1'])
    c.contains('labels', '[1,2-13C2]', 'M+2', 'M+1', 'oxPPP', 'MID')
    c.contains('article', '[1,2-13C2]', 'M+2', 'M+1', 'oxPPP', 'MID')


def check_emu(c, m):
    c.equal('EMU (Antoniewicz 2007), 2^k, INCA/Metran/OpenFLUX2',
            [m['emu_ref'], m['isotopomer_scaling'], m['software']],
            ['Antoniewicz et al., Metab Eng 2007', '2^k', ['INCA', 'Metran', 'OpenFLUX2']])
    c.contains('labels', 'EMU', 'Antoniewicz', 'INCA', 'Metran', 'OpenFLUX2')
    c.contains('article', 'EMU', 'Antoniewicz', 'INCA', 'Metran', 'OpenFLUX2')


def check_inst_mfa(c, m):
    c.equal('INST-MFA, 1.1% natural 13C, chi-square test',
            [m['method'], m['natural_13c_pct'], m['validation_test']],
            ['INST-MFA', 1.1, 'chi-square goodness-of-fit'])
    c.contains('labels', 'INST-MFA', '1.1%', 'χ²')
    c.contains('article', 'INST-MFA', '1.1%', 'χ²')


def check_tellurium(c, m):
    c.equal('Tellurium (Choi 2018), Antimony->SBML->libRoadRunner CVODE',
            [m['tellurium_ref'], m['pipeline'], m['solver']],
            ['Choi et al., BioSystems 2018', ['Antimony', 'SBML', 'libRoadRunner'], 'CVODE (BDF)'])
    c.contains('labels', 'Tellurium', 'Antimony', 'SBML', 'libRoadRunner', 'CVODE')
    c.contains('article', 'Tellurium', 'Antimony', 'SBML', 'libRoadRunner', 'CVODE')


def check_ode_ssa(c, m):
    c.equal('ODE N>>100-1000 vs SSA (Gillespie) 1-2 DNA / 5-20 mRNA',
            [m['ode_valid_copies_gt'], m['low_copy_mrna'], m['dna_copies'], m['ssa_algorithm']],
            [[100, 1000], [5, 20], [1, 2], 'Gillespie SSA'])
    c.contains('labels', 'ODE', 'Gillespie', '1–2', '5–20')
    c.contains('article', 'ODE', 'Gillespie', '1–2', '5–20')


def check_combine(c, m):
    c.equal('COMBINE .omex = SBML + SED-ML + KiSAO',
            [m['archive_extension'], m['components'], m['algorithm_ontology']],
            ['.omex', ['SBML', 'SED-ML', 'Data/Manifest'], 'KiSAO'])
    c.contains('labels', 'COMBINE', '.omex', 'SBML', 'SED-ML', 'KiSAO')
    c.contains('article', 'COMBINE', '.omex', 'SBML', 'SED-ML', 'KiSAO')


def check_sloppy(c, m):
    c.equal('Sloppy (Gutenkunst 2007) FIM eigenvalues spanning 6-12 decades',
            [m['sloppy_ref'], m['matrix'], m['eigenvalue_decades_span']],
            ['Gutenkunst et al., PLoS Comput Biol 2007', 'Fisher Information Matrix (FIM)', [6, 12]])
    c.contains('labels', 'Gutenkunst', 'FIM', 'Stiff', 'Sloppy')
    c.contains('article', 'Gutenkunst', 'FIM', 'Stiff', 'Sloppy')


def check_identifiability(c, m):
    c.equal('Profile likelihood (Raue 2009), delta chi2 = 3.84',
            [m['profile_ref'], m['chi2_95_cutoff'], len(m['types'])],
            ['Raue et al., Bioinformatics 2009', 3.84, 3])
    c.contains('labels', 'Profile Likelihood', '3.84', '结构不可辨识', '实际不可辨识')
    c.contains('article', 'Profile Likelihood', '结构不可辨识', '实际不可辨识', 'Raue')


def check_ensemble(c, m):
    c.equal('Ensemble 500-1000 samples, OED FIM D-optimal, DBTL',
            [m['ensemble_samples_k'], m['oed_criterion'], m['loop_framework']],
            [[500, 1000], 'FIM D-optimal / Mutual Information', 'DBTL'])
    c.contains('labels', 'Ensemble', '500–1,000', 'FIM', 'DBTL')
    c.contains('article', 'Ensemble Modeling', '500–1,000', 'FIM')


AUDITS = {
    '18-01-gem-bottomup-vs-carveme-topdown': check_carveme,
    '18-01-gpr-boolean-and-or-rules': check_gpr,
    '18-01-memote-mass-charge-egc-qc': check_memote,
    '18-02-stoichiometric-sv0-biomass-bof': check_fba_sv0,
    '18-02-fba-multiple-optima-vs-pfba': check_pfba,
    '18-02-fva-flux-variability-bottlenecks': check_fva,
    '18-03-single-vs-double-knockout-synthetic-lethality': check_sl_ko,
    '18-03-optknock-bilevel-growth-coupling': check_optknock,
    '18-03-flux-sampling-achr-optgpsampler': check_flux_sampling,
    '18-04-13c-isotopomer-splitting-parallel-pathways': check_13c_splitting,
    '18-04-antoniewicz-emu-decomposition': check_emu,
    '18-04-inst-mfa-nonstationary-pools': check_inst_mfa,
    '18-05-tellurium-antimony-sbml-roadrunner': check_tellurium,
    '18-05-ode-deterministic-vs-ssa-stochastic': check_ode_ssa,
    '18-05-sedml-combine-omex-reproducibility': check_combine,
    '18-06-sloppy-fim-eigenvalue-spectrum': check_sloppy,
    '18-06-structural-vs-practical-identifiability': check_identifiability,
    '18-06-profile-likelihood-vs-bayesian-ensemble': check_ensemble,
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
                topic18_image_embeds=embeds, broken_links=broken, checks=checks)


def run():
    OUT.mkdir(parents=True, exist_ok=True)
    articles = {}
    for ch in TOPIC.glob('0[1-6]-*.md'):
        txt = ch.read_text(encoding='utf-8')
        for m in re.finditer(r'assets/(18-[^)]+?)\.svg', txt):
            articles[m.group(1)] = txt

    svgs = sorted(OUT.glob('18-*.svg'))
    expected = sorted(AUDITS)
    actual = [p.stem for p in svgs]
    missing = [name for name in expected if name not in actual]
    unexpected = [name for name in actual if name not in expected]
    previews = Path(tempfile.mkdtemp(prefix='sysbio-svg-audit-'))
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
    (OUT / 'sysbio-figures-validation.json').write_text(
        json.dumps(dict(renderer='librsvg / Pango (fc-match=Noto Sans CJK SC)', summary=summary,
                        missing_figures=missing, unexpected_figures=unexpected, checks=results),
                   ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    md = audit_markdown(ROOT)
    (OUT / 'markdown-links-validation.json').write_text(json.dumps(md, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')

    print(json.dumps(summary, ensure_ascii=False, indent=2))
    print(f"Markdown: {md['markdown_files']} files, {md['internal_link_count']} internal links "
          f"({md['image_embed_count']} images), {len(md['broken_links'])} broken, "
          f"{md['topic18_image_embeds']} Topic 18 article embeds.")
    ok = (not missing and not unexpected and summary['scientific_figures_passed'] == len(expected)
          and summary['audit_error_count'] == 0 and all(summary[k] == 0 for k in ISSUES)
          and not md['broken_links'] and md['topic18_image_embeds'] == len(expected))
    print('PASS: all Topic 18 SVG checks and Wiki Markdown link checks passed.' if ok
          else 'FAIL: see sysbio-figures-validation.json and markdown-links-validation.json.')
    return 0 if ok else 1


if __name__ == '__main__':
    raise SystemExit(run())
