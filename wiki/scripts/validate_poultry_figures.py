#!/usr/bin/env python3
"""Validate Topic 13 (Layer Chicken Genomics & Breeding) SVGs and all Wiki Markdown links.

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

TOPIC = ROOT / '13-蛋鸡遗传育种与生信实战'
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


def check_macro_micro(c, m):
    c.equal('Chicken 2n=78 (~1.05 Gb), 38 autosome pairs, micro 5-15 cM/Mb',
            [m['genome_gb'], m['diploid_2n'], m['autosome_pairs'], m['micro_recomb_cm_mb']],
            [1.05, 78, 38, [5, 15]])
    c.contains('labels', '2n=78', '1.05 Gb', '5–15+ cM/Mb', '50–65%')
    c.contains('article', '1.05 Gb', '2n = 78', '1–3 cM/Mb', '5–15+ cM/Mb')


def check_grcg7w_ggswu1(c, m):
    c.equal('GGswu1 T2T recovered 6 missing dot chromosomes, GRCg7w lacks chrW',
            [m['ggswu1_recovered_dot_chromosomes'], m['grcg7w_missing_chrW']],
            [6, True])
    c.contains('labels', 'GRCg7w', 'GRCg7b', 'GGswu1', 'chrW', 'Liftoff')
    c.contains('article', 'GRCg7w', 'GRCg7b', 'GGswu1', 'chrW', 'Liftoff')


def check_zw_dosage(c, m):
    c.equal('Chicken ZZ/ZW M:F ~ 1.2-1.5x and female Z:A ~ 0.5-0.7',
            [m['male_karyotype'], m['female_karyotype'], m['z_mf_ratio_range'], m['female_za_ratio']],
            ['ZZ', 'ZW', [1.2, 1.5], [0.5, 0.7]])
    c.contains('labels', '1.2–1.5×', '0.5–0.7', 'MHM', 'HINTW')
    c.contains('article', '1.2–1.5', '0.5–0.7', 'MHM', 'HINTW', 'DMRT1')


def check_chrz_vcf(c, m):
    c.equal('PLINK --chr-set 38, female chrZ depth 0.5x vs male 1.0x',
            [m['plink_chr_set'], m['female_chrz_depth_ratio'], m['male_chrz_depth_ratio']],
            [38, 0.5, 1.0])
    c.contains('labels', '--chr-set 38', '-ploidy 1', '0.5×', '~ sex +')
    c.contains('article', '--chr-set 38', '-ploidy 1', '0.5×', '~ sex + group')


def check_domestication(c, m):
    c.equal('Wang 2020 863 genomes, G. g. spadiceus ancestor, BCDO2 donor G. sonneratii',
            [m['wang_2020_genomes'], m['primary_ancestor']],
            [863, 'Gallus gallus spadiceus'])
    c.contains('labels', '863', 'spadiceus', 'BCDO2', 'White Leghorn')
    c.contains('article', '863', 'spadiceus', 'BCDO2', 'White Leghorn')


def check_chips_imputation(c, m):
    c.equal('Affymetrix 600K / Chinese 55K / 1x imputation >98%, pureline Ne 40-100',
            [m['imputation_accuracy_pct'], m['pureline_ne_range']], [98, [40, 100]])
    c.contains('labels', '600K', '55K', '98%', '40–100', 'DR2')
    c.contains('article', '600K', '55K', '98%', '40–100', 'DR2')


def check_vldlr_axis(c, m):
    c.equal('Liver-ovary axis with chrZ VLDLR restricted ovulator ro mutant',
            [len(m['endocrine_axis']), m['mutant_model']],
            [3, 'Restricted Ovulator (ro) on chrZ VLDLR'])
    c.contains('labels', 'VTG1/2/3', 'APOVLDLII', 'VLDLR', 'chrZ', 'ro')
    c.contains('article', 'VTG1', 'APOVLDLII', 'VLDLR', 'chrZ', 'ro')


def check_rrm_100w(c, m):
    c.equal('100 weeks (700 days, 500+ eggs) and 2-4 order Legendre RRM',
            [m['target_weeks'], m['target_days'], m['target_eggs_gt'], m['legendre_orders']],
            [100, 700, 500, [2, 4]])
    c.contains('labels', '100', '500', 'Legendre', 'RRM', '2–4')
    c.contains('article', '100 周龄', '700 日龄', '500+', 'Legendre', 'RRM')


def check_blue_egg_fmo3(c, m):
    c.equal('Blue egg chr1 SLCO1B3 4.2 kb EAV-HP and chr8 FMO3 T329S fishy taint',
            [m['blue_egg']['size_kb'], m['blue_egg']['gene'], m['fishy_taint']['gene'], m['fishy_taint']['mutation']],
            [4.2, 'SLCO1B3', 'FMO3', 'T329S'])
    c.contains('labels', 'SLCO1B3', '4.2 kb', 'EAV-HP', 'FMO3', 'T329S')
    c.contains('article', 'SLCO1B3', '4.2 kb', 'EAV-HP', 'FMO3', 'T329S')


def check_autosexing_ks(c, m):
    c.equal('ChrZ K 176,324 bp duplication (PRLR/SPEF2) and SLC45A2 S locus 99%',
            [m['k_locus']['duplication_bp'], m['k_locus']['genes'], m['s_locus']['gene']],
            [176324, ['PRLR', 'SPEF2'], 'SLC45A2'])
    c.contains('labels', '176,324 bp', 'PRLR', 'SPEF2', 'ev21', 'SLC45A2')
    c.contains('article', '176,324 bp', 'PRLR', 'SPEF2', 'ev21', 'SLC45A2')


def check_eggshell_oc116(c, m):
    c.equal('18-20 h shell gland calcification, ~2 g calcium, OC116 (MEPE)',
            [m['calcification_hours'], m['daily_calcium_g']], [[18, 20], 2.0])
    c.contains('labels', '18–20', '2 g', 'OC116', 'MEPE', 'CALB1')
    c.contains('article', '18–20', '2 克', 'OC116', 'MEPE', 'CALB1')


def check_quality_keel(c, m):
    w, h = 60.0, 7.5
    hu = 100 * math.log10(h - 1.7 * (w ** 0.37) + 7.57)
    c.check('Haugh Unit formula positive numeric check', 75 < hu < 90, hu=round(hu, 2))
    c.contains('labels', '1.7', '0.37', '7.57', 'Keel Bone Fracture')
    c.contains('article', 'Haugh Unit', '0.37', '7.57', 'Keel Bone Fracture')


def check_four_way_rpc(c, m):
    c.equal('4-way cross (AxB)x(CxD) and typical r_pc range [0.55, 0.85]',
            [m['rpc_typical_range'], len(m['causes_rpc_lt_1'])], [[0.55, 0.85], 3])
    c.contains('labels', 'A×B', 'C×D', '0.55–0.85', 'G×E')
    c.contains('article', 'A × B', 'C × D', '0.55–0.85', 'G×E')


def check_ccps_boa(c, m):
    c.equal('CCPS and BOA phased crossbred genomic evaluation models',
            [len(m['models']), len(m['phasing_tools'])], [2, 3])
    c.contains('labels', 'CCPS', 'BOA', 'AlphaAssign', 'G_BOA')
    c.contains('article', 'CCPS', 'BOA', 'AlphaAssign', '_{BOA}')


def check_rooster_ssgblup(c, m):
    c.equal('Rooster maturity 20-24w vs 60-72w wait, accuracy +35-70%',
            [m['rooster_maturity_weeks'], m['traditional_wait_weeks'], m['accuracy_boost_pct']],
            [[20, 24], [60, 72], [35, 70]])
    c.contains('labels', 'ssGBLUP', '20–24', '35%–70%', 'APY')
    c.contains('article', 'ssGBLUP', '20–24', '35%–70%', 'APY')


def check_rfi_ocs(c, m):
    c.equal('Feed cost 60-70%, 3 RFI covariates, OCS max delta_F 0.5%',
            [m['feed_cost_share_pct'], len(m['rfi_covariates']), m['max_delta_f_pct']],
            [[60, 70], 3, 0.5])
    c.contains('labels', '60%–70%', 'RFI', 'ΔBW', 'OCS', '0.5%')
    c.contains('article', '60%–70%', 'RFI', '0.5%')


def check_chickengtex_skew(c, m):
    c.equal('ChickenGTEx 28 tissues, >7000 samples, ~2.97M cis-eQTLs',
            [m['chickengtex']['tissues'], m['chickengtex']['rna_seq_samples'], m['chickengtex']['cis_eqtls_million']],
            [28, 7000, 2.97])
    c.contains('labels', 'ChickenGTEx', '28', '7,000', '297 万', 'APOVLDLII')
    c.contains('article', 'ChickenGTEx', '28', '7,000', '297 万', 'APOVLDLII')


def check_nucleated_rbc(c, m):
    c.equal('Chicken nucleated RBC markers & snRNA affected',
            [m['avian_nrbc_markers'], m['snrna_also_affected']],
            [['HBA1', 'HBAD', 'HBE1', 'HBBA'], True])
    c.contains('labels', 'HBA1', 'HBAD', 'ACK', 'SoupX', 'Ficoll')
    c.contains('article', 'HBA1', 'HBAD', 'ACK', 'SoupX', 'Ficoll')


def check_chr16_mhc_alv(c, m):
    c.equal('Chr16 MHC-B 92 kb / 19 genes, B21 vs B19, chNHE1 W38',
            [m['mhc_b']['size_kb'], m['mhc_b']['genes'], m['mhc_b']['resistant'], m['mhc_b']['susceptible'], m['alv_target']['residue']],
            [92, 19, 'B21', 'B19', 'W38'])
    c.contains('labels', '92 kb', '19', 'chNHE1', 'W38', 'env')
    c.contains('article', '92 kb', '19', 'chNHE1', 'W38', 'env')


def check_cecal_oviduct(c, m):
    c.equal('Chicken transit 2-4h, host DNA 85-98%, S. Enteritidis',
            [m['transit_hours'], m['host_dna_pct'], m['pathogen']],
            [[2, 4], [85, 98], 'Salmonella Enteritidis'])
    c.contains('labels', '2–4', '85%–98%', 'SCFA', 'S. Enteritidis', 'chrW')
    c.contains('article', '2–4', '85%–98%', 'SCFA', 'S. Enteritidis', 'chrW')


def check_pangenome_pav(c, m):
    c.equal('Chicken pangenome Liftoff >90% & microchromosome GC 50-65%',
            [m['micro_gc_trap_pct'], len(m['pipeline'])], [[50, 65], 3])
    c.contains('labels', 'PanGenie', 'Liftoff', '>90%', '50%–65%')
    c.contains('article', 'PanGenie', 'Liftoff', '>90%', '50%–65%')


def check_alve_catalog(c, m):
    c.equal('Chicken ALVE discordant/split-read breakpoints & chrW requirement',
            [m['elements'], m['requires_chrW']], [['ALVE', 'EAV-HP', 'ev21'], True])
    c.contains('labels', 'ALVE', 'EAV-HP', 'LTR', 'Split-read', 'chrW')
    c.contains('article', 'ALVE', 'EAV-HP', 'LTR', 'Split-reads', 'chrW')


def check_recessive_lethal(c, m):
    c.equal('Homozygote depletion carrier mating 25% expected vs 0 observed',
            [m['scan_method'], m['carrier_mating_expected_hom_pct'], m['observed_live_hom']],
            ['homozygote_depletion', 25, 0])
    c.contains('labels', 'Homozygote Depletion', '25%', 'O = 0', 'OptiSel')
    c.contains('article', 'Homozygote Depletion', '25%', 'O(H/H) = 0', 'Fritz')


def check_sst_inovo(c, m):
    c.equal('SST 10-14 day sperm storage & Day 9 E1S / Day 11-14 hyperspectral',
            [m['sst_sperm_storage_days'], len(m['in_ovo_routes'])], [[10, 14], 2])
    c.contains('labels', 'SST', '10–14+', 'E1S', '400–1000 nm')
    c.contains('article', 'SST', '10–14+', 'E1S', '400–1000 nm')


def check_ige_pecking(c, m):
    c.equal('Muir-Bijma DGE + IGE variance amplification (n-1)^2',
            [m['authors'], m['variance_amplification']], [['William M. Muir', 'Piter Bijma'], '(n - 1)^2 * sigma_AS^2'])
    c.contains('labels', 'Muir', 'Bijma', 'DGE', 'IGE', '(n - 1)²')
    c.contains('article', 'Muir', 'Bijma', 'DGE', 'IGE', '(n - 1)^2')


def check_heat_thi(c, m):
    c.equal('Heat stress THI 70-75 respiratory alkalosis reaction norm',
            [m['thi_threshold_range'], len(m['physiological_cascade'])], [[70, 75], 4])
    c.contains('labels', '70–75', 'THI', 'CO₂', 'HCO₃⁻')
    c.contains('article', '70–75', 'THI', 'CO}_2', 'HCO}_3')


def check_blupf90_hiblup(c, m):
    c.equal('PLINK --chr-set 38, BLUPF90 options & RRM pe pitfall',
            [m['plink_chr_set'], len(m['blupf90_options']), len(m['common_pitfalls'])], [38, 4, 3])
    c.contains('labels', '--chr-set 38', 'pe', 'tunedG 2', 'APY')
    c.contains('article', '--chr-set 38', 'pe', 'tunedG 2', 'APY')


def check_optisel_qtldb(c, m):
    c.equal('OptiSel max delta_F 0.5% & Chicken QTLdb / OMIA / Ensembl VEP',
            [m['max_delta_f_pct'], m['annotation_dbs']], [0.5, ['Chicken QTLdb', 'OMIA', 'Ensembl VEP (GRCg7b)']])
    c.contains('labels', 'OptiSel', '0.5%', 'Chicken QTLdb', 'OMIA', 'VEP')
    c.contains('article', 'OptiSel', '0.5%', 'Chicken QTLdb', 'OMIA', 'VEP')


def check_flhs_multiomics(c, m):
    c.equal('Daily yolk lipid 5-6g, FLHS MTTP/APOB export bottleneck & VTG skew',
            [m['daily_yolk_lipid_g'], len(m['pathways'])], [[5, 6], 3])
    c.contains('labels', '5–6 g', 'FLHS', 'MTTP', 'SREBP1', 'VTG')
    c.contains('article', '5–6 g', 'FLHS', 'MTTP', 'SREBP1', 'VTG')


def check_ibv_anp32a(c, m):
    c.equal('Idoko-Akoh 2023 ANP32A N129I/D130N 9/10 protected, escape ANP32B/E',
            [m['anp32a_edits'], m['low_dose_protected'], m['escape_paralogs']],
            [['N129I', 'D130N'], [9, 10], ['ANP32B', 'ANP32E']])
    c.contains('labels', 'IBV', 'N129I', 'D130N', '9/10', 'ANP32B')
    c.contains('article', 'IBV', 'N129I', 'D130N', '90%', 'ANP32B')


AUDITS = {
    '13-01-chicken-macro-micro-recombination': check_macro_micro,
    '13-01-grcg7w-and-ggswu1-t2t-dots': check_grcg7w_ggswu1,
    '13-02-avian-zw-incomplete-dosage': check_zw_dosage,
    '13-02-chrz-haploid-vcf-and-sex-de': check_chrz_vcf,
    '13-03-chicken-domestication-spadiceus': check_domestication,
    '13-03-layer-snp-chips-imputation-ne': check_chips_imputation,
    '13-04-layer-liver-ovary-vldlr-axis': check_vldlr_axis,
    '13-04-100week-legendre-rrm-curve': check_rrm_100w,
    '13-05-blue-egg-eavhp-and-fmo3-taint': check_blue_egg_fmo3,
    '13-05-feathering-k-and-silver-s-autosexing': check_autosexing_ks,
    '13-06-eggshell-calcification-oc116': check_eggshell_oc116,
    '13-06-egg-quality-and-keel-bone-tradeoff': check_quality_keel,
    '13-07-layer-four-way-cross-and-rpc': check_four_way_rpc,
    '13-07-ccps-and-boa-crossbred-models': check_ccps_boa,
    '13-08-rooster-sex-limited-ssgblup': check_rooster_ssgblup,
    '13-08-rfi-feed-efficiency-and-ocs': check_rfi_ocs,
    '13-09-chickengtex-and-hepatic-vtg-skew': check_chickengtex_skew,
    '13-09-avian-nucleated-rbc-scrna-trap': check_nucleated_rbc,
    '13-10-chr16-minimal-mhc-and-alv-nhe1': check_chr16_mhc_alv,
    '13-10-layer-cecal-oviduct-salmonella-axis': check_cecal_oviduct,
    '13-11-chicken-pangenome-pav-and-liftoff': check_pangenome_pav,
    '13-11-chicken-alve-insertion-catalog': check_alve_catalog,
    '13-12-recessive-lethal-homozygote-depletion': check_recessive_lethal,
    '13-12-sst-fertility-and-inovo-sexing': check_sst_inovo,
    '13-13-laying-hen-ige-feather-pecking': check_ige_pecking,
    '13-13-heat-stress-thi-reaction-norm': check_heat_thi,
    '13-14-blupf90-hiblup-layer-pipeline': check_blupf90_hiblup,
    '13-14-optisel-ocs-and-qtldb-annotation': check_optisel_qtldb,
    '13-15-layer-flhs-fatty-liver-multiomics': check_flhs_multiomics,
    '13-15-ibv-false-layer-and-anp32a': check_ibv_anp32a,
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
    checks = []
    broken = []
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
                topic13_image_embeds=embeds, broken_links=broken, checks=checks)


def run():
    OUT.mkdir(parents=True, exist_ok=True)
    articles = {}
    for ch in TOPIC.rglob('*.md'):
        if ch.name == 'README.md':
            continue
        txt = ch.read_text(encoding='utf-8')
        for m in re.finditer(r'\.\./assets/(13-[^)]+?)\.svg', txt):
            articles[m.group(1)] = txt

    svgs = sorted(OUT.glob('13-*.svg'))
    expected = sorted(AUDITS)
    actual = [p.stem for p in svgs]
    missing = [name for name in expected if name not in actual]
    unexpected = [name for name in actual if name not in expected]
    previews = Path(tempfile.mkdtemp(prefix='poultry-svg-audit-'))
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
    (OUT / 'poultry-figures-validation.json').write_text(
        json.dumps(dict(renderer='librsvg / Pango (fc-match=Noto Sans CJK SC)', summary=summary,
                        missing_figures=missing, unexpected_figures=unexpected, checks=results),
                   ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    md = audit_markdown(ROOT)
    (OUT / 'markdown-links-validation.json').write_text(json.dumps(md, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')

    print(json.dumps(summary, ensure_ascii=False, indent=2))
    print(f"Markdown: {md['markdown_files']} files, {md['internal_link_count']} internal links "
          f"({md['image_embed_count']} images), {len(md['broken_links'])} broken, "
          f"{md['topic13_image_embeds']} Topic 13 article embeds.")
    ok = (not missing and not unexpected and summary['scientific_figures_passed'] == len(expected)
          and summary['audit_error_count'] == 0 and all(summary[k] == 0 for k in ISSUES)
          and not md['broken_links'] and md['topic13_image_embeds'] == len(expected))
    print('PASS: all Topic 13 SVG checks and Wiki Markdown link checks passed.' if ok
          else 'FAIL: see poultry-figures-validation.json and markdown-links-validation.json.')
    return 0 if ok else 1


if __name__ == '__main__':
    raise SystemExit(run())
