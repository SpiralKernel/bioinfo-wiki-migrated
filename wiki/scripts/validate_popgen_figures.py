#!/usr/bin/env python3
"""Audit all 19 population genetics SVGs and internal Markdown links in the wiki.

Run with /usr/bin/python3 scripts/validate_popgen_figures.py.
Geometry uses the system librsvg/Pango via PyGObject and cairo.
Preview PNG files and detailed geometry diagnostics are written under /tmp.
"""
from collections import Counter
from fractions import Fraction
from pathlib import Path
from urllib.parse import unquote, urlsplit
import hashlib
import json
import math
import re
import sys
import xml.etree.ElementTree as E

import cairo
import gi

from plot_popgen_figures import ARTICLES, OUT, ROOT
from sequencing_markdown_links import audit_markdown_links, prose

gi.require_version('Rsvg', '2.0')
from gi.repository import Rsvg

NS = '{http://www.w3.org/2000/svg}'
PREVIEW = Path('/tmp/popgen-figure-review')
GRAPHICS = {'path', 'rect', 'circle', 'ellipse', 'line', 'polygon', 'polyline', 'use'}


def ink_overlap_pixels(handle, viewport, first, second, bounds):
    """Compare rendered masks; ignore faint antialias fringes."""
    left, top, right, bottom = bounds
    left, top = math.floor(left) - 1, math.floor(top) - 1
    width, height = math.ceil(right) - left + 1, math.ceil(bottom) - top + 1
    masks = []
    alpha = 3 if sys.byteorder == 'little' else 0
    for element_id in (first, second):
        surface = cairo.ImageSurface(cairo.FORMAT_ARGB32, width, height)
        context = cairo.Context(surface)
        context.translate(-left, -top)
        handle.render_layer(context, '#' + element_id, viewport)
        surface.flush()
        data, stride = bytes(surface.get_data()), surface.get_stride()
        masks.append({(x, y) for y in range(height) for x in range(width)
                      if data[y * stride + x * 4 + alpha] >= 64})
    return len(masks[0] & masks[1])


def audit_svg(path, root, *, preview_dir=None):
    width, height = float(root.get('width')), float(root.get('height'))
    handle = Rsvg.Handle.new_from_file(str(path))
    viewport = Rsvg.Rectangle()
    viewport.x, viewport.y, viewport.width, viewport.height = 0, 0, width, height
    surface = cairo.ImageSurface(cairo.FORMAT_ARGB32, int(width), int(height))
    assert handle.render_document(cairo.Context(surface), viewport), path.name
    preview_dir = PREVIEW if preview_dir is None else preview_dir
    surface.write_to_png(str(preview_dir / (path.stem + '.png')))

    def bounds(element):
        element_id = element.get('id')
        assert element_id, f'Unidentified SVG element in {path.name}'
        ok, ink, _ = handle.get_geometry_for_layer('#' + element_id, viewport)
        assert ok, f'No ink geometry for {path.name}#{element_id}'
        return ink.x, ink.y, ink.x + ink.width, ink.y + ink.height

    def outside(box, tolerance):
        left, top, right, bottom = box
        return (left < -tolerance or top < -tolerance or
                right > width + tolerance or bottom > height + tolerance)

    assert root.tag == NS + 'svg' and not root.findall('.//' + NS + 'image'), path.name
    assert not any(element.tag == NS + 'script' or
                   any(attr.split('}')[-1] == 'href' and not value.startswith('#')
                       for attr, value in element.attrib.items())
                   for element in root.iter()), path.name
    identifiers = [element.get('id') for element in root.iter() if element.get('id')]
    assert len(identifiers) == len(set(identifiers)), f'Duplicate SVG IDs in {path.name}'
    definitions = {element for defs in root.findall('.//' + NS + 'defs') for element in defs.iter()}
    graphics = [(element, bounds(element)) for element in root.iter()
                if element not in definitions and element.tag.split('}')[-1] in GRAPHICS]
    graphics_outside = [element.get('id') for element, box in graphics
                        if box[2] > box[0] and box[3] > box[1] and outside(box, .1)]
    texts = []
    for element in root.findall('.//' + NS + 'text'):
        assert element.get('font-family'), f'Unstyled native text in {path.name}'
        label, box = ''.join(element.itertext()), bounds(element)
        if label.strip():
            assert box[2] > box[0] and box[3] > box[1], f'No visible text in {path.name}: {label}'
        texts.append((element, label, box))

    assert texts, f'No native text in {path.name}'
    text_outside = [[label, list(box)] for _, label, box in texts if outside(box, 0)]
    text_collisions = []
    text_graphic_collisions = []
    for i, (text_element, label, box) in enumerate(texts):
        left, top, right, bottom = box
        for _, other, (x0, y0, x1, y1) in texts[i + 1:]:
            dx = min(right, x1) - max(left, x0)
            dy = min(bottom, y1) - max(top, y0)
            if dx > .5 and dy > .5:
                text_collisions.append([label, other, round(dx, 1), round(dy, 1)])
        for graphic, (x0, y0, x1, y1) in graphics:
            # Background cards and cells intentionally contain text.
            if graphic.tag == NS + 'rect' and x0 <= left and y0 <= top and x1 >= right and y1 >= bottom:
                continue
            overlap = (max(left, x0), max(top, y0), min(right, x1), min(bottom, y1))
            if overlap[2] - overlap[0] <= .5 or overlap[3] - overlap[1] <= .5:
                continue
            pixels = ink_overlap_pixels(handle, viewport, text_element.get('id'), graphic.get('id'), overlap)
            if pixels > 2:
                text_graphic_collisions.append(dict(text=label, graphic=graphic.get('id'), overlap_pixels=pixels))

    return dict(file=path.name, sha256=sha256(path), width=width, height=height,
                xml_valid=True, native_text=True, embedded_raster=False, text_nodes=len(texts),
                outside_canvas=text_outside, text_collisions=text_collisions,
                graphics_outside_canvas=graphics_outside, text_graphic_collisions=text_graphic_collisions)


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def close_values(actual, expected, *, abs_tol=1e-12):
    for left, right in zip(actual, expected, strict=True):
        assert math.isclose(left, right, rel_tol=1e-10, abs_tol=abs_tol), (left, right)


def tajima_from_sfs(counts, n):
    """Reconstruct Tajima's variance independently of the plot generator."""
    sites = sum(counts)
    a1 = sum(1 / i for i in range(1, n))
    a2 = sum(1 / i**2 for i in range(1, n))
    c1 = (n + 1) / (3 * (n - 1)) - 1 / a1
    c2 = 2 * (n*n + n + 3) / (9 * n * (n - 1)) - (n + 2) / (n * a1) + a2 / a1**2
    pi = sum(2 * k * (n - k) * count / (n * (n - 1)) for k, count in enumerate(counts, 1))
    theta = sites / a1
    sd = math.sqrt(c1 * sites / a1 + c2 * sites * (sites - 1) / (a1*a1 + a2))
    return sites, pi, theta, (pi - theta) / sd


def audit_02_01(model, scientific):
    m = model('02-01-hwe-and-wahlund-effect')
    hwe, observed = m['groups']
    for aa, ag, gg in (hwe, observed):
        assert aa + ag + gg == 100
        assert 2*aa + ag == m['allele_A'] == 120 and 2*gg + ag == m['allele_G'] == 80
    p = m['allele_A'] / (m['allele_A'] + m['allele_G'])
    close_values(hwe, (100*p*p, 200*p*(1-p), 100*(1-p)**2))
    chi = sum((a-b)**2/b for a, b in zip(observed, hwe, strict=True))
    assert math.isclose(chi, 17.36111111111111)
    subgroups = list(zip(m['p_subgroups'], m['weights'], strict=True))
    pbar = sum(p*w for p, w in subgroups)
    hs = sum(w*2*p*(1-p) for p, w in subgroups)
    var = sum(w*(p-pbar)**2 for p, w in subgroups)
    close_values((hs, 2*pbar*(1-pbar), 2*var), (m['Hs'], m['Ht'], m['Ht'] - m['Hs']))
    scientific['hwe_alleles_chi2_and_wahlund'] = True

    m = model('02-01-genetic-drift-ne-trajectories')
    assert len(m['trajectories']) == 8
    assert m['p0'] == .1 and m['selection'] == .05
    for trajectory in m['trajectories']:
        frequencies = trajectory['p']
        copies = 2 * trajectory['ne']
        assert len(frequencies) == 51 and frequencies[0] == m['p0']
        assert all(0 <= p <= 1 and abs(p*copies - round(p*copies)) < 1e-8 for p in frequencies)
        for p, following in zip(frequencies, frequencies[1:]):
            if p in (0, 1):
                assert p == following
    p, s = m['p0'], m['selection']
    assert len(m['deterministic']) == 51 and m['deterministic'][0] == p
    for following in m['deterministic'][1:]:
        # Independently derive from weighted genotype frequencies.
        q = 1 - p
        p = (p*p*(1+2*s) + p*q*(1+s)) / (q*q + 2*p*q*(1+s) + p*p*(1+2*s))
        assert math.isclose(p, following, abs_tol=1e-13)
    scientific['wright_fisher_8_replicates_and_selection_recursion'] = True

    m = model('02-01-pi-theta-missing-sites')
    sequences = m['sequences']
    columns = list(zip(*sequences, strict=True))
    variants = [k for k, alleles in enumerate(columns, 1) if len(set(alleles)) > 1]
    assert variants == m['variant_positions'] == [2, 5, 9]
    pairwise = [sum(a != b for a, b in zip(first, second, strict=True))
                for i, first in enumerate(sequences) for second in sequences[i+1:]]
    assert pairwise == [1, 2, 3, 1, 2, 1]
    differences = sum(pairwise)/len(pairwise)
    close_values((differences/len(columns), differences/len(variants),
                  len(variants)/(sum(1/i for i in range(1, len(sequences))) * len(columns))),
                 (m['pi'], m['snp_only_pi'], m['theta']))
    column = list(columns[m['missing_position'] - 1])
    column.pop(m['missing_haplotype'] - 1)
    columns[m['missing_position'] - 1] = column
    pairs = sum(math.comb(len(alleles), 2) for alleles in columns)
    diffs = sum(a != b for alleles in columns for i, a in enumerate(alleles) for b in alleles[i+1:])
    assert diffs == m['missing_differences'] == 9 and pairs == m['missing_pairs'] == 57
    scientific['sequence_pair_counts_complete_and_missing'] = True

    m = model('02-01-filtering-bias-popgen')
    assert m['n'] == 40 and len(m['before']) == len(m['after']) == 20
    assert m['after'] == [c if k/m['n'] >= .05 else 0 for k, c in enumerate(m['before'], 1)]
    assert m['before_stats']['D'] < 0 < m['after_stats']['D']
    for key in ('before', 'after'):
        expected = tajima_from_sfs(m[key], m['n'])
        stats = m[key + '_stats']
        close_values((stats[k] for k in ('S', 'pi_total', 'theta_total', 'D')), expected)
    scientific['folded_sfs_MAF_and_tajima_D'] = True


def audit_02_02_and_03(model, scientific):
    m = model('02-02-ld-metrics-d-r2-dprime')
    assert m['haplotypes'] == [[.4, .1, .1, .4], [.1, 0, .4, .5]]
    for frequencies, stats in zip(m['haplotypes'], m['metrics'], strict=True):
        ab, a_only, b_only, _ = frequencies
        p, q = ab + a_only, ab + b_only
        d = ab - p * q
        # The feasible range for p(AB) is max(0, p+q−1) to min(p,q).
        bound = min(p, q) - p*q if d >= 0 else p*q - max(0, p+q-1)
        r = d / math.sqrt(p * (1-p) * q * (1-q))
        close_values((stats[k] for k in ('p_a', 'p_b', 'd', 'bound', 'dprime', 'r', 'r2')),
                     (p, q, d, bound, abs(d)/bound, r, r*r))
    assert math.isclose(m['p_a_given_b'], .2)
    assert m['phases'] == [['AB', 'ab'], ['Ab', 'aB']]
    scientific['haplotype_ld_metrics_and_phase'] = True

    m = model('02-02-recombination-and-admixture-ld')
    assert [curve['c'] for curve in m['curves']] == [.005, .01, .05]
    for curve in m['curves']:
        assert len(curve['d']) == 101 and math.isclose(curve['d'][0], 1)
        close_values(curve['d'][1:], (d * (1-curve['c']) for d in curve['d'][:-1]))
        close_values(curve['r2'], (d*d for d in curve['d']))
    assert m['source_frequencies'] == [.9, .1] and m['weights'] == [.5, .5]
    # Mixture LD is the weighted covariance of independent source frequencies.
    close_values((m['mixed_ab'], m['mixed_marginal'], m['d'], m['r2']), (.41, .5, .16, .4096))
    scientific['recombination_decay_and_admixture_ld'] = True

    m = model('02-02-ld-decay-pruning-vs-clumping')
    assert [(c['n'], c['scale_kb']) for c in m['curves']] == [(100, 49), (100, 157), (10, 49)]
    for curve in m['curves']:
        floor, values = 1 / (2 * curve['n']), curve['r2']
        assert len(values) == 501 and math.isclose(curve['floor'], floor)
        decay = math.exp(-1 / curve['scale_kb'])
        assert math.isclose(values[0] - floor, (1-floor) * m['biological_amplitude'])
        close_values(values[1:], (floor + (v-floor) * decay for v in values[:-1]))
    edges = {frozenset((a, b)) for a, b, r2 in m['edges'] if r2 > m['threshold']}
    assert edges == {frozenset('AB'), frozenset('BC')}
    assert m['prune'] == [['B'], ['A', 'C']]
    lead = min(m['pvalues'], key=m['pvalues'].get)
    assert m['lead'] == lead and set(m['clump']) == set.union({lead}, *(e for e in edges if lead in e))
    scientific['ld_sampling_floor_decay_and_snp_selection'] = True

    m = model('02-03-pca-svd-and-distortion-traps')
    close_values(m['standardized_expectations'], (.6 / math.sqrt(.5), -.6 / math.sqrt(.5)))
    start, end = m['inversion_mb']
    loadings = m['loadings']
    assert len(loadings) == 101 and (start, end) == (42, 57)
    assert math.isclose(sum(value**2 for value in loadings), 1)
    assert max(loadings[start:end+1]) > max(loadings[:start] + loadings[end+1:])
    for groups, mean, angle in zip((m['unbalanced'], m['reference']), m['means'], m['angles'], strict=True):
        points = groups[0] + groups[1]
        close_values(mean, (sum(coord) / len(points) for coord in zip(*points, strict=True)))
        x, y = math.cos(angle), math.sin(angle)
        # A principal axis diagonalizes the centered covariance and has the greater variance.
        pc1 = [(a-mean[0])*x + (b-mean[1])*y for a, b in points]
        pc2 = [-(a-mean[0])*y + (b-mean[1])*x for a, b in points]
        assert math.isclose(math.fsum(a*b for a, b in zip(pc1, pc2)), 0, abs_tol=1e-12)
        assert sum(a*a for a in pc1) > sum(b*b for b in pc2)
    mean, angle = m['means'][1], m['angles'][1]
    x, y = math.cos(angle), math.sin(angle)
    for (u, v), point in zip(m['projected'], m['new_points'], strict=True):
        # Invert the rotation using the fixed reference mean and axes.
        close_values(point, (mean[0] + u*x - v*y, mean[1] + u*y + v*x))
    scientific['pca_standardization_axes_and_fixed_projection'] = True

    m = model('02-03-admixture-q-f-and-k-pitfalls')
    p = sum(q*f for q, f in zip(m['q'], m['f'], strict=True))
    close_values((sum(m['q']), p, m['p'], m['expected_dose'], m['heterozygosity']),
                 (1, .35, .35, .70, .455))
    assert sorted(m['permutation']) == list(range(3))
    close_values((sum(q) for q in m['run']), [1] * len(m['run']))
    close_values(m['gradient'], (i/16 for i in range(17)))
    for tracts in m['mosaic']:
        close_values((sum(tracts), sum(tracts[::2])), (1, .5))
    scientific['admixture_dosage_and_ancestry_fractions'] = True

    m = model('02-03-low-depth-gl-vs-hardcall')
    assert m['depth'] == list(range(1, 31))
    close_values(m['single_allele_probability'], (2 / 2**depth for depth in m['depth']), abs_tol=0)
    scientific['binomial_heterozygote_dropout'] = True


def audit_02_04_and_05(model, labels, scientific):
    stem = '02-04-fst-estimators-and-window-bias'
    m = model(stem)
    for case, expected in zip(m['frequency_examples'], (.0625, .0400), strict=True):
        p, q = case['p']
        midpoint = (p + q) / 2
        fst = (p-q)**2 / (4 * midpoint * (1-midpoint))
        close_values((abs(p-q), case['fst'], fst), (.2, expected, expected))
    assert m['sample_allele_counts'] == [8, 8]
    n1, n2 = m['sample_allele_counts']
    assert m['allele_frequencies'] == [[.25, .75], [.125, .125]]
    pairs = []
    for (p, q), components in zip(m['allele_frequencies'], m['sites'], strict=True):
        # Count pairwise mismatches directly, with no replacement within each population.
        a, b = Fraction(p) * n1, Fraction(q) * n2
        assert a.denominator == b.denominator == 1
        between = (a*(n2-b) + b*(n1-a)) / (n1*n2)
        within = a*(n1-a)/(n1*(n1-1)) + b*(n2-b)/(n2*(n2-1))
        pairs.append((between - within, between))
        close_values(components, pairs[-1])
    nums, dens = zip(*pairs)
    close_values((m['ratio_of_sums'], m['mean_of_ratios']),
                 (sum(nums)/sum(dens), sum(n/d for n, d in pairs)/len(pairs)))
    assert {'(0.25, 0.75)', '(0.125, 0.125)', '0.1964', '0.6250', '+0.3143',
            '−0.0313', '0.2188', '−0.1429', '0.1652 / 0.8438 ≈ 0.1958',
            '(0.3143 − 0.1429) / 2 ≈ 0.0857'} <= labels[stem]
    assert any('n₁ = n₂ = 8' in label for label in labels[stem])
    scientific['wright_nei_and_hudson_window_aggregation'] = True

    stem = '02-04-fst-dxy-pi-four-scenarios'
    m = model(stem)
    px, py, dxy = m['background_pi_x_pi_y_dxy_milli']
    background_fst = 1 - (px+py)/(2*dxy)
    effects = {}
    for scenario in m['scenarios']:
        dx, dy, db = scenario['effects_milli']
        assert scenario['sigma'] > 0 and min(px+dx, py+dy, dxy+db) > 0
        center_fst = 1 - ((px+dx) + (py+dy))/(2*(dxy+db))
        effects[scenario['name']] = (dx, dy, db, center_fst - background_fst)
    dx, dy, db, df = effects['近期搭便车']
    assert dx < 0 and dy == db == 0 and df > 0
    dx, dy, db, df = effects['生殖隔离岛']
    assert dx < 0 and dy < 0 and db > 0 and df > 0
    dx, dy, db, df = effects['背景选择伪岛']
    assert dx < 0 and dy < 0 and db <= 0 and df > 0
    assert 'dXY 常正常或偏低' in labels[stem]
    dx, dy, db, df = effects['适应性基因渗入']
    assert dx > 0 and dy == 0 and db < 0 and df < 0
    scientific['fst_dxy_and_pi_scenario_directions'] = True

    m = model('02-04-ibd-grm-and-roh-coalescence')
    close_values((sum(p for state, p in m['sibling_segments'] if state == k) for k in range(3)),
                 (.25, .5, .25))
    assert m['age_generations'] == [5, 25, 100]
    close_values(m['expected_cm'], (100/(2*g) for g in m['age_generations']))
    covered = set().union(*(range(a, b) for a, b in m['intervals_mb']))
    merged = [i for a, b in m['union_mb'] for i in range(a, b)]
    assert merged == sorted(covered)
    raw = sum(b-a for a, b in m['intervals_mb'])
    assert (raw, len(covered), m['callable_mb']) == (6, 5, 10)
    close_values((m['raw_length_mb'], m['union_length_mb'], m['f_roh']),
                 (raw, len(covered), len(covered)/m['callable_mb']))
    scientific['sibling_ibd_and_roh_age_union_fraction'] = True

    m = model('02-05-sweep-signatures-and-confounders')
    assert m['schematic'] is True
    modes = {row['mode']: row for row in m['modes']}
    assert set(modes) == {'中性参照', '硬扫荡', '软扫荡', '平衡选择', '背景选择'}
    for mode in modes.values():
        assert len(mode['sfs']) == 9 and all(v > 0 for v in mode['sfs'])
        assert 0 < mode['tree'][0] <= 1
    neutral, hard, balance, bgs = (modes[name]['sfs'] for name in ('中性参照', '硬扫荡', '平衡选择', '背景选择'))
    assert hard[-1]/hard[0] > neutral[-1]/neutral[0] > bgs[-1]/bgs[0]
    assert 2 <= balance.index(max(balance)) <= 6
    scientific['schematic_sweep_sfs_and_genealogy_constraints'] = True

    m = model('02-05-sfs-tajima-d-and-clr')
    assert m['n'] == 8 and m['folded_sfs'] == [[5, 0, 0, 0], [0, 0, 3, 2]]
    for counts, stats, d_display in zip(m['folded_sfs'], m['results'], (-1.595, 1.932), strict=True):
        expected = tajima_from_sfs(counts, m['n'])
        close_values((stats[k] for k in ('S', 'pi_total', 'theta_total', 'D')), expected)
        assert round(expected[3], 3) == d_display
        assert math.isclose(m['sd'], (expected[1]-expected[2])/expected[3])
    assert m['expansion_mean'] == -1.2
    scientific['tajima_d_equal_s_and_schematic_clr_context'] = True

    m = model('02-05-pbs-three-pop-tree')
    assert m['pairs'] == ['AB', 'AC', 'BC'] and m['fst'] == [.20, .30, .10]
    a, b, c = m['pbs']
    close_values(m['transformed'], (-math.log(1-fst) for fst in m['fst']))
    close_values((a+b, a+c, b+c), m['transformed'])
    assert [round(v, 4) for v in (a, b, c)] == [.2372, -.0141, .1194]
    assert m['branch_scale_px_per_t'] > 0
    scientific['pbs_log_transform_and_signed_branches'] = True


def audit_02_06(model, labels, scientific):
    stem = '02-06-ehh-ihs-and-xpehh-decay'
    m = model(stem)
    integrated = {}
    assert m['ehh_cutoff'] == .05 and m['genetic_distance_unit'] == 'M'
    for allele, expected in (('A', .010), ('D', .015)):
        curve = m['ehh'][allele]
        samples = curve['samples']
        distances, ehh = zip(*samples)
        assert list(distances) == sorted(set(distances)) and ehh[distances.index(0)] == 1
        close_values((ehh[0], ehh[-1]), (m['ehh_cutoff'], m['ehh_cutoff']))
        close_values((distances[0], distances[-1]), (-curve['cutoff_distance_M'], curve['cutoff_distance_M']))
        assert all(m['ehh_cutoff'] <= value <= 1 for value in ehh)
        integrated[allele] = sum((b-a)*(u+v)/2 for (a, u), (b, v) in zip(samples, samples[1:]))
        close_values((integrated[allele], curve['ihh']), (expected, expected))
    ratio = integrated['A'] / integrated['D']
    close_values((m['ihs_unstandardized'], m['selscan_ihs_unstandardized']),
                 (math.log(ratio), -math.log(ratio)/math.log(10)))
    assert {'Voight  ln(0.010/0.015) ≈ −0.4055',
            'selscan 默认  log₁₀(0.015/0.010) ≈ +0.1761'} <= labels[stem]
    ihs = m['illustrative_power']['ihs']
    xp = m['illustrative_power']['xp_ehh']
    assert all(0 <= p <= 1 and 0 <= power <= 1 for p, power in ihs + xp)
    assert .4 <= max(ihs, key=lambda point: point[1])[0] <= .8
    assert ihs[-1][0] < xp[-1][0] == 1 and ihs[-1][1] < xp[-1][1]
    assert dict(ihs)[.6] > dict(xp)[.6] and dict(ihs)[.95] < dict(xp)[.95]
    scientific['ehh_trapezoids_voight_and_selscan_logs_and_power'] = True

    m = model('02-06-h12-soft-vs-hard-sweep')
    for name, frequencies in (('hard', [.90, .05, .05]), ('soft', [.45, .45, .10])):
        stats = m['sweeps'][name]
        assert stats['frequencies'] == frequencies
        p, q, _ = frequencies
        h1 = sum(v*v for v in frequencies)
        h2 = h1 - p*p
        close_values((stats['h1'], stats['h2'], stats['h12'], stats['ratio']),
                     (h1, h2, h1 + 2*p*q, h2/h1))
    hard, soft = m['sweeps']['hard'], m['sweeps']['soft']
    boundary = m['illustrative_boundaries']
    assert min(hard['h12'], soft['h12']) > boundary['h12']
    assert hard['ratio'] < boundary['ratio'] < soft['ratio']
    scientific['garud_haplotype_homozygosities'] = True

    m = model('02-06-coalescent-and-ne-history-methods')
    g = m['years_per_generation']
    close_values((m['theta'], m['time_generations'], m['time_years']),
                 (4*m['n0']*m['mutation_rate_per_bp_per_generation'],
                  2*m['n0']*m['coalescent_time'], m['time_generations']*g))
    assert (m['n0'], m['time_generations'], m['time_years']) == (10_000, 10_000, 250_000)
    assert m['time_axis_years'] == [10*g, 1_000_000]
    windows = m['illustrative_windows_years']
    assert set(windows) == {'PSMC', 'MSMC2', 'SMC++', 'GONE'}
    assert windows['GONE'] == [g, 200*g]
    assert all(0 < start < end <= m['time_axis_years'][1] for start, end in windows.values())
    events = m['schematic_coalescent_events']
    lo, hi = events['bottleneck_period']
    assert all(lo < t < hi for t in events['bottleneck'])
    assert min(events['stable']) < lo < hi < max(events['stable'])
    scientific['kingman_time_scaling_and_illustrative_method_windows'] = True


def expected_figures():
    task_list = (OUT / '配图任务清单-for-Codex.md').read_text(encoding='utf-8')
    names = re.findall(r'^\| `(02-0[1-6]-[^/`]+\.svg)` \|', task_list, re.M)
    assert Counter(name[:5] for name in names) == {'02-01': 4, **{f'02-0{i}': 3 for i in range(2, 7)}}
    assert len(names) == len(set(names)) == 19
    return set(names)


def wiki_relative_target(check):
    path = unquote(urlsplit(check['target']).path)
    if not path or path.startswith('/'):
        return None
    target = (ROOT / check['source']).parent.joinpath(path).resolve()
    return str(target.relative_to(ROOT)) if target.is_relative_to(ROOT) else None


def audit_wiki(figures):
    report = audit_markdown_links(ROOT)
    valid = [check for check in report['checks'] if check['exists'] and check['fragment_valid']]
    targets = Counter(wiki_relative_target(check) for check in valid)
    card_root = ROOT / '关键词库'
    cards = sorted(str(path.relative_to(ROOT)) for path in card_root.rglob('*.md') if path.name != 'README.md')
    card_counts = {card: targets[card] for card in cards}
    article_images = {}
    article_figure_errors = []
    assert [article.name[:2] for article in ARTICLES] == [f'{i:02}' for i in range(1, 7)]
    for article in ARTICLES:
        source = str(article.relative_to(ROOT))
        prefix = f'02-{article.name[:2]}-'
        expected = sorted('assets/' + name for name in figures if name.startswith(prefix))
        text = prose(article.read_text(encoding='utf-8'))
        embeds = re.findall(r'!\[[^\]\n]*\]\(<?(assets/02-0[1-6]-[^\s)>]+\.svg)>?(?=\s|\))', text)
        valid_targets = {check['target'] for check in valid if check['source'] == source}
        article_images[source] = [path for path in embeds if path in valid_targets]
        if sorted(embeds) != expected or article_images[source] != embeds:
            article_figure_errors.append(dict(source=source, expected=expected, found=embeds))

    report.update(
        valid_internal_link_count=len(valid),
        broken_internal_link_count=len(report['broken_links']),
        topic_02_article_image_paths=article_images,
        topic_02_article_image_errors=article_figure_errors,
        topic_02_article_image_link_count=sum(map(len, article_images.values())),
        keyword_card_count=len(cards),
        linked_keyword_card_count=sum(count > 0 for count in card_counts.values()),
        keyword_card_link_count=sum(card_counts.values()),
        keyword_card_link_counts=card_counts,
    )
    return report


def write_json(path, data):
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')


def main():
    figures = expected_figures()
    manifest = json.loads((OUT / 'popgen-figures-manifest.json').read_text(encoding='utf-8'))
    entries = {entry['file']: entry for entry in manifest['figures']}
    paths = sorted(OUT.glob('02-0[1-6]-*.svg'))
    assert {path.name for path in paths} == set(entries) == figures and len(manifest['figures']) == len(figures)
    for source, digest in manifest['source_sha256'].items():
        assert sha256(ROOT / source) == digest, f'Stale source fingerprint: {source}'

    PREVIEW.mkdir(exist_ok=True)
    models, labels, results = {}, {}, []
    for path in paths:
        root = E.parse(path).getroot()
        result = audit_svg(path, root)
        entry = entries[path.name]
        assert all(entry[key] == result[key] for key in ('width', 'height', 'sha256')), path.name
        assert entry['text_elements'] == result['text_nodes'], path.name
        models[path.stem] = json.loads(root.get('data-model'))
        labels[path.stem] = {''.join(element.itertext()) for element in root.findall('.//' + NS + 'text')}
        results.append(result)
    write_json(PREVIEW / 'audit.json', results)

    scientific = {}
    audit_02_01(models.__getitem__, scientific)
    audit_02_02_and_03(models.__getitem__, scientific)
    audit_02_04_and_05(models.__getitem__, labels, scientific)
    audit_02_06(models.__getitem__, labels, scientific)
    assert len(scientific) == len(figures) and all(scientific.values())

    markdown = audit_wiki(figures)
    write_json(OUT / 'markdown-links-validation.json', markdown)
    summary = dict(
        svg_count=len(results), xml_valid_count=len(results), native_text_count=sum(r['text_nodes'] for r in results),
        scientific_check_count=len(scientific),
        text_graphic_collision_count=sum(len(r['text_graphic_collisions']) for r in results),
        text_collision_count=sum(len(r['text_collisions']) for r in results),
        text_outside_canvas_count=sum(len(r['outside_canvas']) for r in results),
        graphics_outside_canvas_count=sum(len(r['graphics_outside_canvas']) for r in results),
        valid_article_image_paths=markdown['topic_02_article_image_link_count'],
        markdown_files=markdown['markdown_files'], markdown_internal_links=markdown['internal_link_count'],
        valid_markdown_internal_links=markdown['valid_internal_link_count'],
        broken_markdown_internal_links=markdown['broken_internal_link_count'],
        keyword_card_count=markdown['keyword_card_count'], linked_keyword_card_count=markdown['linked_keyword_card_count'],
        keyword_card_link_count=markdown['keyword_card_link_count'],
    )
    report = dict(
        renderer='librsvg / Pango; Source Han Sans CN',
        summary=summary, checks=results, scientific_checks=scientific,
        article_image_paths=[path for paths in markdown['topic_02_article_image_paths'].values() for path in paths],
        article_image_paths_by_source=markdown['topic_02_article_image_paths'], broken_links=markdown['broken_links'],
    )
    write_json(OUT / 'popgen-figures-validation.json', report)

    for row in results:
        print(f"{row['file']}  XML valid, "
              f"text collisions {len(row['text_collisions'])}, text/graphic collisions {len(row['text_graphic_collisions'])}, "
              f"out of bounds {len(row['outside_canvas']) + len(row['graphics_outside_canvas'])}")
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    assert not any(summary[key] for key in (
        'text_graphic_collision_count', 'text_collision_count', 'text_outside_canvas_count', 'graphics_outside_canvas_count',
    )), 'SVG geometry check failed (see report)'
    assert not markdown['broken_links'], 'Broken Markdown links (see report)'
    assert not markdown['topic_02_article_image_errors'], 'Missing or extra article embeds (see report)'
    assert summary['valid_article_image_paths'] == len(figures)
    assert summary['linked_keyword_card_count'] == summary['keyword_card_count'], 'Unlinked keyword cards (see report)'
    print('PASS: 19 SVGs, zero collisions or out-of-bounds elements, all Markdown internal links valid.')


if __name__ == '__main__':
    main()
