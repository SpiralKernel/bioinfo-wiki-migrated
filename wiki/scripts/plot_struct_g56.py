#!/usr/bin/env python3
"""Build the six teaching SVGs for structural biology chapters 05–06.

Run with /usr/bin/python3 scripts/plot_struct_g56.py --audit /tmp/struct-g56-audit.json
to render PNG previews and check all six SVGs with the shared geometry auditor.
"""
from argparse import ArgumentParser
import json
import math
from pathlib import Path
import tempfile
import xml.etree.ElementTree as ET

from plot_reg_g56 import (
    BLUE, C, CORAL, GOLD, GRID, INK, LILAC, MINT, MUTED, PURPLE,
    ROSE, ROOT, SAND, SKY, SVG as RegSVG, TEAL, WHITE,
    arrow, axes, box, card, center, key, pair,
)

OUT = ROOT / '08-蛋白质结构预测与功能设计/assets'
ISSUES = ('text_collisions', 'text_graphic_collisions', 'outside_canvas', 'graphics_outside_canvas')


class SVG(RegSVG):
    def save(self):
        ET.indent(self.root, space='  ')
        path = OUT / self.name
        ET.ElementTree(self.root).write(path, encoding='utf-8', xml_declaration=True)
        return path


def md_forcefield():
    duration_ns, dt_fs, save_ps = 100, 2, 10
    steps = duration_ns * 10**6 // dt_fs
    frames = duration_ns * 10**3 // save_ps
    period_fs = 10
    hbonds_threshold_fs = 1
    s = SVG('08-05-md-forcefield-and-nvt-npt-pipeline.svg', '全原子 MD 的力场、积分步长与平衡流程',
            '势能梯度决定原子受力；从显式水体系制备到生产模拟，每一步解决不同的稳定性问题。', 960)
    pair(s, 700, ('势能分解与最快振动', 'AMBER / CHARMM  ·  F = −∇U'),
         ('从水盒到生产轨迹', '体系制备在前，随后依次执行四个阶段'))
    card(s, 83, 265, 325, 122, SKY, '键合项', ('键伸缩、键角弯曲', '二面角扭转'), BLUE)
    card(s, 428, 265, 325, 122, MINT, '非键项', ('LJ 12-6 短程范德华', 'PME 周期长程静电'), TEAL)
    s.text(94, 430, 'O–H / C–H 伸缩', 22, weight=700)
    x0, width, middle, amplitude = 106, 382, 518, 28
    s.line(x0, middle, x0 + width, middle, GRID)
    s.poly([(x0 + i * width / 100, middle - amplitude * math.sin(4 * math.pi * i / 100))
            for i in range(101)], BLUE, 3)
    tick_left, tick_right = x0 + width / 8, x0 + 5 * width / 8
    s.line(tick_left, 570, tick_right, 570, BLUE, 1.7)
    for tick in (tick_left, tick_right):
        s.line(tick, 557, tick, 576, BLUE, 1.7)
    center(s, (tick_left + tick_right) / 2, 600, f'一个周期 ≈ {period_fs} fs', 19, BLUE, 700)
    s.text(517, 480, f'经验规则：Δt > {hbonds_threshold_fs} fs', 20, CORAL, weight=700)
    s.text(517, 515, '需约束含氢共价键', 18, MUTED)
    s.text(517, 560, 'HMR 可扩至 4 fs', 20, GOLD, weight=700)
    s.text(517, 594, '氢质量重分配', 18, MUTED)
    box(s, 83, 629, 670, 55, 'SHAKE / LINCS（HBonds）约束含氢共价键  →  2 fs', MINT, TEAL, size=22)
    card(s, 83, 712, 670, 107, SKY, f'{duration_ns} ns ÷ {dt_fs} fs = 5 × 10⁷ 步',
         (f'每 {save_ps} ps 保存一帧，共 {frames:,} 帧。',), BLUE)

    stages = (
        ('体系制备', '水盒缓冲 ≥ 1.0 nm  ·  0.15 M NaCl  ·  pH 7.4', SKY, BLUE),
        ('EM  ·  能量最小化', '消除初始空间冲突与不良氢位置', C['pale'], INK),
        ('NVT  ·  300 K', '定体积升温，保持蛋白重原子位置约束', SAND, GOLD),
        ('NPT  ·  1 bar', '保留重原子位置约束，使水盒密度松弛', SKY, BLUE),
        ('Production  ·  生产模拟', '撤掉重原子位置约束，保留 HBonds 键长约束', MINT, TEAL),
    )
    for index, (title, detail, fill, color) in enumerate(stages):
        top = 265 + 113 * index
        card(s, 847, top, 670, 85, fill, title, (detail,), color)
        if index < len(stages) - 1:
            arrow(s, ((1182, top + 89), (1182, top + 108)), width=2)
    s.foot('HBonds 指含氢共价键的键长约束，不是非共价氢键，也不同于限制重原子位置的约束。')
    s.model(dict(schematic=True, force_field=dict(
        force='negative potential gradient', bonded=['bond stretch', 'angle bend', 'dihedral torsion'],
        nonbonded=['short-range Lennard-Jones 12-6', 'periodic long-range electrostatics via PME']),
        integration=dict(bonds=['O–H', 'C–H'], approximate_period_fs=period_fs,
                         empirical_rule=dict(step_fs_above=hbonds_threshold_fs,
                                             recommended_constraint='HBonds (covalent bonds to hydrogen)'),
                         constraints=['SHAKE', 'LINCS'],
                         constrained_bonds='HBonds', step_fs=dt_fs, hmr_step_fs=4),
        sampling=dict(duration_ns=duration_ns, integration_steps=steps,
                      save_interval_ps=save_ps, trajectory_frames=frames),
        preparation=dict(water_padding_min_nm=1.0, NaCl_M=0.15, pH=7.4),
        stages=[dict(name='EM'), dict(name='NVT', temperature_K=300, heavy_atom_restraints=True),
                dict(name='NPT', pressure_bar=1, heavy_atom_restraints=True, bond_constraints='HBonds'),
                dict(name='Production', heavy_atom_restraints=False, bond_constraints='HBonds')]))
    return s.save()


def pbc_trajectory():
    s = SVG('08-05-pbc-wrapping-rmsd-rmsf-rg.svg', '先做 PBC 归位，再判断 MD 轨迹是否稳定',
            '用同一条轨迹辨别跨盒假跳峰，再联看局部柔性、整体紧凑度和独立重复。', 1095)
    pair(s, 835, ('跨盒位移可制造 RMSD 假峰', '同一条 100 ns 教学轨迹的原始与归位结果'),
         ('RMSF 与 Rg 回答不同问题', '前者看局部柔性，后者看整体紧凑度'))

    times = list(range(101))
    rmsd_label = '骨架叠合后配体 RMSD (Å)'
    stable_start, spike_time, spike_height = 40, 56, 45
    corrected = [round(2 * (1 - math.exp(-t / 9))
                       + (1 - math.exp(-t / 8)) * (.10 * math.sin(t * .63)
                                                  + .06 * math.sin(t * 1.81)), 3)
                 for t in times]
    corrected[spike_time - 1:spike_time + 2] = [2.0] * 3
    raw = corrected.copy()
    raw[spike_time] = spike_height
    key(s, 90, 279, '未归位', CORAL, '8 5')
    key(s, 268, 279, '归位后', TEAL)
    s.rect(505, 264, 23, 16, MINT, TEAL, r=2)
    s.text(539, 279, '40–100 ns 平台段', 18, TEAL, weight=700)

    x0, width = 146, 582
    x, y = axes(s, x0, 337, width, 204, (0, 20, 40, 60, 80, 100), (0, 15, 30, 45), 100, 50,
                '时间（ns）', rmsd_label)
    s.poly([(x(t), y(value)) for t, value in zip(times, raw)], CORAL, 2.8, stroke_dasharray='7 5')
    s.poly([(x(t), y(value)) for t, value in zip(times, corrected)], TEAL, 3)
    s.circle(x(spike_time), y(spike_height), 5, CORAL, WHITE, 1.5)
    s.text(x(spike_time) + 24, y(spike_height) - 10, '45 Å 跨盒假峰', 20, CORAL, weight=700)

    zoom_top, zoom_height, zoom_max = 667, 132, 2.6
    stable_x = x0 + width * stable_start / 100
    s.rect(stable_x, zoom_top, x0 + width - stable_x, zoom_height, MINT, r=0)
    x, y = axes(s, x0, zoom_top, width, zoom_height, (0, 20, 40, 60, 80, 100), (0, 1, 2), 100, zoom_max,
                '时间（ns）', rmsd_label)
    s.line(stable_x, zoom_top, stable_x, y(0), TEAL, 1.4, dash='4 5')
    s.poly([(x(t), y(value)) for t, value in zip(times, corrected)], TEAL, 3)
    s.text(709, 687, '归位后约 2 Å', 18, TEAL, 'end', 700)
    card(s, 83, 883, 670, 91, MINT, 'unwrap → center → wrap',
         ('先叠合蛋白骨架，再计算配体 RMSD，配体本身不单独叠合。',), TEAL)

    residues = list(range(1, 121))
    pocket_start, pocket_end = 45, 68
    rmsf = [round(.66 + .11 * math.sin(r * .42)
                  + 2.14 * math.exp(-((r - 25) / 7) ** 2)
                  + 1.72 * math.exp(-((r - 91) / 8) ** 2), 3) for r in residues]
    rx0, rw, ry0, rh = 914, 582, 337, 204
    pocket_x = rx0 + rw * (pocket_start - 1) / (residues[-1] - 1)
    pocket_right = rx0 + rw * (pocket_end - 1) / (residues[-1] - 1)
    s.rect(pocket_x, ry0, pocket_right - pocket_x, rh, MINT, r=0)
    x, y = axes(s, rx0, ry0, rw, rh, (1, 30, 60, 90, 120), (0, 1, 2, 3), 120, 3.4,
                '残基编号', '逐残基 RMSF（Å）', xmin=1)
    s.line(pocket_x, y(1), pocket_right, y(1), TEAL, 1.8, dash='5 4')
    s.poly([(x(r), y(value)) for r, value in zip(residues, rmsf)], BLUE, 3)
    center(s, (pocket_right + pocket_x) / 2, 415, '活性袋 < 1 Å', 17, TEAL, 700)
    center(s, x(25), 353, '暴露 Loop', 17, BLUE, 700)

    rg_styles = ((TEAL, None), (BLUE, '8 5'), (PURPLE, '3 5'))
    for index, (color, dash) in enumerate(rg_styles, 1):
        key(s, 940 + 180 * (index - 1), 640, f'重复 {index}', color, dash)
    x, y = axes(s, rx0, 698, rw, 101, (0, 20, 40, 60, 80, 100), (19, 20, 21), 100, 21,
                '时间（ns）', 'Rg（Å）', ymin=19)
    rg_runs = []
    for index, (color, dash) in enumerate(rg_styles):
        values = [round(19.66 + .23 * index + .34 * math.exp(-t / 13)
                        + .07 * math.sin(t * .39 + index * .8)
                        + .05 * math.sin(t * 1.2 + index), 3) for t in times]
        rg_runs.append(values)
        s.poly([(x(t), y(value)) for t, value in zip(times, values)], color, 2.5, stroke_dasharray=dash)
    card(s, 847, 883, 670, 91, SKY, '至少 3 × 100 ns，独立初速度',
         ('检查 Rg 是否持续膨大，并用氢键占有率、接触图交叉核对。',), BLUE)
    s.foot(f'时间曲线为 {times[0]}–{times[-1]} ns、1 ns/点、共 {len(times)} 点的示意，与生产轨迹每 10 ps 存帧的设置独立。')
    s.model(dict(schematic=True, coordinates=dict(time_ns=times, ligand_rmsd_raw_A=raw,
                 ligand_rmsd_corrected_A=corrected, residue=residues, rmsf_A=rmsf,
                 radius_of_gyration_replicates_A=rg_runs),
                 illustrative_sampling=dict(time_range_ns=[times[0], times[-1]], interval_ns=times[1]-times[0],
                                            point_count=len(times), independent_of_production_sampling=True,
                                            production_example_save_interval_ps=10),
                 artifact=dict(time_ns=spike_time, peak_A=spike_height, return_A=2,
                               cause='ligand or chain crosses a periodic box boundary'),
                 stable_window_ns=[stable_start, times[-1]], pbc_order=['unwrap', 'center', 'wrap'],
                 alignment=dict(fit='protein backbone', measure='ligand RMSD', refit_ligand=False,
                                rmsd_axis_label=rmsd_label),
                 active_pocket=dict(residue_interval=[pocket_start, pocket_end], RMSF_lt_A=1),
                 replicates=dict(minimum=3, each_duration_ns=100, independently_initialized_velocities=True),
                 additional_checks=['hydrogen-bond occupancy', 'contact map']))
    return s.save()


def binding_energy():
    s = SVG('08-05-mmgbsa-vs-fep-binding-energy.svg', '终点近似与炼金术路径回答不同的结合能问题',
            '同系物粗排与热点定位可用终点法；定量比较配体 A、B 的相对结合自由能需要充分采样。', 965)
    pair(s, 705, ('MM/PBSA / MM/GBSA', '平衡复合物的单轨迹终点抽样  ·  gmx_MMPBSA'),
         ('FEP / TI', '显式水中沿 λ 路径变换  ·  OpenFE / PMX / FEP+'))
    s.text(87, 285, '从同一条平衡轨迹抽取快照', 21, BLUE, weight=700)
    s.line(112, 337, 722, 337, BLUE, 2.4, arrow=True)
    for x in (160, 266, 372, 478, 584, 690):
        s.circle(x, 337, 6, SKY, BLUE, 2)
    for x, label in ((87, '复合物'), (319, '受体'), (551, '配体')):
        box(s, x, 370, 198, 48, label, SKY, BLUE)
    card(s, 85, 449, 668, 120, C['pale'], '机械能 + 隐式溶剂化能',
         ('采用极性与非极性溶剂化近似。', '结合熵缺失或粗算，特定腔水贡献难以刻画。'), INK)
    card(s, 85, 595, 668, 115, ROSE, '−50 kcal/mol 仅为终点分数示例',
         ('正文示例范围 −40 至 −80 kcal/mol，严禁直接换算实验 Kd。',), CORAL)
    card(s, 85, 735, 668, 90, SKY, '适用范围',
         ('同系物粗排、逐残基能量分解；通常分钟至小时级。',), BLUE)

    left, right, complex_y, water_y = 850, 1349, 321, 547
    node_w, node_h = 164, 53
    for x, ligand in ((left, 'A'), (right, 'B')):
        box(s, x, complex_y, node_w, node_h, f'受体 · {ligand}', MINT, TEAL)
        box(s, x, water_y, node_w, node_h, f'{ligand}（水相）', SKY, BLUE)
        middle = x + node_w / 2
        arrow(s, ((middle, water_y - 11), (middle, complex_y + node_h + 14)), width=2)
    for y, symbol, color in ((complex_y + 26, 'ΔG结合态', TEAL), (water_y + 26, 'ΔG水相', BLUE)):
        arrow(s, ((1026, y), (1336, y)), color, width=2.5)
        for x in (1048, 1106, 1164, 1222, 1280):
            s.circle(x, y, 4.8, WHITE, color, 1.6)
        center(s, 1181, y - 20, f'{symbol}（A → B）', 19, color, 700)
    center(s, 1182, 289, 'λ = 0（A）  →  λ ∈ [0, 1]  →  λ = 1（B）', 20, TEAL, 700)
    center(s, 1181, 438, 'ΔΔG结合 = ΔG结合态 − ΔG水相', 22, INK, 700)
    center(s, 1181, 480, '闭合热力学循环', 18, MUTED)
    s.text(952, 461, 'A 结合', 17, MUTED)
    s.text(1418, 461, 'B 结合', 17, MUTED, 'end')
    card(s, 847, 626, 670, 91, SKY, '采样开销',
         ('每个配对常需十几个 λ 窗口，各采样数纳秒。',), BLUE)
    card(s, 847, 735, 670, 90, MINT, '相对 ΔΔG 的典型 RMSE 约 1.0 kcal/mol',
         ('接近化学精度，实际误差取决于体系与采样。',), TEAL)
    s.foot('λ 节点为路径示意。终点分数的算例与 FEP / TI 的相对自由能误差属于不同量。')
    s.model(dict(schematic=True,
                 endpoint=dict(methods=['MM/PBSA', 'MM/GBSA'], sampling='one equilibrated complex trajectory',
                               snapshots=['complex', 'receptor', 'ligand'], solvent='implicit',
                               entropy='omitted or approximated', illustrative_score_kcal_mol=-50,
                               example_span_kcal_mol=[-80, -40], convert_directly_to_Kd=False,
                               uses=['series coarse ranking', 'per-residue decomposition']),
                 alchemical=dict(methods=['FEP', 'TI'], solvent='explicit water', lambda_interval=[0, 1],
                                 endpoints=['A', 'B'], cycle_legs=['bound', 'water'],
                                 relative_binding_formula='dG_bound(A->B) - dG_water(A->B)',
                                 approximate_relative_RMSE_kcal_mol=1.0)))
    return s.save()


def design_funnel():
    backbones, per_backbone = 1000, 8
    sequences = backbones * per_backbone
    script_backbones = 100
    candidate_range = (50, 150)
    s = SVG('08-06-rfdiffusion-proteinmpnn-af2-loop.svg', '从骨架生成到重折叠验证的设计漏斗',
            '先生成骨架，再扩展候选序列，按重折叠自洽性与界面置信度收窄实验清单。', 1000)
    s.panel(48, 158, 1504, 744, 'A', '从头设计与实验交接',
            f'规模示意：{backbones:,} 个骨架 × {per_backbone} 条序列 = {sequences:,} 条，不是正文的 {script_backbones} 骨架脚本示例。')
    stages = (
        (194, 266, 1212, 108, SKY, BLUE, 'RFdiffusion', f'{backbones:,} 个骨架',
         ('按靶点 Hotspot 和功能模体约束，从噪声扩散生成三维骨架。',)),
        (124, 409, 1352, 108, LILAC, PURPLE, 'ProteinMPNN', f'{sequences:,} 条序列',
         (f'固定功能核心与催化三联体（fixed_positions），每个骨架采样 {per_backbone} 条。',
          '优先生成兼顾疏水核心堆积与表面可溶性的序列。')),
        (235, 552, 1130, 147, SKY, BLUE, 'AF2 / ESMFold', '重折叠自洽筛选',
         ('结构自洽  ·  scRMSD < 2.0 Å，pLDDT > 85',
          '复合物模型（AF2-Multimer）  ·  ipTM > 0.8，跨链 PAE 参考 < 5–10 Å')),
        (375, 734, 850, 128, MINT, TEAL, '进入湿实验',
         f'{candidate_range[0]}–{candidate_range[1]} 个候选',
         ('优先挑选通过结构与界面门槛的候选，验证表达、折叠和功能。',)),
    )
    for left, top, width, height, fill, color, method, output, lines in stages:
        s.rect(left, top, width, height, fill, r=12)
        s.rect(left + 15, top + 17, 5, height - 34, color, r=2)
        s.text(left + 38, top + 39, method, 26, color, weight=700)
        s.text(left + width - 29, top + 39, output, 24, color, 'end', 700)
        for index, line in enumerate(lines):
            s.text(left + 38, top + 71 + index * 25, line, 18)
    for top, bottom in ((374, 409), (517, 552), (699, 734)):
        arrow(s, ((800, top + 6), (800, bottom - 7)), width=2.5)
    s.foot('单体重折叠与复合物界面筛选分别判读。重折叠结构可用更严的 scRMSD < 1.0–1.5 Å 门槛。')
    s.model(dict(schematic=True,
                 design_scale=dict(illustrative=True, backbones=backbones, sequences_per_backbone=per_backbone,
                                   total_sequences=sequences, separate_script_example_backbones=script_backbones),
                 stages=[dict(method='RFdiffusion', conditioning=['target hotspots', 'functional motif'],
                              backbones=backbones),
                         dict(method='ProteinMPNN', fixed_positions=['functional core', 'catalytic triad'],
                              sequences_per_backbone=per_backbone, total_sequences=sequences,
                              sequence_design_goal='fold compatibility and surface solubility'),
                         dict(methods=['AlphaFold2', 'ESMFold'], scRMSD_lt_A=2.0,
                              stricter_scRMSD_threshold_A=[1.0, 1.5], pLDDT_gt=85,
                              binder_interface=dict(method='AF2-Multimer', model_type='complex', ipTM_gt=0.8,
                                                    cross_chain_PAE_lt_reference_A=[5, 10])),
                         dict(method='wet-lab selection', candidate_count_range=list(candidate_range))]))
    return s.save()


def stability_tradeoff():
    wild_type = -8.0
    folding_energies = (-10.5, -4.5)
    changes = [energy - wild_type for energy in folding_energies]
    radius_min, radius_max = 5, 8
    s = SVG('08-06-ddg-stability-sign-and-tradeoff.svg', '突变稳定化需要核对 ΔΔG 符号并保住催化活性',
            '用相对于野生型的折叠自由能变化判断稳定方向，再用活性指标筛掉过度加固的方案。', 1050)
    pair(s, 790, ('折叠 ΔΔG 的符号', '同一野生型参照，两个突变的手算示例'),
         ('活性–稳定性权衡', 'Activity–Stability Trade-off  ·  相对示意'))

    box(s, 85, 264, 668, 58, 'ΔΔG折叠 = ΔG折叠(突变体) − ΔG折叠(野生型)', SKY, BLUE, size=23)
    s.text(143, 366, 'ΔG折叠 = G折叠态 − G未折叠态（kcal/mol）', 18, MUTED)
    low, high = -12, -3
    top, bottom = 393, 637

    def energy_y(value):
        return bottom - (value - low) * (bottom - top) / (high - low)

    s.line(146, top, 146, bottom, MUTED)
    for value in (-12, -10, -8, -6, -4):
        py = energy_y(value)
        s.line(140, py, 146, py, MUTED)
        s.text(132, py + 6, f'−{abs(value)}', 17, MUTED, 'end')
    wt_y = energy_y(wild_type)
    s.line(173, wt_y, 725, wt_y, MUTED, 1.8, dash='6 5')
    s.text(171, wt_y - 15, '野生型 ΔG = −8.0', 19, MUTED, weight=700)
    for (left, color, label), energy, change in zip(
            ((268, TEAL, '稳定突变'), (526, CORAL, '失稳突变')), folding_energies, changes):
        py = energy_y(energy)
        s.line(left, py, left + 167, py, color, 4)
        direction = math.copysign(1, py - wt_y)
        arrow(s, ((left + 26, wt_y + 7 * direction), (left + 26, py - 13 * direction)), color, width=2.5)
        s.text(left + 44, py + 27 * direction, f'ΔG = {energy:.1f}'.replace('-', '−'), 19, color, weight=700)
        s.text(left + 51, (wt_y + py) / 2 - 5, label, 18, color, weight=700)
        s.text(left + 51, (wt_y + py) / 2 + 22,
               f'ΔΔG = {change:+.1f}'.replace('-', '−'), 18, color, weight=700)

    card(s, 85, 676, 668, 87, MINT, 'ΔΔG < 0 表示稳定化',
         ('本例 −10.5 − (−8.0) = −2.5；−4.5 − (−8.0) = +3.5。',), TEAL)
    card(s, 85, 789, 668, 122, ROSE, '部分工具使用相反的符号约定',
         ('先核对输出表头，再用已知稳定化突变做正对照。',
          '例如用已验证能使 Tm 升高 5–10 °C 的突变检查方向。'), CORAL)

    origin, peripheral, blind = (979, 444), (1267, 444), (1457, 563)
    s.line(909, 563, 1503, 563, MUTED, 1.7, arrow=True)
    s.line(909, 563, 909, 323, MUTED, 1.7, arrow=True)
    s.text(910, 298, '催化效率 kcat/Km', 18, MUTED)
    center(s, 1206, 596, '热稳定性 Tm 增高 →', 18, MUTED)
    s.text(898, 569, '0', 17, MUTED, 'end')
    s.path(f'M {origin[0]} {origin[1]} C 1090 444 1190 444 {peripheral[0]} {peripheral[1]}',
           TEAL, 3, marker_end='url(#arrTeal)')
    s.path(f'M {origin[0]} {origin[1]} C 1185 453 1368 470 {blind[0]} {blind[1]}',
           CORAL, 3, stroke_dasharray='8 5', marker_end='url(#arrCoral)')
    for (x, y), color in ((origin, INK), (peripheral, TEAL), (blind, CORAL)):
        s.circle(x, y, 5.8, color, WHITE, 1.5)
    s.text(957, 416, '野生型', 18, INK, weight=700)
    s.text(1223, 390, '外围加固', 20, TEAL, weight=700)
    s.text(1223, 419, 'Tm 提高，催化效率保持', 17, TEAL)
    s.text(1337, 517, '盲改口袋', 20, CORAL, 'end', 700)
    s.text(1337, 544, '示例：Tm 85 °C，催化归零', 17, CORAL, 'end')

    s.line(848, 624, 1517, 624, GRID)
    s.text(852, 659, '保护催化核心与功能界面', 22, weight=700)
    cx, cy, px_per_A = 1001, 789, 10
    s.circle(cx, cy, radius_max * px_per_A, MINT, TEAL, 1.6)
    s.circle(cx, cy, radius_min * px_per_A, WHITE, TEAL, 1.6)
    for x, y in ((987, 779), (1013, 780), (1000, 804)):
        s.circle(x, y, 7.5, CORAL)
    for x, y in ((901, 815), (1098, 817), (1078, 718)):
        s.circle(x, y, 6, BLUE)
    s.line(cx, cy + 28, cx, cy + radius_max * px_per_A, TEAL, 2)
    s.circle(cx, cy + radius_max * px_per_A, 4.2, TEAL)
    s.text(1118, 736, f'示例保护半径：{radius_min}–{radius_max} Å', 23, TEAL, weight=700)
    s.text(1118, 775, '固定催化及界面关键位点。', 19, INK)
    s.text(1118, 812, '从外围表面或空腔填充位点选点。', 19, BLUE)
    s.text(1118, 849, '实验复核 Tm 与 kcat/Km。', 19, INK)
    s.foot('右图轨迹及位点分布为教学示意。蛋白工程的稳定性与催化效率应分别实测。')
    s.model(dict(schematic=True, folding=dict(convention='dG_fold(mutant) - dG_fold(wild type)',
                 dG_fold_definition='G_folded - G_unfolded', unit='kcal/mol',
                 wild_type=wild_type, variants=[dict(label='stabilizing', dG=folding_energies[0], ddG=changes[0]),
                                           dict(label='destabilizing', dG=folding_energies[1], ddG=changes[1])],
                 tool_sign_can_be_reversed=True, positive_control_delta_Tm_C_example=[5, 10]),
                 tradeoff=dict(x='thermal stability Tm', y='catalytic efficiency kcat/Km',
                               blind_catalytic_pocket_mutation=dict(example_Tm_C=85, catalytic_efficiency=0),
                               protected_core_and_interface_radius_A=[radius_min, radius_max],
                               protected_radius_is_illustrative=True,
                               peripheral_options=['surface mutations', 'cavity filling'],
                               peripheral_goal='increase Tm while preserving kcat/Km')))
    return s.save()


def variant_effect_gate():
    s = SVG('08-06-variant-effect-dms-and-wetlab-gate.svg', '突变效应预测的互补性与湿实验门控',
            '用 DMS 衡量预测排序，用四类实测指标确认设计蛋白是否达到目标。', 975)
    pair(s, 715, ('突变效应矩阵与 DMS 排序验证', 'AlphaMissense 源自 AlphaFold，与纯序列 LLR 是不同预测器'),
         ('从干实验筛选到湿实验', '样品与目标功能通过四道门控'))
    edges = (84, 186, 357, 528, 752)
    matrix = (
        (('证据维度',), ('FoldX / Rosetta', '折叠 ΔΔG'), ('ESM-2 LLR', '序列上下文相容性'),
         ('AlphaMissense', '人类错义变异致病性')),
        (('模型依据',), ('结构能量项', '位阻、氢键等'), ('掩码语言模型', '突变型相对野生型'),
         ('结构与进化上下文', '人类及灵长类群体变异数据')),
        (('稳定性',), ('估算折叠代价', '有能量量纲'), ('提供相容性线索', '不是折叠 ΔΔG'),
         ('不是稳定性估计', '致病性分数不等于 ΔΔG')),
        (('功能',), ('局部结构应力', '难刻画远端别构'), ('提供进化约束线索', '不直接预测功能'),
         ('面向人类错义变异', '不直接预测酶活或结合')),
    )
    for row_index, row in enumerate(matrix):
        top = 263 + row_index * 88
        for col_index, (left, right, lines) in enumerate(zip(edges, edges[1:], row)):
            primary = (row_index == 2 and col_index == 1) or (row_index == 3 and col_index in (2, 3))
            fill = SKY if row_index == 0 else MINT if primary else C['pale']
            color = BLUE if row_index == 0 else TEAL if primary else INK
            s.rect(left, top, right - left - 4, 82, fill, r=5)
            baseline = top + (34 if len(lines) == 2 else 48)
            for index, line in enumerate(lines):
                center(s, (left + right - 4) / 2, baseline + index * 26,
                       line, 18, color if index == 0 else MUTED, 700 if index == 0 else 400)

    s.rect(84, 638, 668, 200, SAND, r=12)
    s.text(104, 677, 'ProteinGym  ·  深度突变扫描（DMS）', 22, GOLD, weight=700)
    box(s, 106, 712, 179, 53, '模型预测排名', WHITE, INK, size=18)
    box(s, 300, 712, 236, 53, 'Spearman ρ', WHITE, GOLD, size=21)
    box(s, 551, 712, 179, 53, 'DMS 实测排名', WHITE, INK, size=18)
    s.text(104, 806, '统一分数方向，再比较单模型与联合评分的排序一致性。', 18, INK)

    gates = (
        ('01', '可溶产量 / 滴度 + SEC', '可溶性表达与样品均一性',
         '用产量或滴度量化可溶性表达；SEC 检查聚集与寡聚状态。', SKY, BLUE),
        ('02', 'nanoDSF', '热稳定性 Tm', '测定热转变温度，核对稳定化效果', SAND, GOLD),
        ('03', 'SPR / BLI', '结合亲和力与动力学', '实测 Kd 及结合速率 kon、解离速率 koff', LILAC, PURPLE),
        ('04', '酶活实验', '催化效率 kcat/Km', '验证保留或提升目标催化功能', MINT, TEAL),
    )
    for index, (number, assay, label, detail, fill, color) in enumerate(gates):
        top = 263 + index * 150
        s.rect(847, top, 670, 125, fill, r=12)
        s.rect(865, top + 16, 39, 35, WHITE, r=7)
        center(s, 884.5, top + 41, number, 17, color, 700)
        s.text(921, top + 41, assay, 23, color, weight=700)
        s.text(867, top + 77, label, 21, INK, weight=700)
        s.text(867, top + 108, detail, 18, MUTED)
        if index < len(gates) - 1:
            arrow(s, ((1182, top + 128), (1182, top + 145)), width=2)

    s.foot('矩阵概括证据来源。Spearman ρ 衡量预测与 DMS 实测排名的一致程度，四维门控提供候选蛋白的实测证据。')
    s.model(dict(schematic=True, matrix_type='qualitative complementarity', predictors=[
        dict(methods=['FoldX', 'Rosetta'], score='folding ddG',
             evidence=['steric clashes', 'hydrogen bonds', 'hydrophobic packing'],
             limitation='limited treatment of distal functional and allosteric effects'),
        dict(methods=['ESM-2 LLR'], score='relative contextual sequence compatibility',
             evidence=['sequence-only masked language model'], limitation='not a folding free energy or functional assay'),
        dict(methods=['AlphaMissense'], score='human missense variant pathogenicity',
             model_type='AlphaFold-derived pathogenicity predictor, not a sequence-only LLR',
             evidence=['structural context', 'evolutionary conservation', 'human and primate population variants'])],
        dms_benchmark=dict(name='ProteinGym', assay='deep mutational scanning', metric='Spearman rho',
                           comparison='predicted versus experimental ranks', normalize_score_direction=True),
        wet_lab_gates=[
            dict(gate='soluble expression and sample homogeneity',
                 soluble_expression=dict(readouts=['soluble yield', 'soluble titer']),
                 size_exclusion=dict(assay='SEC', checks=['aggregation', 'oligomeric state'])),
            dict(assay='nanoDSF', readouts=['Tm']),
            dict(assay='SPR / BLI', readouts=['Kd', 'kon', 'koff']),
            dict(assay='enzyme activity assay', readouts=['kcat/Km'])]))
    return s.save()


FIGURES = (md_forcefield, pbc_trajectory, binding_energy, design_funnel, stability_tradeoff, variant_effect_gate)


def audit(paths, report):
    from geometry import audit_svg

    preview_dir = Path(tempfile.mkdtemp(prefix='struct-g56-preview-'))
    results = []
    for path in paths:
        root = ET.parse(path).getroot()
        result = audit_svg(path, root, preview_dir=preview_dir)
        result['model_valid'] = isinstance(json.loads(root.attrib['data-model']), dict)
        results.append(result)

    payload = dict(render_engine='librsvg / Pango', preview_dir=str(preview_dir), figures=results)
    report.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    for result in results:
        counts = ' '.join(f'{name}={len(result[name])}' for name in ISSUES)
        print(f"{result['file']} xml_valid={result['xml_valid']} {counts}")
    print(f'PNG previews: {preview_dir}')
    return all(result['xml_valid'] and result['model_valid'] and result['width'] == 1600
               and not any(result[name] for name in ISSUES) for result in results)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--audit', type=Path, help='render PNG previews and write the SVG geometry report')
    args = parser.parse_args()
    paths = [plot() for plot in FIGURES]
    if args.audit:
        return 0 if audit(paths, args.audit) else 1
    for path in paths:
        print(path.name)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
