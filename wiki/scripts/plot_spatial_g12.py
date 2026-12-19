#!/usr/bin/env python3
"""Build six editable teaching SVGs for Topic 10 Chapters 01–02 and shared smart layout helpers."""

from argparse import ArgumentParser
import json
import math
from pathlib import Path
import sys
import tempfile
import xml.etree.ElementTree as ET

sys.dont_write_bytecode = True

from plot_meta_g12 import normalize_description
from plot_struct_g34 import (
    BLUE, CORAL, GOLD, GOLD_INK, INK, MINT, MUTED, PALE, ROOT, ROSE,
    SAND, SKY, TEAL, TE_INK, SVG as StructSVG, axes, center, key, pair,
)

OUT = ROOT / '10-空间组学与单细胞多模态整合/assets'
GRID = '#DFE7EC'
WHITE = '#FFFFFF'


class SVG(StructSVG):
    def save(self):
        normalize_description(self.root)
        ET.indent(self.root, space='  ')
        path = OUT / self.name
        ET.ElementTree(self.root).write(path, encoding='utf-8', xml_declaration=True)
        return path


def est_width(text, size):
    """Conservative pixel width estimator for mixed CJK + ASCII text."""
    total = 0.0
    for ch in text:
        if ord(ch) > 127 and ch not in '·—−×÷≤≥≈≠±∈→⇒•（）【】「」：，。；、！？‘’“”':
            total += size * 1.05
        elif ch in '·•':
            total += size * 0.45
        elif ord(ch) > 127:
            total += size * 0.98
        elif ch in 'WMQ@%&':
            total += size * 0.85
        elif ch in 'il1.,:;!| ':
            total += size * 0.35
        else:
            total += size * 0.60
    return total


def wrap_line(text, max_px, size):
    """Wrap mixed CJK/ASCII strings so every rendered line fits strictly within max_px."""
    if est_width(text, size) <= max_px:
        return [text]
    out, cur = [], ''
    i = 0
    while i < len(text):
        ch = text[i]
        # Keep ASCII alphanumeric tokens intact unless token itself exceeds max_px
        if ord(ch) < 128 and ch not in ' ,;()':
            j = i
            while j < len(text) and ord(text[j]) < 128 and text[j] not in ' ,;()':
                j += 1
            tok = text[i:j]
            if cur and est_width(cur + tok, size) > max_px:
                out.append(cur.rstrip())
                cur = tok
            else:
                cur += tok
            i = j
        else:
            if cur and est_width(cur + ch, size) > max_px:
                out.append(cur.rstrip())
                cur = '' if ch == ' ' else ch
            else:
                cur += ch
            i += 1
    if cur.strip():
        out.append(cur.rstrip())
    return out


def smart_card(s, x, y, w, h, fill, title, lines, color=TEAL, title_size=21, body_size=17):
    """Draw a rounded card whose title and wrapped body lines stay strictly inside [x, x+w] x [y, y+h]."""
    s.rect(x, y, w, h, fill, r=12)
    max_w = w - 42
    t_size = title_size
    while est_width(title, t_size) > max_w and t_size > 15:
        t_size -= 1
    s.text(x + 20, y + 32, title, t_size, color, weight=700)

    wrapped = []
    for ln in lines:
        wrapped.extend(wrap_line(ln, max_w, body_size))
    step = 26
    cur_size = body_size
    avail_h = h - 48
    if wrapped and len(wrapped) * step > avail_h:
        cur_size = max(14, body_size - 2)
        wrapped = []
        for ln in lines:
            wrapped.extend(wrap_line(ln, max_w, cur_size))
        step = max(21, int(avail_h / max(len(wrapped), 1)))
    for idx, ln in enumerate(wrapped):
        ty = y + 60 + idx * step
        if ty <= y + h - 8:
            s.text(x + 20, ty, ln, cur_size, INK)


def smart_table(s, edges, top, row_height, headers, rows, color=BLUE, highlights=(), font_size=16):
    """Render a crisp zebra table ensuring every cell fits inside its cell rect."""
    width = edges[-1] - edges[0]
    for i, row in enumerate((headers, *rows)):
        y = top + i * row_height
        fill = SKY if i == 0 else MINT if i - 1 in highlights else ('#F2F6F7' if i % 2 else '#FAFCFC')
        s.rect(edges[0], y, width, row_height - 2, fill, r=5)
        for j, value in enumerate(row):
            cell_w = (edges[j + 1] - edges[j]) - 14
            sz = font_size
            txt = str(value)
            while est_width(txt, sz) > cell_w and sz > 12:
                sz -= 1
            center(s, (edges[j] + edges[j + 1]) / 2, y + row_height / 2 + sz * 0.32, txt,
                   sz, color if i == 0 else INK, 700 if i == 0 or j == 0 else 400)


def badge(s, cx, cy, w, h, fill, label, text_color=WHITE, size=15, r=8):
    """Draw a rounded rectangular pill with strictly contained centered text."""
    s.rect(cx - w / 2, cy - h / 2, w, h, fill, r=r)
    center(s, cx, cy + size * 0.35, label, size, text_color, 700)


def audit(paths, report, prefix='spatial-g12-preview-'):
    from geometry import audit_svg

    preview_dir = Path(tempfile.mkdtemp(prefix=prefix))
    issue_keys = ('text_collisions', 'text_graphic_collisions', 'outside_canvas', 'graphics_outside_canvas')
    results = []
    success = True
    for path in paths:
        root = ET.parse(path).getroot()
        json.loads(root.attrib['data-model'])
        result = audit_svg(path, root, preview_dir=preview_dir)
        results.append(result)
        counts = {name: len(result[name]) for name in issue_keys}
        print(f'{path.name} xml_valid={result["xml_valid"]} '
              + ' '.join(f'{name}={count}' for name, count in counts.items()))
        success &= result['xml_valid'] and not any(counts.values())
    report.write_text(json.dumps(dict(render_engine='librsvg / Pango', preview_dir=str(preview_dir),
                                      figures=results), ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    return success


def platforms_resolution():
    s = SVG('10-01-spatial-platforms-resolution-and-capture.svg',
            '空间组学平台分辨率：捕获网格与光学定位不可混为一谈',
            '测序捕获平台受点距与弥散限制；原位成像达亚微米单分子精度，但受预设面板基因数制约', 920)
    pair(s, 678,
         ('测序捕获阵平台（全转录组覆盖）', '特征尺寸（Spot/Bin）、中心距 Pitch 与捕获覆盖面积'),
         ('原位光学成像平台（单分子亚微米）', '单分子定位精度高，但基因面板数量存在预选择偏倚'))

    smart_table(s, (78, 206, 354, 514, 756), 270, 56,
                ('测序平台', '特征尺寸', '中心距 Pitch', '覆盖 / 特点'),
                [('Visium v1/v2', '55 µm 圆点', '100 µm', '约 27% 覆盖面积'),
                 ('Visium HD', '2 µm 方格', '无间隙连续铺排', '标准 8 / 16 µm 分箱'),
                 ('Slide-seqV2', '10 µm 磁珠', '紧密随机铺排', '近细胞尺度；无面板'),
                 ('Stereo-seq', '220 nm 球斑', '500 nm', 'DNB 阵；常聚箱分析')],
                highlights=(1,))

    smart_card(s, 78, 564, 678, 126, SKY, '物理指标三分原则（切勿混淆）',
               ('1. 捕获直径（Spot size）≠ 点间空白（Pitch 间距）≠ mRNA 横向扩散半径；',
                '2. 二微米微格 UMI 稀疏，常须依核染色轮廓聚合成细胞级或 8 µm 标准箱。'), BLUE)
    smart_card(s, 78, 704, 678, 110, SAND, '测序捕获敏感度核心制约',
               ('同一 55 µm 圆孔常混叠 3–15 颗异型细胞；无法直接等效为单细胞分辨率。',), GOLD_INK)

    smart_table(s, (842, 974, 1134, 1304, 1520), 270, 56,
                ('原位平台', '光学定位精度', '常规基因面板', '代表性风险'),
                [('Xenium', '0.2125 µm/px', '313–5,000 基因', '面板之外基因不可见'),
                 ('MERSCOPE', '~100 nm', '数百至千余基因', '多轮荧光光学拥挤效应'),
                 ('CosMx SMI', '~50 nm', '1K–6K / WTX 扩展', '缺膜时扩核引入溢漏')],
                color=TEAL, highlights=(0,))

    smart_card(s, 842, 506, 678, 146, MINT, '两类平台敏感度公平对比口径',
               ('禁直接拿“55 µm Visium 单点总基因数”对比“单颗 Xenium 细胞”；',
                '须统一折算到等面积密度（UMI 或解码转录本数 / 每 100 µm²），并标注全转录组无偏 vs 靶向面板先验。'), TEAL)
    smart_card(s, 842, 668, 678, 146, ROSE, '原位成像面板设计偏倚警示',
               ('若靶向面板只收录 T 细胞或纤维母细胞特征而遗漏髓系稀缺通路，',
                '下游微生态发现与通讯分析必然丢失面板之外的关键生物学信号。'), CORAL)

    s.foot('数值来自各平台官方规格与 You et al., Nat Methods 2024；2 µm 原生方格不能等价为完整单细胞。')
    s.model(dict(
        sequencing_platforms=[
            dict(name='Visium_v1_v2', spot_um=55, pitch_um=100, tissue_capture_pct=27),
            dict(name='Visium_HD', grid_um=2, standard_bin_um=[8, 16], contiguous=True),
            dict(name='Slide-seqV2', bead_um=10),
            dict(name='Stereo-seq', spot_nm=220, pitch_nm=500),
        ],
        imaging_platforms=[
            dict(name='Xenium', pixel_um=0.2125, panel_genes_range=[313, 5000]),
            dict(name='MERSCOPE', localization_nm=100),
            dict(name='CosMx', localization_nm=50, panel_min=1000, wtx_capable=True),
        ],
    ))
    return s.save()


def deconvolution_rctd():
    s = SVG('10-01-spot-deconvolution-rctd-and-cell2location.svg',
            'Spot 解卷积：RCTD 泊松加性算例与 cell2location 层级背景',
            '以参考单细胞图谱还原 55 µm 混合点组成；若参考漏掉现场细胞型，权重将被强行摊派', 920)
    pair(s, 678,
         ('RCTD（Cable 等, 2022）：泊松随机效应加性模型', 'Y_ig ~ Poisson(N_i · exp(γ_j + α + ε) · Σ β_ik μ_kj)'),
         ('cell2location（Kleshchevnikov 等, 2022）：NB 层级模型', '分离绝对细胞丰度 w_sf 与基因游离背景 a_bsg，取保守 q05'))

    smart_card(s, 78, 266, 678, 148, SKY, '55 µm 混杂 Spot 输入算例（N = 1,000 总 UMI）',
               ('上皮细胞占比 β₁ = 0.75（基因均表达率 μ₁ = 0.020），淋巴占比 β₂ = 0.25（μ₂ = 0.002）；',
                '平台缩放因子 e^γ = 1.2，简化示例随机效应 α = ε = 0。'), BLUE)
    s.line(417, 420, 417, 456, MUTED, 2.0, arrow=True)
    smart_card(s, 78, 464, 678, 158, MINT, '泊松期望计数解析计算过程',
               ('加权混合率 = 0.75 × 0.020 + 0.25 × 0.002 = 0.0155',
                '期望表达 E[Y_ig] = 1,000 × 0.0155 × 1.2 = 18.6 UMI',
                '实测计数 Y_ig 为围绕均值 18.6 抽样的离散整数泊松随机变量。'), TEAL)
    smart_card(s, 78, 638, 678, 176, SAND, 'RCTD 运行模式边界（必分 doublet vs full）',
               ('• doublet_mode = "doublet"：限制单点最多 1–2 类细胞，适用 Slide-seq / 8 µm HD；',
                '• doublet_mode = "full"：开放全部细胞类型回归，55 µm 多细胞 Spot 必须用此模式。'), GOLD_INK)

    steps_data = [
        (268, 134, SKY, BLUE, '1. 匹配单细胞参考特征表达 μ_fg / g_fg',
         ('须来自相同组织来源与生理微环境；严禁拿外周血参考解卷积实性器官肿瘤切片。',)),
        (418, 146, MINT, TEAL, '2. 绝对尺度负二项推断 + 加性游离背景 a_bg',
         ('Var(Y_sg) = μ_sg + μ_sg² / φ_bg；a_bg 吸收弥散环境游离 mRNA；',
          '须结合配对 H&E 核计数设定先验 N_cells_per_location（随 8/55 µm 按面积调整）。')),
        (580, 118, SAND, GOLD_INK, '3. 导出保守后验 q05_cell_abundance_w_sf',
         ('使用 5% 后验下分位数（q05）而非均值，防止将稀疏低置信信号吹捧为稳定浸润。',)),
        (714, 100, ROSE, CORAL, '失效红线：参考图谱遗漏某类真实细胞',
         ('缺失亚群的所有特征基因会被强行按相似性摊派给最相近已知类型（制造假阳性）。',)),
    ]
    for idx, (top, h, fill, ink, title, lines) in enumerate(steps_data):
        smart_card(s, 842, top, 678, h, fill, title, lines, ink)
        if idx < 3:
            s.line(1181, top + h + 3, 1181, steps_data[idx + 1][0] - 4, MUTED, 1.5, arrow=True)

    s.foot('定量算例来自章节手算验证；绝对丰度估计受 H&E 细胞密度先验与正则超参 detection_alpha 共同影响。')
    s.model(dict(
        rctd_worked_example=dict(N=1000, beta=[0.75, 0.25], mu=[0.020, 0.002],
                                 exp_gamma=1.2, alpha=0, epsilon=0,
                                 mixed_rate=0.0155, expected_count=18.6,
                                 modes=dict(visium_55um='full', high_res_8um='doublet')),
        cell2location=dict(distribution='Gamma-Poisson (Negative Binomial)',
                           additive_background='a_b(s)g', conservative_posterior='q05_cell_abundance_w_sf',
                           detection_alpha_examples=[20, 200]),
    ))
    return s.save()


def tangram_and_binning():
    s = SVG('10-01-tangram-mapping-and-binning-pitfalls.svg',
            'Visium HD 多尺度分箱权衡与 Tangram 映射密度陷阱',
            '2 µm 原生方格不能直当作完整单细胞；Tangram 默认 lambda_d = 0 使 density_prior 静默失效', 920)
    pair(s, 678,
         ('Visium HD 三档分箱（2 / 8 / 16 µm）尺度权衡', '原生 2 µm 极其稀疏且易将单颗细胞边缘切碎'),
         ('Tangram 空间重投射 Ĝ = Mᵀ S 与参数黑洞', '行 Softmax 约束概率分配 + Held-out 基因交叉核验'))

    bins = [
        (270, ROSE, CORAL, '2 × 2 µm 原生微格（远小于常规 8–15 µm 细胞）',
         ('单格仅几十个 UMI、零值极高且只截获细胞一角；禁止直接按单细胞跑常规 Leiden/DEG。',)),
        (426, MINT, TEAL, '8 × 8 µm 标准分析箱（4×4 = 16 微格聚合，推荐尺度）',
         ('接近常规淋巴/上皮细胞截面；也可依核染色轮廓做 Bin2Cell 聚合合并后再分析。',)),
        (582, SKY, BLUE, '16 × 16 µm 宏微区域箱（稳健信号与区域通路视角）',
         ('牺牲单细胞分割度换取高捕获深度，但必然把紧邻的 2–4 颗细胞混合在同格之中。',)),
    ]
    for top, fill, ink, title, lines in bins:
        smart_card(s, 78, top, 678, 134, fill, title, lines, ink)
    smart_card(s, 78, 732, 678, 82, PALE, '分析口径记录准则',
               ('任何下游图谱均须写明使用 square_008um、square_016um 或细胞掩膜重聚口径。',), MUTED)

    smart_card(s, 842, 270, 678, 184, SKY, 'Tangram 核心矩阵对齐公式：Ĝ = Mᵀ S',
               ('参考单细胞矩阵 S（细胞 × 基因）与 Softmax 行归一化分配阵 M（细胞 × 空间点）',
                '优化交集基因 cosine 相似度使 Mᵀ S 逼近实测空间矩阵 G；',
                '未实测基因本质上是参考细胞加权插补（不可当实测金标准）。'), BLUE)
    smart_card(s, 842, 472, 678, 166, ROSE, 'Tangram 0.4.0 静默陷阱：默认 lambda_d = 0',
               ('即使显式向 map_cells_to_space() 传入密度先验 density_prior，',
                '若忘传正权值 lambda_d > 0，密度约束项系数始终为零（完全不生效）！'), CORAL)
    smart_card(s, 842, 656, 678, 158, MINT, '留出基因验证（Held-out Gene Validation）防过拟合',
               ('拟合时切忌全基因闭环训练，必须保留 10–20% 空间实测基因不参与优化，',
                '独立检验未参与训练基因的空间重投射真实相关性。'), TEAL)

    s.foot('Tangram 模型见 Biancalani et al., Nat Methods 2021；高密度平台务必核对细胞分裂边界与总计数下限。')
    s.model(dict(
        visium_hd_bins_um=[2, 8, 16],
        typical_cell_diameter_um=[8, 15],
        tangram=dict(equation='G_hat = M^T S', row_normalization='softmax',
                     default_lambda_d_zero_bug=True, requires_positive_lambda_d=True,
                     requires_held_out_gene_validation=True),
    ))
    return s.save()


def cell_segmentation_bleedover():
    s = SVG('10-02-cell-segmentation-and-bleedover-artifact.svg',
            '原位细胞分割与边界溢漏：扩核策略会捏造“假双阳性细胞”',
            '缺细胞膜染色时的固定半径物理扩核将相邻细胞质转录本划入邻核；Baysor/Proseg 借点密度重划边界', 920)
    pair(s, 678,
         ('图像核掩膜固定扩核（15 µm / 5 µm vs 0 µm）误差机制', '紧邻淋巴与肿瘤细胞间出现严重跨膜转录本溢漏（Bleed-over）'),
         ('概率点级分割（Baysor / Proseg）与溢漏防线', '直接围绕亚细胞分子点坐标重塑真实三维概率边界'))

    smart_card(s, 78, 266, 678, 250, SKY, '紧贴细胞对的核掩膜膨胀溢漏物理过程',
               ('肿瘤细胞（左，EPCAM+）紧贴浸润 T 细胞（右，CD3E+）；物理扩核跨界吞噬胞质。',), BLUE)
    # Schematic cells comfortably separated from text above & below
    s.rect(176, 367, 148, 76, ROSE, CORAL, r=38, **{'stroke-width': 2.0})
    badge(s, 250, 405, 76, 26, CORAL, '肿瘤核', size=15)
    s.rect(472, 370, 136, 70, MINT, TEAL, r=35, **{'stroke-width': 2.0})
    badge(s, 540, 405, 82, 26, TEAL, 'T 细胞核', size=15)
    s.rect(115, 353, 270, 104, 'none', CORAL, r=52, **{'stroke-width': 2, 'stroke-dasharray': '7 5'})
    center(s, 417, 492, '旧 XOA 15 µm 扩核圈吞噬邻细胞胞质 → EPCAM+CD3E+ 假双阳', 16, CORAL, 700)

    smart_table(s, (78, 286, 420, 756), 532, 54,
                ('Xenium / 分割扩张模式', '扩张半径', '优缺点与溢漏特征'),
                [('旧 XOA 默认物理扩核', '15 µm', '极高跨界溢漏；虚增排异标记双阳'),
                 ('新版缩减物理扩核', '5 µm', '降远端吞噬，致密免疫灶仍有误收'),
                 ('零扩核（纯核内对照）', '0 µm', '溢漏最低干净对照，会舍弃胞质 RNA')],
                color=BLUE, highlights=(2,))
    smart_card(s, 78, 756, 678, 58, ROSE, '警戒信号：无生理依据的高比例 EPCAM+CD3E+ 共表达', (), CORAL, title_size=18)

    smart_table(s, (842, 1030, 1255, 1520), 270, 58,
                ('分割工具路线', '主要物理输入信号', '擅长情景与局限'),
                [('Cellpose 图像流', 'DAPI 核 + 膜蛋白染色', '膜全时准；缺膜慎用物理外扩'),
                 ('Baysor 马尔可夫', '单分子 x,y + 基因共现', '无需膜染料；修正核外错配'),
                 ('Proseg 概率生成', '3D 点分布 + 扩散模型', '速度快；查 UMI 下限防碎裂')],
                color=TEAL, highlights=(1, 2), font_size=15)

    smart_card(s, 842, 514, 678, 146, MINT, '循环防伪审计流程（推荐写入方法学附图）',
               ('1. 保留 --expansion-distance=0 纯核内轮廓作为低污染对照集；',
                '2. 报告重分割前后“游离点丢弃占比”及“排异标记者共阳率降幅”；',
                '3. 所有报道的细胞间膜接触通信（第 05 篇）须排查边界溢漏。'), TEAL)
    smart_card(s, 842, 676, 678, 138, SAND, '细胞膜染色决定能否使用常规形态学分割',
               ('一旦缺少清晰膜边界染料，依赖 Voronoi 切分相当于瓜分所有空白，',
                '必然迫使扁平细胞吞入游离邻近基质转录本。'), GOLD_INK)

    s.foot('定量阈值以 Xenium Ranger（15 µm vs 5 µm vs 0 µm）为准；所有跨细胞表型切换发现必须首先排查分割溢漏。')
    s.model(dict(
        expansion_modes=[
            dict(name='legacy_xoa_expansion', radius_um=15, bleedover_risk='high'),
            dict(name='updated_expansion', radius_um=5, bleedover_risk='moderate'),
            dict(name='nuclei_only_control', radius_um=0, bleedover_risk='minimal'),
        ],
        segmentation_methods=['Cellpose', 'Baysor', 'Proseg'],
        mutually_exclusive_check=['EPCAM+CD3E+', 'EPCAM+PTPRC+'],
    ))
    return s.save()


def spatial_autocorr():
    s = SVG('10-02-spatial-autocorrelation-moran-geary.svg',
            "空间自相关 hand-check：Moran's I = 1/3 与 Geary's C = 1/2 精确算例",
            '4 节点无权链 (0,0,1,1) 看似极强空间聚集，在全部 6 种均衡置换中却占有整整 1/3 概率', 920)
    pair(s, 678,
         ('4 节点链算例精确解析推导', '双向无权边 0-1-2-3（S₀ = 6，非行归一化），x = (0, 0, 1, 1)'),
         ("全部 C(4,2) = 6 种重排零分布 vs Multi-slide 切分", "小切片仅靠表观高 I 值即判显著极易引发 I 类错误膨胀"))

    smart_card(s, 78, 266, 678, 188, SKY, '图拓扑与节点中心化离差（均值 x̄ = 0.5, Σ z_i² = 1.0）', (), BLUE)
    node_xs = (176, 336, 496, 656)
    for x1, x2 in zip(node_xs[:-1], node_xs[1:]):
        s.line(x1 + 34, 354, x2 - 34, 354, MUTED, 3.0)
    for idx, (nx, val, ztxt, col) in enumerate(zip(node_xs, (0, 0, 1, 1), ('z=-0.5', 'z=-0.5', 'z=+0.5', 'z=+0.5'), (BLUE, BLUE, CORAL, CORAL))):
        badge(s, nx, 354, 64, 34, col, f'x={val}', WHITE, 17)
        center(s, nx, 412, f'点{idx} ({ztxt})', 15, INK)

    smart_card(s, 78, 472, 678, 178, MINT, "Moran's I 与 Geary's C 逐边拆解验证",
               ('Σ w_ij z_i z_j = 2×(+0.25) + 2×(−0.25) + 2×(+0.25) = +0.50',
                "Moran's I = (4/6) × (0.50/1.0) = 1/3 ≈ 0.3333  (期望 E[I]=−1/3)",
                "跨跳(1,2): 2×(0−1)²=2 ⇒ Geary's C = (3/12)×(2/1.0) = 1/2 = 0.5000  (E[C]=1)"), TEAL)
    smart_card(s, 78, 668, 678, 146, PALE, '统计语义侧重区分',
               ("• Moran's I ∈ [−1, 1]：全局协方差乘积主导，适合宽尺度梯度评估；",
                "• Geary's C ≥ 0：惩罚邻近差平方 (x_i−x_j)²，小于 1 表正相关且对局部阶跃更敏。"), MUTED)

    smart_card(s, 842, 266, 678, 290, SAND, '全部 6 种平衡重排（2 个 0，2 个 1）I 精确分布',
               ('I ∈ {−1, −1/3, +1/3} 各占 2 次！+1/3 的单尾经验比例达 2/6 = 33.3%。',), GOLD_INK)
    px, py = axes(s, 938, 370, 500, 108, (), [0, 1, 2], 4, 2.4, '', '计数', xmin=0)
    center(s, 938 + 250, 370 + 108 + 54, 'I 取值区间', 17, MUTED)
    for i, (lbl, cnt, col) in enumerate((('I = −1', 2, CORAL), ('I = −1/3', 2, BLUE), ('I = +1/3', 2, TEAL)), 1):
        cx = px(i)
        s.rect(cx - 40, py(cnt), 80, py(0) - py(cnt), col, r=5)
        center(s, cx, py(cnt) - 8, f'{cnt} / 6', 16, col, 700)
        center(s, cx, py(0) + 24, lbl, 16, INK, 700)

    smart_card(s, 842, 570, 678, 128, ROSE, 'Squidpy 源码陷阱：spatial_autocorr() 无 library_key',
               ('多片混置跑置换会跨玻片盲区交叉重洗干扰零分布；',
                '务必逐片（Per-slide）独立计算或建区组限定置换！'), CORAL)
    smart_card(s, 842, 712, 678, 102, SKY, 'n_perms = 999 加 1 经验显著性下限',
               ('单尾加 1 经验 p = (k + 1) / (n_perms + 1)，因此 999 次置换最小 P_min = 0.001。',), BLUE)

    s.foot('定量算例经 Python 精确复算验证；高自相关仅说明空间聚集或细胞谱系分布，未必代表空间微环境特异诱导。')
    s.model(dict(
        chain_nodes=4, edges=[(0, 1), (1, 2), (2, 3)], S0=6, row_normalized=False,
        x=[0, 0, 1, 1], z=[-0.5, -0.5, 0.5, 0.5], sum_z_sq=1.0,
        moran_i=dict(exact='1/3', value=round(1 / 3, 4), expected=-round(1 / 3, 4)),
        geary_c=dict(exact='1/2', value=0.5, expected=1.0),
        exact_permutations=dict(total=6, counts_by_I={'-1': 2, '-1/3': 2, '1/3': 2}),
        squidpy_caveats=dict(no_library_key_in_spatial_autocorr=True, min_p_999_plus1=0.001),
    ))
    return s.save()


def ripley_and_nhood():
    s = SVG('10-02-ripley-l-and-nhood-enrichment-caveats.svg',
            "Ripley's L 实现口径差异与邻域富集 Z 分数三大陷阱",
            '同 4 点 20 µm 正方形，Squidpy 除以 N² 得 7.979 µm 而常规无偏除以 n(n-1) 得 9.213 µm', 920)
    pair(s, 678,
         ("Ripley's L(r=20 µm)：4 顶点正方形精确对算", '20×20 µm 窗口 A = 400 µm²；搜索半径 r=20 µm 含 8 对有序相邻边'),
         ('sq.gr.nhood_enrichment 邻域 Z 分数三大盲区', '稀有类零方差 NaN、绝对样本量放大与玻片合并洗牌风险'))

    smart_card(s, 78, 266, 678, 200, SKY, '正方形 4 顶点示例（邻边=20 µm ≤ r，对角 ≈28.28 µm > r）', (), BLUE)
    sx, sy, side = 122, 336, 94
    s.rect(sx, sy, side, side, MINT, TEAL, r=0)
    for cx, cy in ((sx, sy), (sx + side, sy), (sx, sy + side), (sx + side, sy + side)):
        s.circle(cx, cy, 7, TEAL, WHITE, 1.5)
    center(s, sx + side / 2, sy + side / 2 + 5, '20×20', 15, INK, 700)
    s.text(248, 355, '有效有序近邻边对（r ≤ 20 µm）：4 边 × 双向 = 8 对', 17, INK, weight=700)
    s.text(248, 389, '对角线长 = 20√2 ≈ 28.28 µm，被 r = 20 µm 排除在外', 16, MUTED)
    s.text(248, 423, '常规期望 CSR 下 L(r) − r = 0，偏离随分母改变。', 16, MUTED)

    smart_card(s, 78, 484, 330, 196, MINT, 'Squidpy 源码口径（N²）',
               ('N² = 4² = 16',
                'K = 400 × 8 / 16 = 200',
                'L(20) = √(200 / π)',
                '= 7.979 µm'), TEAL)
    smart_card(s, 426, 484, 330, 196, ROSE, '常规未校无偏口径（n(n−1)）',
               ('n(n−1) = 4 × 3 = 12',
                'K = 400 × 8 / 12 = 800/3',
                'L(20) = √(800 / (3π))',
                '= 9.213 µm'), CORAL)
    smart_card(s, 78, 698, 678, 116, SAND, '空洞与非凸组织边界引发“假聚集”',
               ('若组织含腔洞空白却按凸包面积 A_hull 算随机密度，所有细胞均虚高为正聚集。',), GOLD_INK)

    nhood_cards = [
        (268, 134, ROSE, CORAL, '雷区 1：稀有细胞类型置换标准差为 0 → Z = NaN',
         ('极稀疏亚群随机重排时邻接变动为 0，Z_ab = (O_ab − Ō)/s_perm 出现未定义 NaN。',)),
        (418, 152, SAND, GOLD_INK, '雷区 2：Z 分数受样本量 √N 与局部连边密度放大',
         ('10 万细胞原位片上，极微弱占比偏差（2.0% → 2.3%）也可冲上 Z > 30；',
          '严禁孤立仅放 Z 热图，须并列报道绝对邻接边数与观测/期望 Fold 比。')),
        (586, 108, MINT, TEAL, '雷区 3：对称无向图的“有向边”计数 + library_key',
         ('对称边正反两向分别计 1 次；跨片合并务必传入 library_key 锁定片内重排！',)),
        (710, 104, SKY, BLUE, '替代黄金零模型：全存活细胞坐标标签随机置换包络线',
         ('用背景实测有效细胞坐标重排细胞类别标签，彻底扣除组织自身形状偏置。',)),
    ]
    for top, h, fill, ink, title, lines in nhood_cards:
        smart_card(s, 842, top, 678, h, fill, title, lines, ink)

    s.foot('L(20) 数值与 Squidpy 源码一致；比较不同软件输出务必先查 K(r) 分母是 N² 还是 N(N−1) 及边界校正方式。')
    s.model(dict(
        square_edge_um=20, area_um2=400, radius_um=20, ordered_pairs_within_r=8, n_points=4,
        squidpy_formula=dict(denominator=16, L_um=round(math.sqrt(200 / math.pi), 3)),
        standard_unbiased=dict(denominator=12, L_um=round(math.sqrt(800 / (3 * math.pi)), 3)),
        nhood_enrichment=dict(directed_edge_count_on_symmetric_graph=True, rare_zero_variance_nan=True,
                              requires_library_key=True, report_absolute_counts_and_fold=True),
    ))
    return s.save()


FIGURES = (
    platforms_resolution,
    deconvolution_rctd,
    tangram_and_binning,
    cell_segmentation_bleedover,
    spatial_autocorr,
    ripley_and_nhood,
)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--audit', type=Path, help='render PNG previews and write a geometry audit report')
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    paths = [figure() for figure in FIGURES]
    if args.audit:
        return 0 if audit(paths, args.audit, prefix='spatial-g12-preview-') else 1
    for path in paths:
        print(path.name)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
