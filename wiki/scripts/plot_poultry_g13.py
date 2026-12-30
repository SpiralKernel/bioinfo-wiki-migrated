#!/usr/bin/env python3
"""Build six editable teaching SVGs for Topic 13 Subdomain 01."""

from argparse import ArgumentParser
from pathlib import Path
import sys
import xml.etree.ElementTree as ET

sys.dont_write_bytecode = True

from plot_meta_g12 import normalize_description
from plot_reading import (
    macro_micro_recomb,
    grcg7w_ggswu1,
    zw_incomplete_dosage,
    chrz_haploid_vcf,
    layer_chips_imputation,
)
from plot_spatial_g12 import audit, smart_card, smart_table
from plot_struct_g34 import (
    BLUE, CORAL, GOLD_INK, INK, MINT, MUTED, PALE, ROOT, ROSE,
    SAND, SKY, TEAL, SVG as StructSVG, axes, center, pair,
)

OUT = ROOT / '13-蛋鸡遗传育种与生信实战/assets'


class PoultrySVG(StructSVG):
    def save(self, model):
        self.model(model)
        normalize_description(self.root)
        ET.indent(self.root, space='  ')
        path = OUT / self.name
        ET.ElementTree(self.root).write(path, encoding='utf-8', xml_declaration=True)
        return path


def chicken_domestication():
    s = PoultrySVG('13-03-chicken-domestication-spadiceus.svg',
                   '家鸡驯化谱系（863 基因组）：红原鸡起源与现代蛋鸡三大遗传脉络',
                   'Wang 等 (Cell Res 2020) 定锚云南–缅甸–泰北红原鸡 Gallus gallus spadiceus 为主驯化祖先，渗入灰原鸡 BCDO2 黄皮', 920)
    pair(s, 678,
         ('863 份全基因组揭示驯化单一起点与后续种间渗入', 'G. g. spadiceus 初次驯化 → 南亚/东南亚杂交吸收 BCDO2 等性状'),
         ('现代蛋鸡三大血统：白来航 vs 褐壳系 vs 中国地方鸡', '闭锁程度、LD 长度与产蛋性能分化决定芯片与 GWAS 策略'))

    smart_card(s, 78, 266, 678, 174, MINT, '野生祖先定锚：Gallus gallus spadiceus（Wang 等, Cell Res 2020）',
               ('全基因组系统发育证实家鸡最初驯化自分布于中国云南西南部、缅甸与泰国北部的红原鸡亚种 spadiceus；',
                '后随迁徙同周边红原鸡其他亚种及近缘野鸡发生连续混合渐渗。'), TEAL)
    smart_card(s, 78, 458, 678, 174, SKY, '跨物种渗入名场面：灰原鸡（G. sonneratii）贡献 BCDO2 黄皮肤',
               ('现代商业蛋鸡与黄羽鸡极具标志性的黄色皮肤/胫色并非红原鸡原生突变，而是源自野生灰原鸡的顺式',
                '调控变异：导致皮肤组织特异性下调 BCDO2 酶，令膳食类胡萝卜素显色沉积（Eriksson 2008）。'), BLUE)
    smart_card(s, 78, 650, 678, 164, PALE, '生信群遗警示',
               ('研究地方鸡“驯化选择信号（Sweeps）”时务必纳入多地域野生红原鸡 G. g. spadiceus 群体做对立参考基线！',), MUTED)

    smart_table(s, (842, 1018, 1254, 1520), 270, 74,
                ('蛋鸡血统分支', '典型代表品种', '遗传结构与生信核心特征'),
                [('地中海白壳系', '白来航 White Leghorn', '极强闭锁；极低 Ne；长 ROH；LD 高；无抱窝'),
                 ('重型褐壳纯系', '罗岛红 / 洛克品种', '较高体维；耐非笼养；常作褐/粉壳蛋配套系'),
                 ('中国地方蛋鸡', '仙居/东乡绿壳/乌骨', '多样性极高；LD 极快衰减；富含特殊质量变异')],
                color=BLUE, highlights=(0, 2), font_size=15)

    smart_card(s, 842, 588, 678, 226, SAND, '跨血统整合 GWAS 的常见谬误：忽略品种祖先混杂（Admixture）',
               ('若直接把白来航、褐壳品系与地方绿壳鸡直接混合做全基因组关联却未严控 PCA 前 5–10 维主成分或 GRM：',
                '所有区分白壳 vs 地方鸡的驯化固定差异（如黄皮 BCDO2、羽色位点）会全部冒充产蛋关联假峰！',), GOLD_INK)

    s.foot('Wang et al., Cell Res 2020 (863 基因组, G. g. spadiceus); Eriksson et al., PLoS Genet 2008 (BCDO2)。')
    return s.save(dict(
        wang_2020_genomes=863,
        primary_ancestor='Gallus gallus spadiceus',
        bcdo2_introgression_donor='Gallus sonneratii (Grey junglefowl)',
        layer_lineages=['White Leghorn', 'Brown-egg (RIR/Rock)', 'Chinese indigenous layers'],
    ))


FIGURES = (
    macro_micro_recomb,
    grcg7w_ggswu1,
    zw_incomplete_dosage,
    chrz_haploid_vcf,
    chicken_domestication,
    layer_chips_imputation,
)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--audit', type=Path, help='render PNG previews and write a geometry audit report')
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    paths = [figure() for figure in FIGURES]
    if args.audit:
        return 0 if audit(paths, args.audit, prefix='poultry-g13-preview-') else 1
    for path in paths:
        print(path.name)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
