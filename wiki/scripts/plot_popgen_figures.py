#!/usr/bin/env python3
"""Reproducible teaching SVGs for all six population genetics chapters; Python standard library only.

Run from any directory: python3 scripts/plot_popgen_figures.py
Reuse the sequencing chapter's exact palette, native text and SVG primitives.
All counts are supplied teaching examples, not experimental observations.
"""
from pathlib import Path
import hashlib
import json
import math
import random
import xml.etree.ElementTree as E
from plot_sequencing_figures import SVG as BaseSVG, C, FONT, axes

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / '02-群体遗传与选择信号/assets'
ARTICLES = tuple(sorted(OUT.parent.glob('0[1-6]-*.md')))


class SVG(BaseSVG):
    def __init__(self, name, title, subtitle, h=1100):
        super().__init__(name, title, subtitle, h)
        self.root.find('desc').text = subtitle + '。定量教学示例，非实测数据；所有文字保留为可编辑 SVG text。'

    def model(self, data):
        self.root.set('data-model', json.dumps(data, ensure_ascii=False, separators=(',', ':')))

    def save(self):
        E.indent(self.root, space='  ')
        data = E.tostring(self.root, encoding='utf-8', xml_declaration=True)
        (OUT / self.name).write_bytes(data)
        return dict(file=self.name, width=self.w, height=self.h,
                    text_elements=self.i, sha256=hashlib.sha256(data).hexdigest())


def hwe():
    s = SVG('02-01-hwe-and-wahlund-effect.svg', '相同等位频率，不同杂合度',
            'HWE 描述位点内的随机结合；亚群混合也能制造表观杂合不足')
    s.panel(48, 158, 740, 825, 'A', '基因型重排｜等位总数不变', '两组均为 N = 100；p(A) = 0.6，q(G) = 0.4')
    X, Y = axes(s, 126, 325, 580, 320, [1, 2, 3], [0, 10, 20, 30, 40, 50], 3.5, 55,
                '基因型：1 = AA，2 = AG，3 = GG', '个体数', xmin=.5)
    # Short y ticks keep grid strokes away from the bar-value annotations.
    for element in s.root.findall('line'):
        if element.get('x1') == '126' and element.get('x2') == '706' and element.get('y1') == element.get('y2'):
            if float(element.get('y1')) < 645:
                element.set('x2', '120')
    groups = [[36, 48, 16], [46, 28, 26]]
    for j, (values, col) in enumerate(zip(groups, [C['teal'], C['coral']])):
        s.rect(105+j*285, 250, 24, 15, col, r=3)
        s.text(140+j*285, 265, f'组 {j+1}'+('：HWE 预期' if j == 0 else '：杂合不足'), 19, col)
        for i, val in enumerate(values):
            x = X(i+1)-48+j*51
            s.rect(x, Y(val), 43, Y(0)-Y(val), col, r=4)
            s.text(x+21.5, Y(val)-13, val, 20, col, 'middle', 700)
    s.text(85, 752, '两组均为 120 份 A : 80 份 G；Hᴇ = 0.48', 21, weight=600)
    s.text(85, 801, '组 1   Hᴏ = 0.48     F = 0', 22, C['teal'])
    s.text(85, 850, '组 2   Hᴏ = 0.28     F = 0.4167', 22, C['coral'])
    s.rect(84, 883, 665, 64, '#F7EDE9', r=12)
    s.text(106, 922, 'χ² = 17.36（df = 1）；偏离不能单独归因于近交', 20, C['coral'])
    s.panel(812, 158, 740, 825, 'B', 'Wahlund 效应｜先分层，再解释', '等权混合；两个亚群内部均满足 HWE')
    for x, lab, p in [(849, '亚群 1', .8), (1204, '亚群 2', .2)]:
        s.rect(x, 285, 310, 167, '#EAF2F2', r=12)
        s.text(x+155, 322, lab+'（50%）', 22, C['teal'], 'middle', 700)
        s.text(x+155, 365, f'p(A) = {p:.1f}', 24, anchor='middle')
        s.text(x+155, 412, 'H = 2p(1−p) = 0.32', 21, anchor='middle')
        s.line(x+155, 465, 1182, 518, C['muted'], 1.8, arrow=True)
    s.text(1182, 557, '合并频率 p̄ = 0.5', 24, anchor='middle', weight=700)
    # Bars share one scale; labels sit outside the bars.
    for y, label, val, col in [(625, '混合观测 Hs', .32, C['teal']), (721, '合并预期 HT', .50, C['blue'])]:
        s.text(852, y, label, 20, col)
        s.rect(1035, y-25, val*760, 35, col, r=4)
        s.text(1454, y+1, f'{val:.2f}', 23, col, weight=700)
    s.rect(849, 808, 665, 139, '#F7EDE9', r=12)
    s.text(1182, 852, '表观杂合亏损 = 0.50 − 0.32 = 0.18', 24, C['coral'], 'middle', 700)
    s.text(1182, 895, '0.18 = 2 Var(p)；Var(p) = 0.09', 22, anchor='middle')
    s.text(1182, 929, '分层后的随机交配，并不等于合并后的 HWE', 18, C['muted'], 'middle')
    s.model(dict(groups=groups, allele_A=120, allele_G=80, p_subgroups=[.8,.2], weights=[.5,.5], Hs=.32, Ht=.5))
    s.foot('教学计数；Hᴏ 为观测杂合度，Hᴇ 为 HWE 期望；低频位点应考虑精确检验。HWE 与跨位点 LD 是不同问题。')
    return s.save()


def wf(ne, seed, generations=50, p0=.1, selection=.05):
    rng = random.Random(seed)
    n = 2*ne
    p = p0
    trajectory = [p]
    for _ in range(generations):
        # Diploid fitnesses: 1, 1+s, 1+2s; exact post-selection gamete frequency.
        prob = p*(1+selection+selection*p)/(1+2*selection*p)
        p = sum(rng.random() < prob for _ in range(n))/n
        trajectory.append(p)
    return trajectory


def drift():
    s = SVG('02-01-genetic-drift-ne-trajectories.svg', '有效群体越小，代际抽样噪声越大',
            'Wright–Fisher 二倍体模型；p₀ = 0.1，s = 0.05；相对适合度 1、1+s、1+2s')
    s.panel(48, 158, 740, 825, 'A', '50 代轨迹｜选择与随机漂变', '每种 Nₑ 展示全部 4 次独立重复；非置信区间')
    X,Y = axes(s, 126, 346, 580, 400, [0,10,20,30,40,50], [0,.2,.4,.6,.8,1], 50, 1,
               '世代', '等位基因频率 p')
    trajectories = []
    for ne,col in [(100,C['coral']),(10000,C['teal'])]:
        for seed in [12,37,71,106]:
            tr = wf(ne, seed)
            trajectories.append(dict(ne=ne, seed=seed, p=tr))
            s.poly([(X(t),Y(p)) for t,p in enumerate(tr)],col,2,opacity='.7')
    p = .1; deterministic = [p]
    for _ in range(50):
        p = p*(1+.05+.05*p)/(1+.1*p); deterministic.append(p)
    s.poly([(X(t),Y(p)) for t,p in enumerate(deterministic)],C['ink'],2.5,stroke_dasharray='8 5')
    for x,label,col in [(90,'Nₑ = 100',C['coral']),(329,'Nₑ = 10,000',C['teal'])]:
        s.line(x,278,x+28,278,col,3);s.text(x+39,285,label,20,col)
    s.line(90,844,124,844,C['ink'],2.5,dash='8 5');s.text(138,851,'无抽样时的确定性选择递推',20)
    s.text(85,901,'种子：12、37、71、106；两组均从 p₀ = 0.1 出发',19,C['muted'])
    s.text(85,944,'0 与 1 为吸收边界；未加入突变、迁移与连锁',19,C['muted'])
    s.panel(812,158,740,825,'B','同一起点｜比较单代尺度','固定 p = 0.1；SD(Δp) = √[p(1−p)/(2Nₑ)]')
    X,Y = axes(s,903,346,558,400,[1,2,3],[0,.005,.01,.015,.02,.025],3.5,.025,
               'Nₑ：1 = 100，2 = 1,000，3 = 10,000','单代频率变化量',xmin=.5)
    for i,(ne,col) in enumerate([(100,C['coral']),(1000,C['blue']),(10000,C['teal'])],1):
        sd = math.sqrt(.09/(2*ne))
        s.rect(X(i)-42,Y(sd),84,Y(0)-Y(sd),col,r=5)
        s.text(X(i),Y(sd)-18,f'{sd:.5f}',21,col,'middle',700)
        s.text(863+(i-1)*224,849,f'比值 {(.0045/sd):.2f}',21,col,weight=700)
    s.line(903,Y(.0045),1461,Y(.0045),C['gold'],2,dash='7 5')
    s.text(872,285,'虚线：Δpₛₑₗ ≈ sp(1−p) = 0.0045',21,C['gold'])
    s.text(853,903,'比值 = 选择增量 / 漂变标准差',21)
    s.text(853,944,'这是单代尺度比较，不能保证某条轨迹的命运',19,C['muted'])
    s.model(dict(trajectories=trajectories,deterministic=deterministic,selection=.05,p0=.1))
    s.foot('轨迹采用精确二项抽样；右图按选择前 p 计算漂变 SD、以弱选择近似计算增量。Nₑ 并非普查个体数 N꜀。')
    return s.save()


def diversity():
    s = SVG('02-01-pi-theta-missing-sites.svg','多样性的分母：可比较碱基与有效序列对',
            '4 条单倍型 × 10 bp；不变位点贡献零差异，但仍贡献可比较长度',1240)
    s.panel(48,158,1504,465,'A','从序列到成对差异｜全长 10 bp，S = 3','第 2、5、9 位为多态；其余 7 位全部可观测且不变')
    seqs = []
    for alleles in [('A','A','A'),('A','A','G'),('A','G','G'),('G','G','G')]:
        seq = list('A'*10)
        for i,b in zip([1,4,8],alleles):seq[i]=b
        seqs.append(''.join(seq))
    for j in range(10):
        x=193+j*72;poly=j in (1,4,8)
        s.text(x+25,285,str(j+1),18,C['muted'],'middle')
        for i,seq in enumerate(seqs):
            y=308+i*55;s.rect(x,y,50,42,'#E7F1EF' if poly else '#EFF2F4',r=7)
            s.text(x+25,y+29,seq[j],23,C['teal'] if poly else C['muted'],'middle',600)
    for i in range(4):s.text(101,337+i*55,f'h{i+1}',23,weight=700)
    s.text(94,579,'位点 π：',20)
    for j,v in [(1,'1/2'),(4,'2/3'),(8,'1/2')]:s.text(218+j*72,579,v,21,C['teal'],'middle',700)
    s.text(1020,291,'6 对序列的差异数',22,weight=700)
    for i,t in enumerate(['h1–h2  1     h1–h3  2','h1–h4  3     h2–h3  1','h2–h4  2     h3–h4  1']):s.text(1020,344+i*47,t,21)
    s.text(1020,509,'合计 10 / 6 = 5/3 bp',24,C['teal'],weight=700)
    s.text(1020,557,'πᵢ = 2kᵢ(nᵢ−kᵢ) / [nᵢ(nᵢ−1)]',18)
    s.panel(48,651,740,470,'B','完整观测｜错误分母会虚高','分子相同：平均成对差异总数 = 5/3 bp')
    for y,label,value,col in [(786,'全长 L = 10',1/6,C['teal']),(884,'只除 SNP 数 3',5/9,C['coral'])]:
        s.text(84,y,label,20,col)
        s.rect(285,y-26,value*560,35,col,r=4)
        s.text(648,y,f'{value:.4f}',23,col,weight=700)
    s.text(84,956,'错误结果 / 正确结果 = 10 / 3 ≈ 3.33 倍',22,C['coral'],weight=700)
    s.text(84,1011,'a₁ = 1 + 1/2 + 1/3 = 11/6',21)
    s.text(84,1064,'θW = S/(a₁L) = 9/55 ≈ 0.1636',24,C['teal'],weight=700)
    s.panel(812,651,740,470,'C','缺失观测｜逐位点更新有效配对','仅将第 9 位的 h4 改为缺失；缺失不是参考等位')
    for j,(label,count,col) in enumerate([('完整：A G G G',4,C['blue']),('缺失：A G G —',3,C['gold'])]):
        y=791+j*90;s.text(851,y,label,22,col,weight=600)
        s.text(1170,y,f'n₉ = {count}；配对 {math.comb(count,2)}',22,col)
        s.text(851,y+37,'位点 9：'+('3/6 = 1/2' if count==4 else '2/3（2 对不同 / 3 对有效）'),20)
    s.text(851,984,'All-sites VCF + pixy：累加差异数 / 有效配对数',20,C['teal'],weight=600)
    s.text(851,1030,'本例缺失后：π = 9 / 57 ≈ 0.1579',24,C['teal'],weight=700)
    s.text(851,1074,'配对加权比值，不等同于逐位点 πᵢ 的简单平均',19,C['muted'])
    s.model(dict(sequences=seqs,variant_positions=[2,5,9],missing_haplotype=4,missing_position=9,
                 pi=1/6,theta=9/55,snp_only_pi=5/9,missing_differences=9,missing_pairs=57))
    s.foot('所有计数为手算示例；真实窗口须区分确认不变与未覆盖区域。pixy 的配对加权估计量需逐位点有效观测信息。')
    return s.save()


def tajima(counts,n=40):
    a1=sum(1/i for i in range(1,n));a2=sum(1/i**2 for i in range(1,n))
    b1=(n+1)/(3*(n-1));b2=2*(n*n+n+3)/(9*n*(n-1))
    e1=(b1-1/a1)/a1;e2=(b2-(n+2)/(a1*n)+a2/a1**2)/(a1*a1+a2)
    S=sum(counts);pi=sum(c*2*k*(n-k)/(n*(n-1)) for k,c in enumerate(counts,1))
    return dict(S=S,pi_total=pi,theta_total=S/a1,D=(pi-S/a1)/math.sqrt(e1*S+e2*S*(S-1)))


def filtering():
    s = SVG('02-01-filtering-bias-popgen.svg','同一份数据，按分析目标分流',
            '频率筛选改变位点频谱；多样性估计还需要不变位点与可观测区域',1200)
    s.panel(48,158,835,930,'A','过滤策略｜从联合分型开始','质量控制与缺失掩蔽，两条路线都需要')
    s.rect(87,279,755,76,'#EDF2F5',r=12)
    s.text(464,324,'GVCF 联合分型 → 保留完整观测信息',25,anchor='middle',weight=700)
    s.path('M 464 355 L 464 389 L 254 389 L 254 418',C['muted'],2,marker_end='url(#arrow)')
    s.path('M 464 389 L 651 389 L 651 418',C['muted'],2,marker_end='url(#arrow)')
    for x,title,col in [(87,'GWAS / PCA',C['blue']),(483,'多样性 / 频谱',C['teal'])]:
        s.rect(x,436,359,389,'#EDF2F5' if x==87 else '#EAF3F1',r=14)
        s.text(x+179,480,title,25,col,'middle',700)
    for i,t in enumerate(['仅留多态 SNP','示例：MAF ≥ 0.05','PCA 常做 LD 剪枝','--indep-pairwise','按方法准备关联分析输入']):s.text(108,538+i*55,t,20,C['blue'])
    for i,t in enumerate(['保留不变位点 All-sites VCF','保留真实低频与单例变异','不套用 MAF / LD 剪枝','逐位点掩蔽低质量分型','维护 callable / 缺失信息']):s.text(505,538+i*55,t,19,C['teal'])
    s.line(651,833,651,859,C['muted'],2,arrow=True)
    s.text(101,894,'频率与 LD 筛选须按具体分析设计',20,C['blue'])
    s.text(101,940,'此路线不能直接充当多样性输入',20,C['coral'],weight=600)
    s.text(500,898,'可靠硬分型：pixy 估计 π',21,C['teal'],weight=600)
    s.text(500,942,'θW / SFS：使用相应估计工具',19,C['teal'])
    s.rect(87,980,755,73,'#F5F0E6',r=10)
    s.text(108,1010,'低深度另走似然路线：BAM / CRAM → ANGSD',21,C['gold'],weight=600)
    s.text(108,1039,'从 GL 估计 SFS、π / θW；不要先强行硬分型',18,C['muted'])
    s.panel(907,158,645,930,'B','频谱截断｜稀有位点被移除','合成折叠 SFS；n = 40 条序列，同一长度 L = 1,000 bp')
    before=[80,20,15,12,10,9,8,7,6,6,5,5,4,4,4,3,3,3,2,2]
    after=[0]+before[1:]
    # Miniature plots retain the same axes and bin geometry.
    for y,counts,label,col in [(333,before,'完整 SFS',C['teal']),(629,after,'MAF ≥ 0.05 后（k ≥ 2）',C['coral'])]:
        s.text(956,y-44,label,21,col,weight=700)
        X,Y=axes(s,977,y,522,158,[1,5,10,15,20],[0,40,80],20.7,85,'次要等位计数 k','位点数',xmin=.3)
        for k,c in enumerate(counts,1):
            if c:s.rect(X(k)-8,Y(c),16,Y(0)-Y(c),col,r=2)
            else:s.line(X(k)-7,Y(0)-4,X(k)+7,Y(0)-4,C['coral'],3)
    b,a=tajima(before),tajima(after)
    s.text(949,910,f'S：{b["S"]} → {a["S"]}；θW：{b["theta_total"]/1000:.4f} → {a["theta_total"]/1000:.4f}',21)
    s.text(949,957,f'本例 Tajima’s D：{b["D"]:.2f} → {a["D"]:.2f}',25,C['coral'],weight=700)
    s.text(949,1004,'D 可被推向正值；方向与幅度取决于原始频谱',18,C['muted'])
    s.text(949,1040,'此处仅隔离 MAF 效应；LD 剪枝另会改变位点集合',18,C['muted'])
    s.model(dict(n=40,L=1000,before=before,after=after,before_stats=b,after_stats=a))
    s.foot('合成频谱仅示范筛选偏倚，不作中性检验推断。pixy 不输出 θW；低深度 ANGSD 是替代输入路线，非 All-sites VCF 下游。')
    return s.save()


def main():
    # The chapter modules import the shared SVG style and helpers from this module.
    import plot_popgen_g23
    import plot_popgen_g45
    import plot_popgen_g6

    OUT.mkdir(parents=True, exist_ok=True)
    figures = [plot() for plot in (hwe, drift, diversity, filtering)]
    figures.extend(plot_popgen_g23.main())
    figures.extend(plot_popgen_g45.main())
    figures.extend(plot_popgen_g6.main())
    sources = [
        Path(__file__), ROOT / 'scripts/plot_sequencing_figures.py',
        *(Path(module.__file__) for module in (plot_popgen_g23, plot_popgen_g45, plot_popgen_g6)),
        *ARTICLES, OUT / '配图任务清单-for-Codex.md',
    ]
    payload = dict(
        generator='scripts/plot_popgen_figures.py', font_stack=FONT,
        model='supplied teaching counts and deterministic synthetic simulations',
        source_sha256={str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in sources},
        figures=figures,
    )
    (OUT / 'popgen-figures-manifest.json').write_text(json.dumps(payload, ensure_ascii=False, indent=2) + '\n',
                                                       encoding='utf-8')
    for entry in figures:
        print(f'{entry["file"]}  {entry["width"]}×{entry["height"]}')


if __name__ == '__main__':
    main()
