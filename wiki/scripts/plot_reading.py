#!/usr/bin/env python3
"""用标准库生成 Wiki 的读图练习。运行 python3 scripts/plot_reading.py，可选 --check 只核对输出。
图中的数值为教学数据。每张图的 data-model 属性记录示例输入，文本可搜索，保留标题与无障碍说明。
"""
from pathlib import Path
from argparse import ArgumentParser
import json
import math
import statistics
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parent.parent
INK, BLUE, RED, SOFT = '#203145', '#3F607E', '#9C3844', '#526477'
LIGHT, ROSE, SAND, LINE, BG = '#E4EDF4', '#F7E6E6', '#F1ECE4', '#CBD4DD', '#FEFDFC'
FONT = 'Source Han Sans CN, Noto Sans CJK SC, Noto Sans SC, Microsoft YaHei, sans-serif'
FIGURES = {}
CHECK = False


def figure(function):
    FIGURES[function.__name__] = function
    return function


def num(value):
    return f'{value:.2f}'.rstrip('0').rstrip('.') if isinstance(value, float) else str(value)


class Plot:
    """统一坐标系，标题和图注之外留出 y=130 至 500 的绘图区。"""
    def __init__(self, name, title, description, kind='教学示例', height=600):
        self.name, self.height = name, height
        self.root = ET.Element('svg', {
            'xmlns': 'http://www.w3.org/2000/svg', 'viewBox': f'0 0 1080 {height}',
            'width': '1080', 'height': str(height), 'role': 'img',
            'aria-labelledby': 'title desc', 'data-series': 'reading',
        })
        ET.SubElement(self.root, 'title', id='title').text = title
        ET.SubElement(self.root, 'desc', id='desc').text = description
        self.rect(0, 0, 1080, height, BG)
        self.rect(46, 44, 8, 36, RED, 4)
        self.text(74, 75, title, 34, bold=True)
        self.text(1030, 72, kind, 22, SOFT, 'end')
        self.line(48, 108, 1032, 108, LINE, 2)

    def node(self, tag, **props):
        props = {k.replace('_', '-'): num(v) for k, v in props.items()}
        return ET.SubElement(self.root, tag, id='g' + str(len(self.root)), **props)

    def text(self, x, y, value, size=26, color=INK, align='start', bold=False):
        self.node('text', x=x, y=y, font_family=FONT, text_anchor=align, fill=color,
                  font_size=size, font_weight=700 if bold else 400).text = str(value)

    def mid(self, x, y, value, size=26, color=INK, bold=False):
        self.text(x, y, value, size, color, 'middle', bold)

    def rect(self, x, y, w, h, color=LIGHT, radius=0):
        self.node('rect', x=x, y=y, width=w, height=h, rx=radius, fill=color)

    def point(self, x, y, radius=10, color=BLUE, square=False):
        if square:
            self.rect(x - radius, y - radius, 2 * radius, 2 * radius, color, 2)
        else:
            self.node('circle', cx=x, cy=y, r=radius, fill=color)

    def line(self, a, b, c, d, color=BLUE, width=3, dash=None):
        seg = self.node('line', x1=a, y1=b, x2=c, y2=d, stroke=color, stroke_width=width)
        if dash:
            seg.set('stroke-dasharray', dash)

    def arrow(self, a, b, c, d, color=BLUE, width=4, size=13):
        angle = math.atan2(d-b, c-a)
        dx, dy = math.cos(angle)*size, math.sin(angle)*size
        self.line(a, b, c-dx, d-dy, color, width)
        points = [(c,d), (c-dx*1.3-dy*.7, d-dy*1.3+dx*.7),
                  (c-dx*1.3+dy*.7, d-dy*1.3-dx*.7)]
        self.node('polygon', points=' '.join(num(x)+','+num(y) for x,y in points), fill=color)

    def box(self, x, y, w, h, label, bg=LIGHT, fg=INK, size=26):
        self.rect(x, y, w, h, bg, 12)
        self.mid(x+w/2, y+h/2+.35*size, label, size, fg, True)

    def grid(self, x1, x2, y, ticks, suffix=''):
        for x, value in ticks:
            self.line(x, y, x, y+9, SOFT, 2)
            self.mid(x, y+42, num(value)+suffix, 23, SOFT)
        self.line(x1, y, x2, y, SOFT, 2)

    def save(self, takeaway, **model):
        self.line(48, self.height-87, 1032, self.height-87, LINE, 2)
        self.text(48, self.height-36, takeaway, 25, BLUE, bold=True)
        self.root.set('data-model', json.dumps(model, ensure_ascii=False, separators=(',', ':')))
        ET.indent(self.root, space='  ')
        path, = ROOT.glob(self.name[:2]+'-*/')
        prefix = '' if self.name.startswith('13-') else 'reading-'
        path = path / 'assets' / (prefix + self.name + '.svg')
        data = ET.tostring(self.root, xml_declaration=True, encoding='utf-8') + b'\n'
        if CHECK:
            if not path.exists() or data != path.read_bytes():
                raise ValueError('输出不同，请重建 '+path.name)
            links = [md for md in path.parents[1].rglob('*.md')
                     if 'assets' not in md.parts and ('assets/'+path.name+')') in md.read_text(encoding='utf-8')]
            if not links:
                raise ValueError('图没有正文引用 '+path.name)
        else:
            path.parent.mkdir(parents=True, exist_ok=True)
            if not path.exists() or data != path.read_bytes():
                path.write_bytes(data)
        return path


@figure
def rooster_ssgblup():
    family, genomic = [3, 3], [4, 2]
    s = Plot('13-08-rooster-sex-limited-ssgblup', '亲兄弟为什么可能得到不同的预测？',
             '两兄弟在系谱模型中同为 3。加入基因型后，示例预测分为 4 和 2。这些是育种值示意，不能用来判断准确度。')
    s.mid(270, 164, '系谱与亲属记录', 28, BLUE, True)
    s.mid(795, 164, '再加入各自的基因型', 28, RED, True)
    s.mid(270, 207, '两兄弟的已知亲属完全相同', 23, SOFT)
    s.mid(795, 207, '实际继承的遗传片段可能不同', 23, SOFT)
    for x, title, values, col in [(140, 'PBLUP', family, BLUE), (665, 'ssGBLUP', genomic, RED)]:
        for n, value in enumerate(values):
            y = 281 + 79*n
            s.text(x-25, y+9, '甲乙'[n], 26, INK, 'end', True)
            s.line(x, y, x+64*value, y, col, 6)
            s.point(x+64*value, y, 11, col, bool(n))
            s.text(x+64*value+22, y+10, value, 29, col, bold=True)
        s.grid(x, x+320, 404, [(x+i*64, i) for i in range(6)])
        s.mid(x+150, 488, title+' 预测育种值（枚）', 23, BLUE, True)
    s.line(538, 147, 538, 485, LINE, 2)
    return s.save('两个预测值有了差别。排序是否可靠，还要用之后的记录验证。',
                  pedigree=family, genomic=genomic, unit='eggs', pedagogical=True)


@figure
def rfi_and_ocs():
    observed, expected = [110, 110], [115, 108]
    residual = [a-b for a,b in zip(observed, expected)]
    s = Plot('13-08-rfi-feed-efficiency-and-ocs', '都吃 110 克，为什么剩余采食量不同？',
             '同样实测 110 克每天。甲的预计采食量 115 克，剩余采食量负 5 克。乙预计 108 克，剩余采食量正 2 克。')
    pos = lambda v: 182 + (v-106)*57
    s.text(55, 167, '日采食量（克/天）', 25, SOFT)
    s.point(441, 159, 10, BLUE, True)
    s.text(464, 168, '预计', 25, BLUE)
    s.point(576, 159, 10, RED)
    s.text(599, 168, '实测', 25, RED)
    s.mid(925, 167, '实测 − 预计', 25, SOFT)
    for lo, hi in [(291, 322), (403, 423)]:
        s.line(pos(110), lo, pos(110), hi, '#AD6772', 2, '6 7')
    for i,(obs,exp,rfi) in enumerate(zip(observed,expected,residual)):
        y = 272 + 111*i
        s.text(66, y+9, '甲乙'[i], 29, bold=True)
        s.arrow(pos(exp), y, pos(obs)+(14 if obs<exp else -14), y, SOFT, 4)
        s.point(pos(exp), y, 12, BLUE, True)
        s.point(pos(obs), y, 12, RED)
        s.mid(pos(exp), y-28, exp, 26, BLUE, True)
        s.mid(pos(obs), y-28, obs, 26, RED, True)
        s.mid(925, y+11, f'{rfi:+d}'.replace('-', '−')+' 克/天', 32, INK, True)
    s.grid(pos(106),pos(116),429,[(pos(i), i) for i in range(106,117,2)])
    return s.save('RFI 比较实测与预期。体型、体重变化和产出不同，预期也会不同。',
                  observed=observed, expected=expected, rfi=residual, unit='g/day')


@figure
def cigar():
    s = Plot('00-read-cigar', '一条读段占了多少个参考碱基？',
             '10S85M5I 的读段长度是 100。只有中间 85M 占用参考序列，起点 1000，终点 1084。')
    a, b, c, start = 10, 85, 5, 1000
    x = lambda i: 175 + 8.4*i
    s.text(52, 165, 'CIGAR   10S85M5I', 27, BLUE, bold=True)
    s.text(1030, 165, 'POS   1000', 27, BLUE, 'end', True)
    s.text(50,268,'读段',27,bold=True)
    s.rect(x(0),224,8.4*a,70,ROSE)
    s.rect(x(a),224,8.4*b,70,BLUE)
    s.rect(x(a+b),224,8.4*c,70,RED)
    s.mid(x(5),269,'10S',24,RED,True)
    s.mid(x(a+b/2),269,'85M   占用读段和参考',27,BG,True)
    s.mid(x(a+b+c/2),269,'5I',22,BG,True)
    for i in (a, a+b):
        s.line(x(i), 294, x(i), 405, SOFT, 2, '5 5')
    s.text(50,384,'参考',27,bold=True)
    s.rect(x(a),340,8.4*b,70,LIGHT)
    s.mid(x(a+b/2),385, '85 个碱基', 27, BLUE, True)
    s.mid(x(a),454,'1000',26,INK,True)
    s.mid(x(a+b),454,'1084',26,INK,True)
    s.mid(x(a+b/2),455, '两端都计入', 22, SOFT)
    return s.save('读段长 10 + 85 + 5 = 100。参考终点为 1000 + 85 − 1 = 1084。',
                  cigar=f'{a}S{b}M{c}I', query_length=a+b+c, pos=start, end=start+b-1)


@figure
def runs():
    s = Plot('00-run-or-sample', '三份运行记录对应几份生物样本？',
             '一个项目中有两个独立供体，每个供体一份样本、一份文库。第一份文库有两次运行，第二份有一次。')
    for x,title in [(162,'供体与样本'), (516,'文库（实验）'), (895,'测序运行')]:
        s.mid(x,168,title,27,SOFT,True)
    for i, y in enumerate((270,417)):
        bg,fg = [(LIGHT,BLUE),(ROSE,RED)][i]
        s.box(55,y-34,216,68,'样本 '+'AB'[i],bg,fg)
        s.arrow(281,y,396,y,fg)
        s.box(406,y-34,220,68,'文库 '+'AB'[i],bg,fg)
        for sub in range(2-i):
            v = y if i else y+sub*82-41
            s.arrow(638,y,764,v,fg)
            s.box(774,v-32,234,64,'运行 '+str(1+2*i+sub),bg,fg)
    return s.save('逐条追溯到供体。运行 1 和 2 来自同一份文库，两个供体共计两份独立样本。',
                  donors=['A','B'], runs=['A','A','B'])


@figure
def sample_sd():
    x = [1,2,3,4]
    n = len(x)
    m = statistics.mean(x)
    ss = sum((v-m)**2 for v in x)
    s = Plot('00-standard-deviation', '同一列数，为什么标准差不同？',
             '1、2、3、4 的离均差平方和为 5。除以 4 再开方得 1.1180，除以 3 再开方得 1.2910。')
    s.line(138,224,944,224,LINE,3)
    for i,v in enumerate(x):
        px = 180+240*i
        s.point(px,224,12,BLUE)
        s.mid(px,197,v,30,BLUE,True)
    s.line(540,201,540,251,RED,4)
    s.mid(540,175,'均值 2.5',25,RED,True)
    s.mid(540,298,'离均差平方和   2.25 + 0.25 + 0.25 + 2.25 = 5',27,INK,True)
    for i, (label,denom) in enumerate([('NumPy 默认',n), ('R 的 sd 默认',n-1)]):
        px=275+530*i
        s.mid(px,380,label,26,SOFT)
        s.mid(px,449, f'√(5 / {denom})  ≈  {math.sqrt(ss/denom):.4f}',36,[BLUE, RED][i],True)
    s.line(540,346,540,470,LINE,2)
    return s.save('比较前先核对分母。NumPy 的 std 设 ddof=1，就和 R 的 sd 一样除以 n − 1。',
                  x=x, sum_squared=ss, population_sd=statistics.pstdev(x), sample_sd=statistics.stdev(x))


@figure
def dependency():
    s = Plot('00-task-dependencies', '一个输入变了，哪些结果需要更新？',
             '示例中 A 和 B 各自生成一份统计表。只有 A 的输入发生了变化，重新计算 A 的统计表及依赖它的总表即可。')
    for x,t in [(164,'原始文件'),(516,'各自统计'),(920,'合并结果')]:
        s.mid(x,170,t,26,SOFT,True)
    for i,(label,act) in enumerate([('A','已变'),('B','未变')]):
        y = 258 + 142*i
        bg,fg = [(ROSE,RED),(LIGHT,BLUE)][i]
        s.box(54,y-36,216,72,f'{label}  {act}',bg,fg)
        s.arrow(280,y,390,y,fg)
        s.box(400,y-36,232,72,'表 '+label+'  '+('重算','复用')[i],bg,fg)
        s.arrow(646,y,805,323+12*i,fg)
    s.box(815,293,208,72,'总表  重算',ROSE,RED)
    s.mid(540,484,'假定规则、参数、环境不变，且已有输出完整可用。',23,SOFT)
    return s.save('顺着箭头看依赖。总表同时用到 A 和 B，其中一份更新就会影响总表。',
                  changed=['A'], update=['tableA','all'], reuse=['tableB'])



@figure
def sharing():
    counts = [60, 40]
    d = (counts[0]-counts[1])/sum(counts)
    s = Plot('02-ancestral-sharing', 'ABBA 和 BABA 在数什么？',
             '固定四群体的顺序。ABBA 是第二与第三群体共享 B，BABA 是第一与第三群体共享 B。两类各有 60 和 40 个位点。')
    for j,name in enumerate(['P1','P2','P3','外群']):
        s.mid(272+j*118,177,name,25,SOFT)
    s.mid(887,177,'位点数',25,SOFT)
    for i,pattern in enumerate(['ABBA','BABA']):
        y=241+109*i
        s.text(62,y+11,pattern,29,bold=True)
        for j,base in enumerate(pattern):
            s.box(224+j*118,y-36,96,72,base,BLUE if base=='B' else SAND,BG if base=='B' else SOFT,31)
        s.rect(761,y-12,counts[i]*3.2,24,BLUE,3)
        s.text(779+counts[i]*3.2,y+10,counts[i],27,BLUE,bold=True)
    s.mid(540,465, f'D = ({counts[0]} − {counts[1]}) / ({counts[0]} + {counts[1]}) = {d:.2f}',33,RED,True)
    return s.save('这里用 ABBA 减 BABA。交换 P1 和 P2 会让符号反过来，D 本身不说明方向。',
                  abba=counts[0], baba=counts[1], d=d)


@figure
def calibration():
    observed=[10,25,40]
    predictions=[[v*f for v in observed] for f in (1,.5)]
    s=Plot('03-order-and-calibration','排序相同，概率也一样准吗？',
           '三个等大的组，实际事件比例为 10%、25% 和 40%。模型乙的预测是甲的一半，两者顺序相同。')
    for i,values in enumerate(predictions):
        x=105+520*i
        col=(BLUE,RED)[i]
        s.mid(x+154,164,['甲   预测与观察一致','乙   预测只有观察的一半'][i],26,col,True)
        y=411
        s.line(x,y,x+320,y,SOFT,2)
        s.line(x,y,x,210,SOFT,2)
        s.line(x,y,x+320,211,SOFT,2,'8 6')
        for tick in [0,20,40]:
            s.text(x-14,y-4*tick+8,str(tick),21,SOFT,'end')
            s.mid(x+6.4*tick,y+31,str(tick),21,SOFT)
        s.mid(x+160,487,'平均预测概率（%）',23,SOFT)
        for v,w in zip(values,observed):
            s.point(x+v*6.4,y-w*4,11,col,bool(i))
    return s.save('纵轴为实际发生比例（%）。虚线表示预测与观察一致，点在上方代表低估。',
                  group_size=100, observed_pct=observed, predicted_pct=predictions)


@figure
def isoforms():
    counts=[[800,200],[200,800]]
    s=Plot('04-transcript-proportions','基因总量相同，转录本比例却翻转了',
           '同一个基因有 A、B 两种转录本。两组总量都为 1000，A 的占比从 80% 变成 20%，B 相反。')
    s.text(150,169,'转录本 A 和 B 在各组所占的比例',25,SOFT)
    s.mid(961,169,'总量',25,SOFT)
    for i,values in enumerate(counts):
        total=sum(values)
        x,y=149,213+140*i
        s.text(48,y+53,('对照','处理')[i],27,bold=True)
        for j,v in enumerate(values):
            w=710*v/total
            s.rect(x,y,w,86,[BLUE,RED][j])
            s.mid(x+w/2,y+53,'AB'[j]+f'  {v/total:.0%}',26,BG,True)
            s.mid(x+w/2,y+122,v,24,[BLUE,RED][j])
            x+=w
        s.mid(961,y+53,f'{total:,}',29,INK,True)
    return s.save('A 的占比下降了 60 个百分点。只有汇总数，无法判断这个差别是否显著。',
                  counts=counts, change_pp=100*(counts[1][0]/sum(counts[1])-counts[0][0]/sum(counts[0])))


@figure
def reaction():
    values=[[[6,8],[3,5]], [[7,4],[3,8]]]
    s=Plot('05-reaction-norm','换一个环境，谁的表现更好？',
           '两个基因型在两种环境中的示例均值。左图两条线平行，右图两条线交叉，环境改变后名次互换。')
    for i,panel in enumerate(values):
        x=150+i*525
        s.mid(x+127,171,('两条线平行，次序不变','两条线交叉，次序互换')[i],26,INK,True)
        for j,pair in enumerate(panel):
            col=(BLUE,RED)[j]
            a,b=(465-28*v for v in pair)
            s.line(x,a,x+257,b,col,5,'12 7' if j else None)
            s.text(x-25,a+10,'甲乙'[j]+' '+str(pair[0]),26,col,'end',True)
            s.text(x+282,b+10,'甲乙'[j]+' '+str(pair[1]),26,col,bold=True)
            for xx,yy in [(x,a),(x+257,b)]:s.point(xx,yy,11,col,j)
        s.mid(x,463,'环境 1',24,SOFT)
        s.mid(x+257,463,'环境 2',24,SOFT)
    s.line(543,143,543,480,LINE,2)
    return s.save('纵向位置表示同一性状的均值（示例单位）。斜率不同就有交互，不一定要交叉。',
                  parallel=values[0], crossover=values[1])


@figure
def agreement():
    s=Plot('08-agreement-evidence','两次预测相近，能说明什么？',
           '示例中两个模型的预测相近，但没有独立观测。预测一致只能说明两个预测相近。')
    s.text(59,169,'同一对象',25,SOFT)
    s.text(1020,169,'示例量表（任意单位）',24,SOFT,'end')
    pos=lambda x: 306+67*x
    estimates=[6,6.5]
    for i,score in enumerate(estimates):
        y=237+78*i
        s.text(67,y+9,['预测甲','预测乙'][i],27,BLUE,bold=True)
        s.line(pos(0),y,pos(score)-13,y,LINE,2)
        s.line(pos(score)+80,y,pos(10),y,LINE,2)
        s.point(pos(score),y,12,BLUE,bool(i))
        s.text(pos(score)+25,y+10,score,28,BLUE,bold=True)
    s.text(67,404,'独立观测',27,RED,bold=True)
    s.line(pos(0),395,513,395,LINE,2,'9 6')
    s.line(762,395,pos(10),395,LINE,2,'9 6')
    s.rect(516,368,243,50,BG)
    s.mid(638,404,'暂无观测结果',26,RED,True)
    s.grid(pos(0),pos(10),439,[(pos(i),i) for i in range(0,11,2)])
    return s.save('两次预测相差 0.5。缺少独立观测，就不知道它们各自与真实值相差多少。',
                  predicted=estimates, observation=None)


@figure
def proportion():
    s=Plot('09-relative-total','占比下降，数量也下降了吗？',
           '两份汇总记录中甲类都有 20 条。总记录从 50 变成 100，甲类所占比例从 40% 变成 20%。')
    groups=[[20,30],[20,80]]
    s.text(181,169,'每个长度单位表示相同的记录数',24,SOFT)
    s.mid(946,169,'甲的占比',25,SOFT)
    for i,(a,b) in enumerate(groups):
        y=216+121*i
        s.text(44,y+49,'记录 '+str(i+1),26,INK,bold=True)
        s.rect(180,y,6.3*a,78,BLUE)
        s.rect(180+6.3*a,y,6.3*b,78,SAND)
        s.mid(180+3.15*a,y+48,'甲 '+str(a),25,BG,True)
        s.mid(180+6.3*a+3.15*b,y+48,'其他 '+str(b),25,INK,True)
        s.mid(946,y+48,f'{a/(a+b):.0%}',32,RED,True)
    s.grid(180,810,442,[(180+i*6.3,i) for i in range(0,101,20)])
    return s.save('甲的记录数没有变，变化的是分母。记录占比也不能直接当成环境中的绝对丰度。',
                  categories=groups, unit='records')


@figure
def low_rank():
    d,k,r=2560,2560,8
    base=d*k
    extra=(d+k)*r
    s=Plot('11-parameter-count','LoRA 省下的是哪部分参数？',
           '一个 2560 乘 2560 的矩阵有 6553600 个数。秩为 8 的两个适配矩阵共 40960 个参数，原权重仍存在。')
    s.mid(228,169,'原权重 W₀',27,BLUE,True)
    s.mid(773,169,'只训练两个窄矩阵',27,RED,True)
    s.rect(114,201,228,201,LIGHT,8)
    s.mid(228,315,'2560 × 2560',26,BLUE,True)
    s.mid(438,318,'+',41,SOFT)
    s.rect(566,200,37,202,RED,3)
    s.rect(708,282,274,37,RED,3)
    s.mid(655,313,'×',36,SOFT)
    s.mid(521,313,'B',25,RED,True)
    s.mid(845,248,'A    8 × 2560',25,RED,True)
    s.text(629,392,'2560 × 8',24,RED,bold=True)
    s.mid(228,464,f'冻结 {base:,} 个',27,BLUE,True)
    s.mid(767,464,f'新增 2 × 2560 × 8 = {extra:,} 个',27,RED,True)
    return s.save('一个投影层的可训练参数量为原矩阵的 1/160。图形仅示意形状，不按比例绘制。',
                  d=d,k=k,r=r,frozen=base,trainable=extra)


@figure
def copies():
    s=Plot('12-copy-separation','组装里看见两条，原来就只有两条吗？',
           '四条不同染色体拷贝在一段相似区域被成对合并，示意拷贝数与组装表示数量的区别。','概念示意')
    s.mid(241,169,'该区段实际有四份',27,INK,True)
    s.mid(838,169,'一种可能的塌陷结果',27,INK,True)
    for j in range(4):
        y=227+74*j
        c=BLUE if j<2 else RED
        s.text(58,y+9,'拷贝 '+str(j+1),24,SOFT)
        s.rect(160,y-15,285,30,c,6)
        pos=210+52*j
        s.rect(pos,y-15,9,30,BG)
        s.line(458,y,598,264+(j//2)*148,c,3)
    for j,c in enumerate([BLUE,RED]):
        y=264+148*j
        s.arrow(598,y,669,y,c)
        s.rect(682,y-15,323,30,c,6)
        s.mid(843,y+58,['表示 1','表示 2'][j],24,c,True)
    return s.save('相似拷贝可能在组装结果中合并。序列很长或很连续，并不保证拷贝已经分开。',
                  original_count=4,represented_count=2)


@figure
def emissions():
    rows=[[.95,.90,.02,.05],[.85,.02,.80,.03]]
    bits=[1,0,1,0]
    likelihoods=[math.prod(v if on else (1-v) for v,on in zip(row,bits)) for row in rows]
    s=Plot('14-state-likelihood','同一组信号，在哪种状态下更常见？',
           '观测为 1、0、1、0。对状态 A 和 B 分别计算四个因子的乘积。B 的发射概率更高。')
    s.text(56,178,'观测',24,SOFT)
    for j,(name,value) in enumerate(zip(['H3K4me3', 'H3K27ac','H3K27me3','H3K36me3'],bits)):
        x=236+159*j
        s.mid(x,160,name,21,SOFT)
        s.box(x-54,177,108,55,value,LIGHT if value else SAND,INK,27)
    s.mid(932,192,'乘积',25,SOFT,True)
    for i,(row,probability) in enumerate(zip(rows,likelihoods)):
        y=310+82*i
        s.text(53,y+9,('状态 A','状态 B')[i],25,INK,bold=True)
        for j,(v,bit) in enumerate(zip(row,bits)):
            x=236+j*159
            s.mid(x,y+10,f'{v if bit else 1-v:.2f}',29,BLUE if bit else RED,True)
            if j<3:s.mid(x+80,y+9,'×',24,SOFT)
        s.mid(808,y+9,'=',24,SOFT)
        s.mid(932,y+10,f'{probability:.6f}',27,INK,True)
    s.mid(540,474,'观测为 1 时取 p，观测为 0 时取 1 − p。',25,SOFT)
    return s.save('每行算的是给定状态下看到这组信号的概率。判断状态还要考虑相邻窗口。',
                  p=rows,observed=bits,likelihood=likelihoods)


@figure
def lipid():
    forms=['PC 34:1','PC 16:0_18:1','PC 16:0/18:1','PC 16:0/18:1(9Z)']
    s=Plot('15-lipid-names','一个脂质名称能读出多少信息？',
           '从总碳数与不饱和度，到链组成、位置及双键细节。下划线表示两条链的顺序还没有确定。','命名示例')
    explanations=['以二酰基为例，共 34 个碳、1 个双键','两条链组成已知，位置仍未确定',
                  '已能区分两条链在骨架上的位置','还知道双键在第 9 位，构型为 Z']
    for i,(name,note) in enumerate(zip(forms,explanations)):
        y=151+i*88
        s.box(50,y,371,68,name,ROSE if i in (1,2) else LIGHT,RED if i in (1,2) else BLUE,29)
        s.text(466,y+44,note,25,INK)
    return s.save('下划线与斜杠表达的证据层级不同。只写能够得到证据支持的结构细节。',
                  notations=forms)


@figure
def sample_bias():
    s=Plot('16-observed-share','样本来自哪里，会改变汇总比例',
           '仅用抽象的甲乙两类记录说明抽样构成。两地的组内比例始终是 10% 和 40%，改变两地抽样数后总体比例从 16% 变成 34%。')
    counts=[[80,20],[20,80]]
    fractions=[.1,.4]
    total=[sum(n*f for n,f in zip(row,fractions))/sum(row) for row in counts]
    s.mid(378,165,'甲地记录中 10% 符合条件',24,BLUE,True)
    s.mid(825,165,'乙地记录中 40% 符合条件',24,RED,True)
    for i,(row,prop) in enumerate(zip(counts,total)):
        y=204+145*i
        s.text(50,y+48,'第'+('一','二')[i]+'次',26,bold=True)
        x=180
        for j,value in enumerate(row):
            w=value*6.3
            s.rect(x,y,w,78,(BLUE,RED)[j])
            s.mid(x+w/2,y+49,('甲','乙')[j]+' '+str(value),25,BG,True)
            x+=w
        s.mid(940,y+49,f'{prop:.0%}',33,INK,True)
        text=' + '.join(str(round(c*f)) for c,f in zip(row,fractions))
        s.text(178,y+115,'符合条件的记录共 '+text+f' = {round(prop*100)} 条（共 100 条）',23,SOFT)
    return s.save('两地各自的比例都没变。样本汇总比例会受采样构成影响，不能直接外推到总体。',
                  region_fraction=fractions,counts=counts,observed=total)


@figure
def index_depth():
    counts=[(64000,4000000),(192000,12000000)]
    rates=[g/n for g,n in counts]
    s=Plot('17-weighted-ratio','读数变为三倍，比例变了吗？',
           '样本一为 64000 除以 4000000，样本二为 192000 除以 12000000，两个比值都是百分之 1.60。')
    for x,head in [(344,'G 读数'), (675,'A 与 G 总读数'), (956,'比例')]:
        s.mid(x,169,head,24,SOFT,True)
    for i,(g,n) in enumerate(counts):
        y=259+129*i
        s.text(52,y+9,'样本 '+str(i+1),26,bold=True)
        s.mid(344,y+10,f'{g:,}',29,BLUE,True)
        s.mid(495,y+10,'÷',28,SOFT)
        s.mid(675,y+10,f'{n:,}',29,BLUE,True)
        s.mid(840,y+10,'=',26,SOFT)
        s.mid(956,y+10,f'{g/n:.2%}',29,RED,True)
    for x in (344,675):
        s.arrow(x-34,289,x-34,352,SOFT,3,10)
        s.text(x-16,331,'× 3',24,SOFT)
    s.mid(540,475,'在这里，两次计算的分子和分母同比例增长。',24,SOFT)
    return s.save('相同的加权比例可以对应不同的读数。换了覆盖区域或样本组成，仍要重新判断。',
                  counts=counts,ratio=rates)


@figure
def mixture():
    s=Plot('19-mixture-evidence','总信号相同，细胞组成能否确定？',
           '教学示例中，4 个细胞各贡献 2 个单位，与 2 个细胞各贡献 4 个单位的总和都为 8 个单位。只观察一个总数无法区分两种情形。')
    values=[(4,2),(2,4)]
    s.text(55,168,'每个圆圈代表一个贡献信号的细胞，数字是它的贡献。',24,SOFT)
    for i,(n,value) in enumerate(values):
        y=267+141*i
        s.text(58,y+9,'情况 '+'AB'[i],27,bold=True)
        for j in range(n):
            x=245+j*105
            s.rect(x-37,y-37,74,74,[BLUE,RED][i],37)
            s.mid(x,y+10,value,28,BG,True)
        s.text(702,y+10,f'{n} × {value} = {n*value} 个单位',28,INK,bold=True)
    return s.save('同一总量可能来自更多细胞，也可能来自更强的单细胞信号。单个总数不足以区分。',
                  pairs=values, total=8)


@figure
def expression():
    s=Plot('21-block-pattern','一个异常点和一段共同变化有何不同？',
           '十二个相邻基因的示意值。上排只有一个较高，下排有一段连续偏高。表达模式本身不能确定 DNA 拷贝数。')
    values=[[0,0,0,0,0,2,0,0,0,0,0,0],[0,0,0,1,1,1,1,1,1,0,0,0]]
    s.mid(583,162,'沿染色体排列的相邻基因',25,SOFT)
    for j in range(12):s.mid(211+j*68,215,j+1,22,SOFT)
    for i,row in enumerate(values):
        y=244+i*133
        s.text(47,y+45,['单个偏高','连续偏高'][i],25,INK,bold=True)
        for j,value in enumerate(row):
            s.box(180+j*68,y,62,70,['0','+1','+2'][value],[SAND,LIGHT,BLUE][value],
                  [SOFT,BLUE,BG][value],24)
    s.mid(570,488,'数字表示相对参照的表达偏移，单位为示意值。',22,SOFT)
    return s.save('相邻基因一起改变是一条线索。RNA 表达变化本身无法确证 DNA 拷贝数改变。',
                  relative_expression=values)


@figure
def evidence():
    s=Plot('21-result-interpretation','读到一条融合报告，先分清三个问题',
           '依次区分样本中观测到的 RNA 信号、对分子产物的推断和需要独立临床证据的解释。','证据解读')
    rows=[('检测到什么','样本中有支持连接的 RNA 读段','先看报告记录的证据和不确定性。'),
          ('可能产生什么','是否形成稳定转录本或蛋白','从 RNA 信号不能直接推断蛋白功能。'),
          ('能说明什么','该情境下有无相应临床证据','还要核对疾病背景、检测范围和证据级别。')]
    for i,(a,b,c) in enumerate(rows):
        y=139+125*i
        s.box(52,y+7,212,79,a,[LIGHT,LIGHT,ROSE][i],[BLUE,BLUE,RED][i],26)
        s.text(313,y+33,b,27,INK,bold=True)
        s.text(313,y+79,c,24,SOFT)
    return s.save('检出、功能和临床解释需要各自的证据。不能从候选融合直接推出用药结论。',
                  layers=['observation','interpretation','clinical evidence'])


@figure
def start_example():
    groups=[[8,10,12],[10,15,20]]
    means=[statistics.mean(x) for x in groups]
    s=Plot('00-intro-six-samples','两个平均数背后，是哪六个样本？',
           '示例中甲组的三个值是 8、10、12，乙组是 10、15、20，组均值分别为 10 和 15。')
    pos=lambda v: 170+(v-5)*48
    s.text(48,165,'每个点代表一个独立样本，短竖线标出组均值。',25,SOFT)
    for j,(values,avg) in enumerate(zip(groups,means)):
        y=254+121*j
        col=[BLUE,RED][j]
        s.text(52,y+9,'甲乙'[j]+'组',26,col,bold=True)
        s.line(pos(5),y,pos(21),y,LINE,2)
        s.line(pos(avg),y-22,pos(avg),y+22,col,3)
        for v in values:
            s.point(pos(v),y,11,col,j)
            s.mid(pos(v),y-33,v,24,col,True)
    s.grid(pos(5),pos(21),436,[(pos(i),i) for i in [5,10,15,20]])
    s.text(1019,476,'单位',21,SOFT,'end')
    return s.save('乙组平均高 5 个单位，但乙组最低的一个样本仍低于甲组最高的那个样本。',
                  groups=groups,means=means)


@figure
def macro_micro_recomb():
    distance_kb, rates = 50, [2, 10]
    genetic = [distance_kb * r / 1000 for r in rates]
    s = Plot('13-01-chicken-macro-micro-recombination', '相隔同样的 50 kb，遗传距离会一样吗？',
             '同样长的两个区间，各取重组率 2 和 10 cM/Mb。对应遗传距离分别是 0.1 和 0.5 cM。')
    s.text(50, 161, '假设局部重组率', 24, SOFT)
    s.mid(435, 161, '物理距离（kb）', 24, SOFT)
    s.mid(850, 161, '遗传距离（cM）', 24, SOFT)
    for i, (r,d) in enumerate(zip(rates,genetic)):
        y = 244+113*i
        co = [BLUE, RED][i]
        s.text(51, y+10, f'{r} cM/Mb', 29, co, bold=True)
        s.line(295,y,575,y,co,8)
        for x in [295,575]:
            s.point(x,y,10,co,bool(i))
        s.line(685,y,685+504*d,y,co,8)
        s.point(685+504*d,y,10,co,bool(i))
        s.text(705+504*d,y+9,num(d),26,co,bold=True)
    s.grid(295,575,411,[(295+i*56,i*10) for i in range(6)])
    s.grid(685,937,411,[(685+i*50.4,i/10) for i in range(6)])
    return s.save('50 kb 是 0.05 Mb。乘以局部重组率，得到 0.1 cM 和 0.5 cM。',
                  kb=distance_kb, cm_per_mb=rates, cm=genetic)


@figure
def grcg7w_ggswu1():
    s = Plot('13-01-grcg7w-and-ggswu1-t2t-dots', '参考名称、序列版本与组装范围',
             '两套 GRCg7 参考的单倍型来源不同。GRCg7w 修订版列有 W 染色体。GGswu1 的十条点染色体中有六条为新组装。',
             '参考记录')
    s.text(53, 161, 'GRCg7b', 29, BLUE, bold=True)
    s.text(53, 202, '肉鸡母本单倍型', 24, SOFT)
    s.box(385,136,345,76,'GCA_016699485.1',LIGHT,BLUE,26)
    s.text(765,181,'组装登录号',24,SOFT)
    s.line(48,239,1032,239,LINE,2)
    s.text(53, 293, 'GRCg7w', 29, BLUE, bold=True)
    s.text(53, 334, '白来航父本单倍型', 24, SOFT)
    s.box(385,268,345,76,'GCF_016700215.2',LIGHT,BLUE,26)
    s.text(765,295,'修订版含 chrW',25,RED,bold=True)
    s.text(765,334,'NC_059535.1',24,SOFT)
    s.line(48,372,1032,372,LINE,2)
    s.text(53,428,'GGswu1',29,BLUE,bold=True)
    s.text(53,469,'10 条点染色体',24,SOFT)
    for i in range(10):
        s.rect(394+33*i,402,18,72,RED if i>=4 else BLUE,9)
    s.text(765,428,'其中 6 条新组装',25,RED,bold=True)
    s.text(765,469,'Huang 等，2023',23,SOFT)
    return s.save('单倍型的来源与最终收录的染色体要分开查。跨版本比较还需核对坐标。',
                  b='GCA_016699485.1', w='GCF_016700215.2', chrW='NC_059535.1',
                  dots=10, newly_assembled=6)


@figure
def zw_incomplete_dosage():
    male, female = [20, 20, 20], [10, 16, 20]
    s = Plot('13-02-avian-zw-incomplete-dosage','两份 Z 和一份 Z，表达量差多少？',
             '固定雄性为 20，假设雌性分别为 10、16、20。雄雌表达比分别为 2、1.25 和 1。')
    s.rect(54,145,24,20,BLUE,4)
    s.text(92,165,'公鸡 ZZ',25,BLUE, bold=True)
    s.rect(260,145,24,20,RED,4)
    s.text(298,165,'母鸡 ZW',25,RED,bold=True)
    s.text(524,165,'相对表达量',24,SOFT)
    s.mid(927,165,'雄 / 雌',24,SOFT)
    for i,(a,b) in enumerate(zip(male,female)):
        y=227+i*103
        s.text(52,y+18,['未补偿','部分补偿','完全补偿'][i],26,bold=True)
        for j, (v,c) in enumerate([(a,BLUE),(b,RED)]):
            s.rect(245,y-18+32*j,v*23,24,c,4)
            s.text(262+v*23,y+2+32*j,v,23,c,bold=True)
        s.mid(927,y+22,num(a/b),32,INK,True)
    return s.save('这里只改变雌性的示例数值。真实的补偿也可能来自雄性表达调节。',
                  male=male,female=female,ratios=[a/b for a,b in zip(male,female)])


@figure
def chrz_haploid_vcf():
    values = [(100,100,0),(100,50,50),(100,52,None)]
    s = Plot('13-02-chrz-haploid-vcf-and-sex-de','W 没有记录，和记录为零一样吗？',
             '三行列出单位长度的读段记录数。末行缺少 W 序列的统计量，不能写成观测零条。')
    xs = [158,374,532,683,900]
    for x,v in zip(xs,['样本','常染色体','Z','W','Z / 常染色体']):
        s.mid(x,169,v,24,SOFT)
    for i,(a,z,w) in enumerate(values):
        y=195+98*i
        s.rect(46,y,986,80,LIGHT if i!=2 else ROSE,14)
        for j,v in enumerate([['公鸡示意','母鸡示意','待核对'][i],a,z,w if w is not None else 'NA',f'{z/a:.2f}']):
            s.mid(xs[j],y+50,v,27,RED if (i==2 and j==3) else INK,j==4 or j==0 or (j==3 and i==2))
    return s.save('单位为条 / Mb。最后一行没有 W 的统计量，单凭 Z 的比值不宜改动登记。',
                  columns=['auto','Z','W'],density=values,ratios=[z/a for a,z,w in values])


@figure
def layer_chips_imputation():
    common, rare = 98, 2
    s = Plot('13-03-layer-snp-chips-imputation-ne', '98% 一致，携带者却一个也没猜对',
             '100 个实际基因型中，98 个 AA，2 个 Aa。若全部预测为 AA，两个 Aa 都会漏掉。')
    s.text(55,161,'真实基因型',25,SOFT)
    for i in range(common+rare):
        x,y=71+(i%10)*36,203+(i//10)*30
        s.point(x,y,10,BLUE if i<common else RED, i>=common)
    s.point(512,161,10,BLUE)
    s.text(538,170,'AA  98 个',25,BLUE,bold=True)
    s.point(760,161,10,RED,True)
    s.text(786,170,'Aa  2 个',25,RED,bold=True)
    s.text(499,243,'假如全部猜作 AA',28,bold=True)
    for y,v,n,co in [(326,'总体一致率','98 / 100',BLUE),(412,'携带者识别率','0 / 2',RED)]:
        s.text(500,y,v,25,SOFT)
        s.text(1000,y,n,35,co,'end',True)
    return s.save('当少数类别很少时，总体一致率很容易掩盖这部分预测错误。',
                  counts=[common,rare], correct=[common,0], predicted='AA')


@figure
def legendre_rrm_100w():
    groups = [[120,136,130,114],[110,132,130,128]]
    assert [sum(g) for g in groups] == [500,500]
    s=Plot('13-04-100week-legendre-rrm-curve','同样产 500 枚蛋，后期表现一样吗？',
           '四个连续的二十周时段。甲从第二段 136 枚降至 114 枚，乙从 132 枚降至 128 枚。两只鸡累计都为 500 枚。')
    x=lambda i: 190+i*242
    y=lambda n: 425-(n-105)*7.45
    s.text(50,146,'枚 / 20 周',23,SOFT)
    s.point(500,139,9,BLUE)
    s.text(522,147,'甲   合计 500',23,BLUE,bold=True)
    s.point(782,139,9,RED,True)
    s.text(804,147,'乙   合计 500',23,RED,bold=True)
    for n in range(110,141,10):
        s.text(115,y(n)+8,n,22,SOFT,'end')
        if n in (110,140):
            gap_x=x(3) if n==110 else x(1)
            s.line(132,y(n),gap_x-30,y(n),LINE,2)
            s.line(gap_x+30,y(n),971,y(n),LINE,2)
        else:
            s.line(132,y(n),971,y(n),LINE,2)
    for i in range(4):
        s.mid(x(i),477,'第 '+'一二三四'[i]+' 段',24)
    for j,g in enumerate(groups):
        for i,n in enumerate(g[1:],1):
            s.line(x(i-1),y(g[i-1]),x(i),y(n),[BLUE,RED][j],5,'12 9' if j else None)
    for i in range(4):
        v,w=groups[0][i],groups[1][i]
        if v==w:
            s.point(x(i),y(v),14,RED,True)
            s.point(x(i),y(v),9,BLUE)
            s.mid(x(i),y(v)-25,v,24,INK,True)
        else:
            for j,n in enumerate([v,w]):
                s.point(x(i),y(n),9,[BLUE,RED][j],bool(j))
                s.mid(x(i),y(n)+(-20 if n==max(v,w) else 36),n,24,[BLUE,RED][j],True)
    return s.save('比较第二段和第四段，甲少了 22 枚，乙少了 4 枚。两条线在第三段相交。',
                  counts=groups, weeks_per_interval=20,totals=[sum(g) for g in groups])


@figure
def egg_quality_keel_bone():
    height=[8,6]
    weight=60
    hu=[round(100*math.log10(h-1.7*weight**.37+7.57),1) for h in height]
    s=Plot('13-06-egg-quality-and-keel-bone-tradeoff','同样重的鸡蛋，哈氏单位为什么不同？',
           '两枚蛋各重 60 克，浓蛋白高度 8 毫米和 6 毫米，哈氏单位分别约 89.4 和 76.6。')
    s.mid(285,168,'浓蛋白高度（mm）',25,SOFT)
    s.mid(768,168,'同一公式计算的 HU',25,SOFT)
    for i,(h,v,col) in enumerate(zip(height,hu,[BLUE,RED])):
        y=245+120*i
        s.text(54,y+9,'甲乙'[i],27,col,bold=True)
        s.rect(123,y-19,h*43,38,col,6)
        s.text(142+h*43,y+10,h,28,col,bold=True)
        s.text(587,y+9,'蛋重 60 g',25,SOFT)
        s.arrow(727,y,800,y,SOFT)
        s.mid(912,y+13,num(v),38,col,True)
    s.grid(123,467,428,[(123+43*i,i) for i in range(0,9,2)])
    return s.save('蛋重相同，浓蛋白高度相差 2 mm，哈氏单位相差约 12.8。',
                  weight_g=weight,height_mm=height,hu=hu)


@figure
def four_way_cross_rpc():
    s=Plot('13-07-layer-four-way-cross-and-rpc','四个品系怎样组成一个商品代？',
           'A 和 B 形成 AB，C 和 D 形成 CD，AB 与 CD 再组合产生商品代。纯杂遗传相关描述遗传效应的一致性。',
           '系谱示意')
    for x,label in zip([153,401,679,927],'ABCD'):
        s.box(x-75,147,150,67,label,SAND,INK,29)
        s.arrow(x,221,277 if x<540 else 803,281,SOFT,3)
    for x,label in [(277,'AB'),(803,'CD')]:
        s.box(x-130,287,260,66,'父母代  '+label,LIGHT,BLUE,27)
        s.arrow(x,360,540,410,BLUE,3)
    s.box(343,419,394,66,'商品代  (AB) × (CD)',ROSE,RED,27)
    return s.save('比较纯系与杂交后代的遗传表现，还要明确用的是哪一性状、哪个环境。',
                  lines=list('ABCD'),parents=['AB','CD'],stage='crossbred')


@figure
def chickengtex_and_hepatic_skew():
    base,target = 1_000_000,2_000
    totals=[base,base/.6]
    tpm=[round(target/v*1e6) for v in totals]
    s=Plot('13-09-chickengtex-and-hepatic-vtg-skew','目标基因不变，TPM 为什么下降？',
           '原有成分的校正总量是一百万。新增成分占新总量的百分之四十后，目标基因仍为两千个校正单位，TPM 却由 2000 变为 1200。')
    s.rect(57,150,25,21,BLUE,5)
    s.text(96,171,'原有成分',24,BLUE,bold=True)
    s.rect(252,150,25,21,RED,5)
    s.text(291,171,'新增成分',24,RED,bold=True)
    s.text(540,170,'长度校正单位',23,SOFT)
    s.mid(920,171,'目标基因 TPM',23,SOFT)
    for i,num_tpm in enumerate(tpm):
        y=238+i*146
        s.text(56,y+8,'甲乙'[i],28,INK,bold=True)
        s.rect(115,y-28,372,56,BLUE,6)
        s.mid(301,y+9,'100 万',27,BG,True)
        if i:
            s.rect(487,y-28,248,56,RED,6)
            s.mid(611,y+9,'约 66.7 万',25,BG,True)
        s.mid(920,y+13,f'{num_tpm:,}',37,RED if i else BLUE,True)
        s.text(115,y+71,['2,000 ÷ 100 万 × 100 万','2,000 ÷ 约 166.7 万 × 100 万'][i],24,SOFT)
    return s.save('蓝色部分始终包含目标基因的 2,000 个单位，改变的是总量。',
                  original_total=base,target=target,totals=totals,tpm=tpm)


@figure
def nucleated_rbc_scrna():
    s=Plot('13-09-avian-nucleated-rbc-scrna-trap','相同的总信号，可以来自不同分布',
           '两组各十个细胞，每组计数总和都是二十。一组集中在两个细胞，第二组分布于多个细胞。')
    counts = [[0,1,9,8,0,0,1,0,0,1],[1,2,1,2,2,3,1,3,2,3]]
    for j,group in enumerate(counts):
        x0=51+516*j
        s.mid(x0+222,165,['少数细胞集中出现','多个细胞分散出现'][j],26,INK,True)
        for i,n in enumerate(group):
            x,y=x0+i%5*91,207+(i//5)*94
            s.rect(x,y,81,81,[SAND,LIGHT,BLUE,RED][0 if n==0 else 1 if n==1 else 2 if n<6 else 3],10)
            s.mid(x+40.5,y+51,n,28,BG if n>1 else INK,True)
        s.mid(x0+222,454,'总计 '+str(sum(group))+' 条',27,BLUE,True)
    s.line(540,145,540,469,LINE,2)
    return s.save('每格是一份细胞记录。只看总数，无法区分真实的细胞成分与环境 RNA。',
                  counts=counts,totals=[sum(g) for g in counts])


@figure
def recessive_lethal_depletion():
    total,carriers = 2000,320
    q=carriers/(2*total)
    expected=total*q*q
    s=Plot('13-12-recessive-lethal-homozygote-depletion','同一群鸡，为什么有 16% 和 8% 两个比例？',
           '2000 只鸡中 320 只各带一份目标单倍型，占 16%。按 4000 份拷贝算，占 8%。简化模型期望 12.8 只目标纯合子，观察到零只。')
    for j,(title,description,count,ratio) in enumerate([
        ('按个体数','每只鸡算一次','320 / 2,000','16%'),
        ('按拷贝数','每只鸡有两份','320 / 4,000','8%')]):
        x=280+j*515
        co=BLUE if not j else RED
        s.mid(x,165,title,26,co,True)
        s.mid(x,207,description,23,SOFT)
        s.mid(x,269,count+' = '+ratio,33,co,True)
        s.rect(x-200,300,400,22,SAND,6)
        s.rect(x-200,300,64//(1+j),22,co,6)
    s.line(540,145,540,336,LINE,2)
    s.box(50,378,587,87,'期望    2,000 × 0.08² = 12.8 只',LIGHT,BLUE,27)
    s.box(667,378,363,87,'实际观察    0 只',ROSE,RED,27)
    return s.save('零个纯合子值得复核。期望依赖模型，差异本身不能确定原因。',
                  birds=total,het=carriers,hom=0,q=q,expected=expected)


@figure
def ige_feather_pecking():
    group=6
    s=Plot('13-13-laying-hen-ige-feather-pecking','一条观测记录与一只鸡的群体影响',
           '左侧其他五只鸡的影响汇集到甲，右侧甲的影响分散到其余五只，箭头表示模型中的影响方向。',
           '模型示意')
    for j,x in enumerate([277,803]):
        s.mid(x,164,['谁影响甲的表现？','甲影响了谁？'][j],26,INK,True)
        y=339
        for i,name in enumerate('乙丙丁戊己'):
            angle=2*math.pi*i/5-math.pi/2
            co,si=math.cos(angle),math.sin(angle)
            space=math.hypot(171*co,121*si)
            dx,dy=171*co/space,121*si/space
            x2,y2=x+171*co,y+121*si
            if j: s.arrow(x+39*dx,y+39*dy,x2-31*dx,y2-31*dy,RED,3,11)
            else: s.arrow(x2-31*dx,y2-31*dy,x+39*dx,y+39*dy,BLUE,3,11)
            s.rect(x2-27,y2-27,54,54,LIGHT,27)
            s.mid(x2,y2+9,name,24,BLUE,True)
        s.rect(x-34,y-34,68,68,ROSE,34)
        s.mid(x,y+10,'甲',27,RED,True)
    s.line(540,138,540,476,LINE,2)
    return s.save('组内共 6 只鸡。每个方向涉及 5 位同伴，但对应的遗传效应来自不同个体。',
                  group=group,others=group-1,variance_multiplier=(group-1)**2)


@figure
def heat_stress_thi():
    knots = [70,75,79,85]
    groups=[[start+slope*max(0,x-75) for x in knots] for start,slope in [(90,-1.5),(86,-.5)]]
    s=Plot('13-13-heat-stress-thi-reaction-norm','基准更高的家系，下降也可能更快',
           '假设折点为 75。两家系预测产蛋率在 THI 79 时都是 84%，到 85 时分别是 75% 和 81%。')
    x=lambda n:181+(n-70)*48
    y=lambda n:422-(n-70)*11.7
    s.text(49,148,'产蛋率（%）',22,SOFT)
    s.point(304,142,9,BLUE)
    s.text(326,151,'甲',24,BLUE,bold=True)
    s.point(421,142,9,RED,True)
    s.text(443,151,'乙',24,RED,bold=True)
    s.text(1030,150,'假设折点 75',23,SOFT,'end')
    for a in [75,80,85,90]:
        s.text(135,y(a)+7,a,22,SOFT,'end')
        s.line(163,y(a),909,y(a),LINE,2)
    s.line(x(75),y(92),x(75),409,SOFT,2,'5 7')
    for j,g in enumerate(groups):
        for a,b,v,w in zip(knots,knots[1:],g,g[1:]):
            s.line(x(a),y(v),x(b),y(w),[BLUE,RED][j],5,'12 6' if j else None)
        for a,v in zip(knots,g):
            s.point(x(a),y(v),8,[BLUE,RED][j],bool(j))
        s.text(929,y(g[-1])+8,str(round(g[-1]))+'%',26,[BLUE,RED][j],bold=True)
    s.mid(x(79),y(84)-34,'84%',24,INK,True)
    s.grid(x(70),x(85),425,[(x(a),a) for a in knots])
    s.text(1031,465,'THI',23,SOFT,'end')
    return s.save('THI 是温湿指数。在这组假设中，超过 79 后，乙的预测产蛋率更高。',
                  thi=knots,rates=groups,slopes=[-1.5,-.5],threshold=75)


@figure
def blupf90_hiblup_pipeline():
    rows=[['甲',35,6,7],['甲',80,5,7],['乙',35,5,5]]
    s=Plot('13-14-blupf90-hiblup-layer-pipeline','产蛋记录有三行，母鸡有几只？',
           '甲在 35 周和 80 周各一条记录，乙在 35 周一条。三行记录按鸡号对应两个个体。')
    for x,h in zip([95,217,345,501,874],['鸡号','周龄','产蛋数','观察天数','个体资料']):
        s.mid(x,162,h,24,SOFT)
    for i,row in enumerate(rows):
        y=229+100*i
        s.rect(49,y-37,532,74,LIGHT if i<2 else ROSE,9)
        for x,val in zip([95,217,345,501],row):
            s.mid(x,y+10,val,28,BLUE if i<2 else RED,True)
        s.arrow(596,y,721,279 if i<2 else y,BLUE if i<2 else RED,3)
    for j,(name,y) in enumerate([('甲',279),('乙',429)]):
        s.rect(733,y-51,289,102,SAND,10)
        s.mid(877,y-7,name,26,RED if j else BLUE,True)
        s.mid(877,y+30,'系谱、基因型',23,SOFT)
    return s.save('先看一行代表哪一周，再看哪些行属于同一个体。观察天数是产蛋率的分母。',
                  rows=rows, individuals=len(set(r[0] for r in rows)),
                  rates=[round(100*r[2]/r[3],1) for r in rows])


@figure
def optisel_and_qtldb():
    relatives=[[.125,0],[0,0]]
    means=[(relatives[0][j]+relatives[1][1-j])/2 for j in range(2)]
    s=Plot('13-14-optisel-ocs-and-qtldb-annotation','贡献相同，改变配对会怎样？',
           '两公两母，只有甲与丙的共祖为 0.125，其余跨性别配对为零。每对后代各占一半，两种安排的后代平均预期近交分别为 6.25% 与 0%。')
    s.mid(540,156,'只有甲与丙的共祖为 0.125，其他跨组配对为 0',24,SOFT)
    for j,x in enumerate([279,802]):
        for i,y in enumerate([232,338]):
            s.box(x-201,y-32,107,64,'公'+'甲乙'[i],LIGHT,BLUE,24)
            s.box(x+94,y-32,107,64,'母'+'丙丁'[i],SAND,INK,24)
            s.line(x-84,y,x+84,570-y if j else y,RED if i==j==0 else BLUE,4)
        s.mid(x,428,['第一种安排','第二种安排'][j],23,SOFT)
        s.mid(x,474,'后代平均近交  '+num(means[j]*100)+'%',28,RED if not j else BLUE,True)
    s.line(540,198,540,481,LINE,2)
    return s.save('两对各占后代总数的一半。图中的零只表示按当前系谱没有可见的共同祖先。',
                  coancestry=relatives,weights=[.5,.5],means=means)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true', help='只检查已有输出')
    args = parser.parse_args()
    CHECK = args.check
    for draw in FIGURES.values():
        print(draw().name)
