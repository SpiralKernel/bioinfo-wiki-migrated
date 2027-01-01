#!/usr/bin/env python3
"""为专题 22 至 26 生成读图示例。所有数值均为教学假设，不是研究结果。

python3 scripts/plot_fieldnotes.py          生成 SVG
python3 scripts/plot_fieldnotes.py --check  按输入重算并核对文件与正文链接
仅需 Python 标准库和同目录 plot_reading.py。SVG 的 data-model 属性保留示例数值。
"""
import argparse
from math import comb, sqrt
from statistics import mean, median
from itertools import accumulate
import plot_reading as painter
from plot_reading import (Plot, ROOT, INK, BLUE, RED, SOFT, LIGHT, ROSE, SAND, LINE, BG, num)

CHARTS = {}


def chart(fun):
    CHARTS[fun.__name__] = fun
    return fun


def canvas(name, title, desc, kind='教学示例'):
    p = Plot(name, title, desc, kind)
    p.root.set('data-series', 'fieldnotes')
    p.root.set('data-chapter', name[:5])
    return p


def half(p, left, right, top=162):
    p.mid(287, top, left, 28, BLUE, True)
    p.mid(793, top, right, 28, RED, True)
    p.line(540, 138, 540, 485, LINE, 2)


def corner(p, x, y, w, h, label, txt, red=False):
    p.rect(x, y, w, h, ROSE if red else LIGHT, 15)
    p.mid(x+w/2, y+h*.40, label, 23, SOFT)
    p.mid(x+w/2, y+h*.78, txt, 32, RED if red else BLUE, True)


def bar(p, x, y, w, h, part, color=BLUE):
    assert 0 <= part <= 1
    p.rect(x, y, w, h, SAND, 6)
    if part:
        p.rect(x, y, part*w, h, color, min(6,part*w/2))


def lineplot(p, pts, color=BLUE, square=False, r=8, dash=None):
    for (x, y), (a, b) in zip(pts, pts[1:]):
        p.line(x, y, a, b, color, 4, dash)
    for x, y in pts:
        if r:
            p.point(x, y, r, color, square)


def axis(p, x0, x1, y, ticks, size=23):
    p.line(x0,y,x1,y,SOFT,2)
    for x, text in ticks:
        p.line(x,y,x,y+9,SOFT,2)
        p.mid(x,y+39,text,size,SOFT)


def block(p, x, y, letters, chosen, w=54):
    for i, ch in enumerate(letters):
        fg,bg = (RED,ROSE) if ch in chosen else (BLUE,LIGHT)
        p.box(x+i*(w+7), y, w, w, ch, bg, fg, 25)


def tail(N, K, n, k):
    """从 N 个对象（其中 K 个符合）无放回抽 n 个，至少命中 k 个的概率。"""
    return sum(comb(K,i)*comb(N-K,n-i) for i in range(max(k,n-N+K),min(K,n)+1))/comb(N,n)


@chart
def mapping():
    ids = ['A','A','B','C/D','—','E','F','G']
    resolved = [x for x in ids if len(x)==1 and x!='—']
    kept = list(dict.fromkeys(resolved))
    assert len(kept)==5
    p = canvas('23-01-identifiers','8 行编号，经过映射还剩几个基因？',
               'x1 和 x2 都指向 A。x4 对应 C 或 D，x5 没有对应项。本例只保留目标唯一的原始记录，再按目标去重。')
    p.text(58,177,'原始编号',25,SOFT)
    p.text(58,287,'匹配目标',25,SOFT)
    for i,label in enumerate(ids):
        x = 259+i*102
        p.mid(x,177,'x'+str(i+1),28,INK,True)
        p.arrow(x,195,x,237,SOFT,2.7,10)
        color = (ROSE,RED) if i in (3,4) else (LIGHT,BLUE)
        p.box(x-43,246,86,61,label,*color,27)
    p.mid(305,356,'两行指向同一个 A',23,BLUE)
    p.mid(680,356,'一行有歧义，一行未匹配',23,RED)
    p.line(52,383,1028,383,LINE,2)
    p.text(57,456,'保留的 5 个基因',27,INK,'start',True)
    block(p,326,413,kept,'',58)
    p.text(1010,456,'6 条记录，1 个重复目标',23,SOFT,'end')
    return p.save('先问每行能否确定一个目标，再问多少行指向同一个目标。', mappings=ids, retained=kept)


@chart
def background():
    universe = [100,1000]
    K,n,k = 20,20,4
    expect = [K*n/N for N in universe]
    prob = [tail(N,K,n,k) for N in universe]
    assert abs(prob[1]-0.0004606145622322949)<1e-14
    p = canvas('23-02-background','候选名单相同，预期命中数为什么变了？',
               '可检验背景中有 20/100 属于甲类，预期命中 4 个。全库中只有 20/1000 属于甲类，预期命中 0.4 个。')
    p.text(64,161,'20 个候选中实际命中 4 个',27,INK,'start',True)
    p.text(1008,161,'横条是期望值，红线是实际值',23,SOFT,'end')
    x = lambda v: 304 + v*102
    for j,(N,e,y) in enumerate(zip(universe,expect,[245,351])):
        p.text(62,y-6,['可检验基因','物种全库'][j],25,INK,'start',True)
        p.text(62,y+31,'甲类 20 / '+str(N),23,SOFT)
        p.rect(x(0), y-20, x(e)-x(0),40,'#B7C9D8',4)
        p.text(x(e)+19, y+9, num(e),26,BLUE,'start',True)
        p.text(1007,y+9,'富集 '+num(k/e)+' 倍',28,RED if j else BLUE,'end',True)
    p.line(x(k),198,x(k),398,RED,5)
    axis(p,x(0),x(5),416,[(x(i),i) for i in range(6)])
    p.text(1007,453,'命中数（个）',22,SOFT,'end')
    return p.save('新增的 900 个基因没有成为候选的机会，却改变了比较的基准。',
                  N=universe,K=K,n=n,k=k,expected=expect,upper_tail=prob)


@chart
def bubble():
    hits = [3,8]
    sizes = [4,40]
    N,n = 100,20
    p = canvas('23-03-bubbles','圆面积表示命中数，富集倍数还要看背景',
               '甲命中 3 个，候选中占 15%，背景中占 4%。乙命中 8 个，候选中占 40%，背景中也占 40%。')
    p.text(71,162,'候选中的比例',26,INK,'start',True)
    p.text(476,162,'面积 ∝ 命中数',23,SOFT,'end')
    p.line(551,138,551,479,LINE,2)
    p.text(598,162,'候选占比 ÷ 背景占比',26,INK,'start',True)
    x = lambda r:142+681*r
    for i,(k,K,y,c) in enumerate(zip(hits,sizes,[247,360],[RED,BLUE])):
        p.text(66,y+8,'甲乙'[i],26,c,'start',True)
        p.line(x(0),y,x(.5),y,LINE,2,'7 6')
        p.point(x(k/n),y,14*sqrt(k),c)
        p.mid(x(k/n),y+8,str(k),23,BG,True)
        p.text(596,y+8,f'{k/n:.0%}  ÷  {K/N:.0%}',27,c,'start',True)
        p.text(1012,y+8,num(k/n/(K/N))+' 倍',31,c,'end',True)
    axis(p,x(0),x(.5),430,[(x(i/10),str(i*10)+'%') for i in range(6)],21)
    p.text(599,462,'本图颜色仅区分甲、乙',22,SOFT)
    return p.save('乙命中数更多，但相对背景并没有增加。两行的候选总数都是 20。',counts=hits,set_sizes=sizes,N=N,n=n)


@chart
def shared():
    a,b='ABCDE','ABCFGH'
    common=set(a)&set(b)
    p=canvas('23-04-overlap','同一对条目，可以算出两个不同的重叠度',
             '只看命中的基因，甲乙两行都是 ABC。看全部成员，甲有 5 个，乙有 6 个，共享 3 个，并集 8 个。')
    half(p,'只看命中的成员','看条目的全部成员')
    for i,letters in enumerate([a,b]):
        y=212+i*96
        for j,x in enumerate([92,576]):
            p.text(x,y+38,'甲乙'[i],26,SOFT)
            block(p,x+60+(60 if j==0 else 0),y,letters if j else 'ABC',common)
    p.mid(282,451,'3 ÷ 3 = 1',31,BLUE,True)
    p.mid(798,451,'3 ÷ 8 = 0.375',31,RED,True)
    return p.save('Jaccard 相似度用交集大小除以并集大小。红底表示共同命中的 A、B、C。', sets=[a,b],hits='ABC',similarity=len(common)/len(set(a+b)))


@chart
def gsea():
    members='ABCG'
    steps=[.25 if g in members else -.25 for g in 'ABCDEFGH']
    scores=[0]+list(accumulate(steps))
    peak=max(range(len(scores)),key=lambda i:abs(scores[i]))
    assert scores[-1]==0 and peak==3 and scores[peak]==.75
    p=canvas('23-05-running-score','从左到右读出一次富集得分',
             '排序为 A 到 H，成员为 A、B、C、G。每次命中加 0.25，未命中减 0.25。曲线在 C 达到正峰 0.75，最后回到零。','不加权示例')
    x=lambda i:161+i*99
    y=lambda v:395-v*274
    p.rect(x(.55),152,3*99,261,ROSE,12)
    p.text(568,173,'前沿成员  A、B、C',26,RED,'start',True)
    p.text(568,215,'G 在峰值之后才出现',24,SOFT)
    for v in (0,.25,.5,.75):
        p.line(148,y(v),986,y(v),LINE,2,'6 6')
        p.text(120,y(v)+7,num(v),22,SOFT,'end')
    lineplot(p,[(x(i),y(v)) for i,v in enumerate(scores)],BLUE)
    for i,key in enumerate(['起点']+list('ABCDEFGH')):
        hit=key in members
        if hit:
            p.point(x(i),y(scores[i]),10,RED,True)
        p.mid(x(i),465,key,26,RED if hit else SOFT,hit)
    return p.save('方块表示命中，圆点表示其余位置。峰值的方向取决于基因是怎么排序的。',members=members,increments=steps,scores=scores)


@chart
def versions():
    pairs=[(10,5),(5,3),(5,2)]
    ps=[tail(100,K,20,k) for K,k in pairs]
    p=canvas('23-06-granularity','成员没有变，拆成两个条目后会怎样？',
             '甲库的大类有十个成员，其中五个被选中。乙库把它分为两个不重叠的小类，分别选中三个和两个。')
    for i,(lab,y) in enumerate(zip(['甲库 · 大类','乙库 · 子类一','乙库 · 子类二'],[191,316,432])):
        p.text(55,y+9,lab,25,INK,'start',True)
        for j in range(10):
            visible=i==0 or (i==1 and j<5) or (i==2 and j>=5)
            if visible:
                p.point(273+j*42,y,14,RED if j in [0,2,4,6,9] else '#ABBCCC',j in [0,2,4,6,9])
        p.text(805,y+9,f'{pairs[i][1]} / {pairs[i][0]}',26,BLUE,'end',True)
        p.text(1014,y+9,f'P = {ps[i]:.4f}',23,INK,'end')
    p.line(48,248,1030,248,LINE,2)
    return p.save('方块是命中成员。三行都以 100 个基因为背景，候选 20 个，右列是单侧原始 P 值。',sets=pairs,upper_tail=ps,N=100,n=20)



@chart
def trajectory():
    per_hen = [[3,6,3,6],[6,3,6,3]]
    av = [mean(pair) for pair in zip(*per_hen)]
    assert av==[4.5]*4
    p=canvas('24-01-trajectories','平均每周 4.5 枚，个体记录却在变',
             '两只母鸡每周各记录一次。甲在 3 枚和 6 枚间交替，乙的变化刚好相反。每周的均值都等于 4.5。')
    x=lambda i:161+i*195
    y=lambda value:427-40*value
    p.text(54,152,'每周产蛋数（枚）',23,SOFT)
    for v in [0,1.5,3,4.5,6]:
        p.text(125,y(v)+8,num(v),22,SOFT,'end')
        p.line(x(0),y(v),x(3),y(v),LINE,2,'6 5')
    axis(p,x(0),x(3),427,[(x(i),f'第 {i+1} 周') for i in range(4)])
    for j,row in enumerate(per_hen):
        col = [BLUE,RED][j]
        lineplot(p,[(x(i),y(v)) for i,v in enumerate(row)],col,j==1,10)
        p.text(793,y(row[-1])+9,['甲 · 圆点','乙 · 方块'][j],26,col,'start',True)
    for i in range(3):
        p.line(x(i),y(av[i]),x(i+1),y(av[i+1]),INK,4,'10 9')
    p.text(793,y(av[-1])+9,'均值 · 虚线',26,INK,'start',True)
    return p.save('8 条记录来自 2 只母鸡。只保留均值，就会丢掉方向相反的个体变化。',
                  weekly_counts=per_hen,weekly_means=av)


@chart
def missing():
    month1 = [20,20,40,40]
    month2 = [None,None,40,40]
    avg1=mean(month1)
    avg2=mean([v for v in month2 if v is not None])
    assert avg2-avg1==10 and mean(month1[2:])==avg2
    p=canvas('24-02-missing','两只羊没有第二次记录，均值就高了 10 千克',
             '第一月四只羊的体重分别是 20、20、40、40 千克。第二月只看到仍然各为 40 千克的两只羊。')
    for x,txt in [(121,'编号'),(336,'第一月'),(575,'第二月')]:
        p.mid(x,164,txt,24,SOFT)
    for i,(a,b) in enumerate(zip(month1,month2)):
        y=216+i*61
        p.mid(121,y+9,'ABCD'[i],25,INK,True)
        p.box(250,y-23,172,47,f'{a} kg',LIGHT,BLUE,24)
        if b is not None:
            p.line(424,y,486,y,BLUE,2)
        p.box(489,y-23,172,47,f'{b} kg' if b else '缺测',LIGHT if b else SAND,BLUE if b else SOFT,24)
    p.line(59,441,670,441,LINE,2)
    for x,txt in [(121,'当月均值'),(336,'30 kg'),(575,'40 kg')]:
        p.mid(x,482,txt,25,INK,True)
    corner(p,710,152,310,143,'不同名单的均值差','+10 kg',True)
    corner(p,710,328,310,143,'C、D 平均变化','0 kg')
    return p.save('缺测的体重没有记为 0。要估计全群的变化，还需要说明缺测者的情况。',
                  baseline=month1,followup=month2,available=[avg1,avg2])


@chart
def center():
    data=[[(10,110),(12,106)],[(20,150),(22,146)]]
    centers=[list(map(mean,zip(*group))) for group in data]
    p=canvas('24-03-within-between','同一果园内和果园之间，斜率方向相反',
             '每个果园在晴天数较多的那一年，单果重都轻了 4 克。比较两个果园的两年均值，晴天较多的果园却更重。')
    x=lambda v:135+(v-9)*44
    y=lambda v:432-(v-100)*5.2
    p.text(54,147,'平均单果重（克）',22,SOFT)
    for v in (100,110,120,130,140,150):
        p.text(112,y(v)+7,v,22,SOFT,'end')
        p.line(x(9),y(v),x(23),y(v),LINE,1.5,'5 6')
    axis(p,x(9),x(23),432,[(x(v),v) for v in range(10,23,2)])
    p.text(823,463,'晴天数（天）',22,SOFT)
    lineplot(p,[(x(t),y(v)) for t,v in centers],RED,r=0,dash='9 9')
    for i,pts in enumerate(data):
        lineplot(p,[(x(t),y(v)) for t,v in pts],BLUE,False,8)
        a,b=centers[i]
        p.point(x(a),y(b),9,RED,True)
        p.mid(x(a),y(b)-43,'果园'+'AB'[i],22,INK,True)
    p.line(800,214,857,214,BLUE,4)
    p.text(876,221,'园内',24,BLUE,'start',True)
    p.text(800,267,'−2 克 / 天',27,BLUE,'start',True)
    p.line(800,333,857,333,RED,4,'8 7')
    p.text(876,340,'园均值间',24,RED,'start',True)
    p.text(800,386,'+4 克 / 天',27,RED,'start',True)
    return p.save('圆点是当年记录，方块是两年均值。两种斜率描述不同的比较，都不能单独证明因果。',
                  records=data,centers=centers,pooled_slope=392/104)


@chart
def irregular():
    times=[1,2,3,10]
    values=[10,10,10,18]
    areas=[(t1-t0)*(v1+v0)/2 for t0,t1,v0,v1 in zip(times,times[1:],values,values[1:])]
    assert sum(areas)==118
    p=canvas('24-04-trapezoids','同样四次记录，跨过的时间却不一样',
             '前三天的读数都是 10，第 10 天为 18。假设相邻记录之间呈直线变化，三个梯形面积为 10、10、98。')
    x=lambda d:120+(d-1)*65
    y=lambda value:429-14*value
    p.text(65,155,'可溶性固形物读数（°Bx）',23,SOFT)
    for i,a in enumerate(areas):
        ta,tb=times[i:i+2]
        va,vb=values[i:i+2]
        coords=[(x(ta),y(0)),(x(ta),y(va)),(x(tb),y(vb)),(x(tb),y(0))]
        p.node('polygon',points=' '.join(f'{u},{v}' for u,v in coords),fill=[SAND,LIGHT,ROSE][i])
        p.mid((x(ta)+x(tb))/2,383,num(a),24,RED if i==2 else BLUE,True)
    for v in (0,10,18):
        p.text(99,y(v)+8,v,22,SOFT,'end')
        if v:p.line(x(1),y(v),x(10),y(v),LINE,1.8,'6 8')
    lineplot(p,[(x(t),y(v)) for t,v in zip(times,values)],BLUE,r=8,dash='10 8')
    axis(p,x(1),x(10),429,[(x(i),str(i)) for i in times])
    p.text(415,469,'观测日',22,SOFT)
    corner(p,751,155,277,135,'按 4 次记录平均','12 °Bx')
    corner(p,751,319,277,135,'按 9 天平均','13.11 °Bx',True)
    return p.save('色块中的数字是面积（°Bx·天）。虚线表示插值假设，中间几天没有实测读数。',
                  times=times,readings=values,areas=areas,mean=mean(values),twa=sum(areas)/9)


@chart
def regression():
    start=[30,30,20,20]
    end=[27,23,27,23]
    assert mean(start)==mean(end)==mean(end[:2])==mean(end[2:])==25
    p=canvas('24-05-regression','按第一次得分分组，第二次均值向中间靠拢',
             '甲乙第一次都得 30 分，丙丁都得 20 分。两组第二次的观测都为 27 分和 23 分，组内平均为 25 分。')
    half(p,'首轮高分组 · 甲乙','首轮低分组 · 丙丁')
    y=lambda a:320-19*(a-25)
    for i,(x,a,c) in enumerate([(171,30,BLUE),(679,20,RED)]):
        p.line(x+4,320,x+307,320,SOFT,2,'7 7')
        for j,e in enumerate([27,23]):
            p.line(x,y(a),x+218,y(e),c,3)
            p.point(x+218,y(e),8,c,j==1)
            p.text(x+241,y(e)+8,str(e),24,c)
        p.point(x,y(a),10,c)
        p.text(x-24,y(a)+9,str(a),26,c,'end',True)
        p.text(x-22,326,'25',23,INK,'end',True)
        p.mid(x,475,'第一次',23,SOFT)
        p.mid(x+218,475,'第二次',23,SOFT)
    return p.save('虚线是全体均值 25 分。例子假设稳定水平相同，实际复测时并不保证出现相同结果。',
                  first=start,second=end)


@chart
def imputed():
    c_values=[18,26,29,34]
    estimates=[(30+34+c)/3 for c in c_values]
    p=canvas('24-06-sensitivity','缺测值是多少，三盆植物的均值才会超过 31？',
             '第三周 A 和 B 实测 30 与 34 厘米，假设 C 的高度为 18、26、29 或 34 厘米，分别求三盆平均值。')
    x=lambda v:139+(v-26)*86
    p.text(64,164,'假设 C 的株高',23,SOFT)
    p.text(1019,164,'三盆平均株高（厘米）',23,SOFT,'end')
    p.line(x(31),187,x(31),431,RED,3,'8 6')
    for i,(c,avg) in enumerate(zip(c_values,estimates)):
        y=212+i*62
        p.text(73,y+8,f'{c} cm',24,INK,'start',True)
        p.line(232,y,x(avg),y,LINE,3)
        p.point(x(avg),y,10,RED if i>1 else BLUE,i==2)
        p.text(1015,y+8,num(avg),25,RED if i>=2 else BLUE,'end',True)
    axis(p,x(27),x(34),434,[(x(v),v) for v in range(27,35)])
    return p.save('当 C 恰好为 29 厘米时，平均值等于 31 厘米。假设的高度不能当作观测记录。',assumptions=c_values,means=estimates)



def forest_row(p,x,y,estimate,se,label,unit='',col=BLUE,side=17,diamond=False):
    low,high = estimate-1.96*se,estimate+1.96*se
    p.text(62,y+8,label,24,col,'start',True)
    if diamond:
        p.node('polygon',points=f'{x(low)},{y} {x(estimate)},{y-18} {x(high)},{y} {x(estimate)},{y+18}',fill=col)
    else:
        p.line(x(low),y,x(high),y,col,3)
        for z in (low,high):
            p.line(x(z),y-9,x(z),y+9,col,3)
        p.rect(x(estimate)-side/2,y-side/2,side,side,col)
    p.text(1020,y+8,f'{estimate:.2f}  [{low:.2f}, {high:.2f}]'+unit,22,col,'end')


@chart
def direction():
    raw=[6,-.004]
    p=canvas('25-01-direction','先把两个差值放在同一个方向和单位上',
             '甲报告 A 减 B 为 6 克。乙报告 B 减 A 为负 0.004 千克，换成克是负 4，再交换方向即为正 4。')
    for x,txt in [(203,'报告值'),(541,'统一为克'),(884,'都用 A 减 B')]:
        p.mid(x,166,txt,26,SOFT)
    for i,(lab,a,b,c,se) in enumerate([('甲','A − B   6 g','A − B   6 g','+6 g',2),('乙','B − A   −0.004 kg','B − A   −4 g','+4 g',1)]):
        y=218+i*140
        p.text(51,y+42,lab,23,INK,'start',True)
        p.box(93,y,246,66,a,SAND,INK,23)
        p.arrow(358,y+33,413,y+33,SOFT,3,10)
        p.box(430,y,225,66,b,LIGHT,BLUE,24)
        p.arrow(669,y+33,728,y+33,SOFT,3,10)
        p.box(746,y,277,66,c,ROSE,RED,27)
        p.mid(884,y+105,f'标准误  {se} g',22,SOFT)
    return p.save('改变单位也要换算标准误。交换参照组时，差值变号，标准误保持非负。',
                  reported=raw,scale=[1,1000],direction=[1,-1],contrast_g=[6,4],se_g=[2,1])


@chart
def precision():
    p=canvas('25-02-precision','估计都在 4 克，为什么合并区间更窄？',
             '三个独立果园的估计都是 4 克，标准误为 3 克。共同效应模型下，合并标准误降为约 1.73 克，合并区间不再包含零。')
    x=lambda t:213+35*(t+2)
    p.text(65,154,'果园',23,SOFT)
    p.text(1020,154,'均值差与 95% 区间（克）',22,SOFT,'end')
    p.line(x(0),177,x(0),435,SOFT,2,'6 5')
    for j,label in enumerate('甲乙丙'):
        forest_row(p,x,200+57*j,4,3,label)
    p.line(61,348,1020,348,LINE,2)
    forest_row(p,x,391,4,sqrt(3),'合并',col=RED,diamond=True)
    axis(p,x(-3),x(11),437,[(x(z),z) for z in [-2,0,2,4,6,8,10]])
    return p.save('三个估计相互独立，且假定它们估计的是同一真实差值。竖虚线表示均值差为零。',
                  estimates=[4]*3,se=[3]*3,pooled=4,pooled_se=sqrt(3))


@chart
def forest():
    means=[6,2]
    se=[2.5,.5]
    w=[s**-2 for s in se]
    average=sum(m*z for m,z in zip(means,w))/sum(w)
    error=1/sqrt(sum(w))
    assert abs(average-56/26)<1e-10
    p=canvas('25-03-weights','权重为 25 比 1，菱形更靠近谁？',
             '甲的差值为 6 克，乙为 2 克。乙的标准误仅为甲的五分之一，方块边长是甲的 5 倍。按逆方差加权后约为 2.15 克。')
    x=lambda t:213+40*t
    p.text(62,158,'研究与权重',22,SOFT)
    p.text(1020,158,'均值差与 95% 区间（克）',22,SOFT,'end')
    p.line(x(0),181,x(0),435,SOFT,2,'7 6')
    for i,y in enumerate([223,310]):
        forest_row(p,x,y,means[i],se[i],'甲乙'[i]+f'  {w[i]/sum(w):.1%}',side=42*sqrt(w[i]/max(w)))
    p.line(58,357,1020,357,LINE,2)
    forest_row(p,x,397,average,error,'合并',col=RED,diamond=True)
    axis(p,x(-.5),x(12),441,[(x(z),z) for z in [0,2,4,6,8,10,12]])
    return p.save('方块面积代表统计权重，横线表示区间。权重高并不保证研究偏差小。',
                  estimates=means,se=se,weights=w,pooled=average,pooled_se=error)


@chart
def heterogeneity():
    estimates=[6,6,-2,-2]
    avg=mean(estimates)
    Q=sum((z-avg)**2/4 for z in estimates)
    i2=max(0,1-3/Q)
    assert Q==16 and i2==.8125
    p=canvas('25-04-variation','合并均值为正，四个果园却有两个为负',
             '四个独立估计分成两对，每项标准误均为 2 克。四项均值是 2 克，但真实研究间变异大小仍需估计。')
    x=lambda t:180+(t+6)*35
    p.text(60,155,'各果园的均值差与 95% 区间（克）',23,SOFT)
    p.line(x(0),181,x(0),432,SOFT,2,'6 6')
    p.line(x(avg),175,x(avg),427,RED,3)
    for j,m in enumerate(estimates):
        y=206+j*65
        p.text(65,y+7,'甲乙丙丁'[j],24,INK)
        p.line(x(m-3.92),y,x(m+3.92),y,BLUE,4)
        p.point(x(m),y,9,BLUE,True)
    axis(p,x(-6),x(10),430,[(x(z),z) for z in (-6,-4,-2,0,2,4,6,8,10)])
    corner(p,772,152,257,137,'红线 · 平均差','+2 克',True)
    corner(p,772,315,257,137,'四项估计的 Q','16')
    return p.save('平均效应的不确定性与新果园效应的可能范围，是两个不同问题。',estimates=estimates,se=[2]*4,Q=Q,I2=i2)


@chart
def duplicates():
    rhos=[0,.5,1.]
    errors=[sqrt(2*(1+r)) for r in rhos]
    p=canvas('25-05-duplication','两份估计的相关性怎样影响合并精度？',
             '每个估计的标准误为 2 克。在相同边际方差下，相关系数越接近 1，两项平均后的标准误就越接近 2 克。')
    p.text(56,155,'两项估计的相关程度',23,SOFT)
    p.text(1018,155,'算术均值的标准误（克）',23,SOFT,'end')
    x=lambda e:365+e*248
    for j,(rho,e) in enumerate(zip(rhos,errors)):
        y=218+89*j
        p.text(63,y+9,['相互独立','部分相关','完全重复'][j],25,INK)
        p.text(318,y+9,'ρ = '+num(rho),24,SOFT,'end')
        p.rect(x(0),y-13,x(e)-x(0),26,RED if j==2 else BLUE,5)
        p.text(996,y+9,f'{e:.2f}',27,RED if j==2 else BLUE,'end',True)
    axis(p,x(0),x(2),435,[(x(e),num(e)) for e in (0,.5,1,1.5,2)])
    return p.save('本例中每份估计的标准误都是 2 克。把同一批资料写两次，不能获得两份独立信息。',
                  rho=rhos,se=errors,marginal_se=2)


@chart
def funnel():
    effects=[-3,-1,1,3,-.5,.5]
    errors=[2,2,2,2,.5,.5]
    shown=range(2,6)
    pooled=sum(effects[i]/errors[i]**2 for i in shown)/sum(errors[i]**-2 for i in shown)
    p=canvas('25-06-funnel','如果两项研究不可见，汇总结果会怎样？',
             '横轴是单果重均值差，越靠上标准误越小。左下的两个空心点是教学中假定不可见的研究，现实中通常不知道这些点在哪里。')
    x=lambda t:355+68*t
    y=lambda e:184+111*e
    p.text(56,148,'标准误（克），越小越靠上',22,SOFT)
    for v in [0,.5,1,1.5,2]:
        p.text(74,y(v)+7,num(v),21,SOFT,'end')
        p.line(x(-3.6),y(v),x(3.6),y(v),LINE,1.5,'6 6')
    p.line(x(0),y(0),x(0),437,SOFT,2)
    for j,(m,e) in enumerate(zip(effects,errors)):
        if j in shown:p.point(x(m),y(e),12,BLUE)
        else:p.node('circle',cx=x(m),cy=y(e),r=12,stroke=RED,stroke_width=4,fill=BG)
    axis(p,x(-3.6),x(3.6),436,[(x(z),z) for z in range(-3,4)])
    p.text(681,153,'均值差（克）',23,SOFT)
    p.point(693,202,10,BLUE)
    p.text(718,210,'实心 · 观察到 4 项',23,BLUE)
    p.node('circle',cx=693,cy=258,r=9,stroke=RED,stroke_width=3,fill=BG)
    p.text(718,265,'空心 · 假定缺失 2 项',23,RED)
    p.line(677,301,1016,301,LINE,2)
    p.text(681,346,'按逆方差加权',23,SOFT)
    p.text(681,404,'六项合并    0 克',25,BLUE,'start',True)
    p.text(681,457,'可见四项  +0.118 克',25,RED,'start',True)
    return p.save('横轴的零点表示两种果实平均重量相同。仅凭不对称，不能认定存在发表偏倚。',
                  effects=effects,se=errors,missing=[-3,-1],observed_mean=mean(effects[2:]),observed_pooled=pooled)



@chart
def fit():
    points=[(-1,10),(0,13),(1,10)]
    curve=lambda x:13-3*x*x
    p=canvas('26-01-generalization','穿过全部训练点，能保证下一个点也准吗？',
             '三个训练点都在二次曲线上。新点的指数为 0.5，实测得分 11。此处水平直线预测 11，曲线预测 12.25。')
    x=lambda t:371+264*t
    y=lambda v:426-(v-9.5)*67
    p.text(53,150,'评分',23,SOFT)
    for v in (10,11,12,13):
        p.line(x(-1),y(v),x(1),y(v),LINE,2,'4 6')
        p.text(87,y(v)+8,v,22,SOFT,'end')
    p.line(x(-1),y(11),x(1),y(11),SOFT,3,'10 6')
    coords=[(x(i/50),y(curve(i/50))) for i in range(-50,51)]
    lineplot(p,coords,BLUE,r=0)
    for i,v in points:
        p.point(x(i),y(v),10,BLUE)
    p.line(x(.5),y(curve(.5)),x(.5),y(11),RED,3,'6 5')
    p.point(x(.5),y(11),10,RED,True)
    p.node('circle',cx=x(.5),cy=y(curve(.5)),r=8,stroke=RED,stroke_width=3,fill=BG)
    axis(p,x(-1),x(1),427,[(x(t),str(t)) for t in (-1,-.5,0,.5,1)])
    p.text(368,499,'大小指数',21,SOFT,'middle')
    p.text(714,179,'当指数为 0.5',25,INK,'start',True)
    p.point(729,248,8,RED,True)
    p.text(760,256,'新点实测',24,INK)
    p.text(1015,256,'11',27,RED,'end',True)
    p.line(713,325,746,325,BLUE,4)
    p.text(760,333,'曲线预测',24,INK)
    p.text(1015,333,'12.25',27,BLUE,'end',True)
    p.line(713,405,746,405,SOFT,3,'7 6')
    p.text(760,413,'直线预测',24,INK)
    p.text(1015,413,'11',27,SOFT,'end',True)
    return p.save('圆形实心点来自训练数据，方块是留出的新点。一次预测还不足以选出普遍更好的模型。',
                  train=points,new=[.5,11],prediction=[11,curve(.5)])


@chart
def groups():
    y=[18,22,38,42]
    preds=[[22,18,42,38],[40,40,20,20]]
    mae=[mean(abs(a-b) for a,b in zip(y,predict)) for predict in preds]
    assert mae==[4,20]
    p=canvas('26-02-holdout','同一批牛，为什么两种验证的误差差了五倍？',
             '按个体留出时，用同场另一头牛的记录预测。按场留出时，训练里没有这个牧场，只能用另一场的均值。')
    half(p,'已见牧场的新牛','从未见过的牧场')
    for i,offset in enumerate((0,503)):
        for j,name in enumerate(['A1','A2','B1','B2']):
            x=119+offset+j*112
            p.mid(x,225,name,24,SOFT,True)
            p.box(x-47,250,94,54,str(y[j]),SAND,INK,24)
            p.arrow(x,315,x,347,SOFT,2,9)
            p.box(x-47,355,94,53,str(preds[i][j]),ROSE if i else LIGHT,RED if i else BLUE,25)
        p.mid(286+offset,470,'平均绝对误差  '+str(mae[i])+' 千克',26,RED if i else BLUE,True)
    return p.save('上排是实际单日奶量，下排是各自被留出时的预测（千克）。两种分法检验不同的用途。',
                  observed=y,predictions=preds,mae=mae)


@chart
def offset():
    real=[400,450,500,550]
    pred=[v+100 for v in real]
    r2=1-sum((a-b)**2 for a,b in zip(real,pred))/sum((v-mean(real))**2 for v in real)
    p=canvas('26-03-offset','顺序全对，每块地仍然都高估 100 千克',
             '横轴为实际收获总重，纵轴为预测总重。四个预测都比实测多 100 千克，位于等值虚线上方。')
    x=lambda t:133+(t-400)*1.68
    y=lambda v:424-(v-400)*.98
    p.text(64,148,'预测（千克）',23,SOFT)
    for v in range(400,651,50):
        p.line(x(400),y(v),x(650),y(v),LINE,1.7,'6 6')
        p.text(113,y(v)+7,v,21,SOFT,'end')
    p.line(x(400),y(400),x(650),y(650),SOFT,3,'8 7')
    for a,b in zip(real,pred):
        p.line(x(a),y(a),x(a),y(b),RED,3)
        p.point(x(a),y(b),9,RED)
    axis(p,x(400),x(650),424,[(x(t),t) for t in range(400,651,50)],21)
    p.mid(338,498,'实测（千克）',21,SOFT)
    for j,(text,value) in enumerate([('相关系数 r','1.00'),('平均绝对误差','100 千克'),('测试集 R²','−2.20')]):
        yy=188+j*117
        p.text(630,yy+8,text,24,INK)
        p.text(1013,yy+9,value,28,BLUE if j==0 else RED,'end',True)
        if j<2:p.line(629,yy+57,1013,yy+57,LINE,2)
    return p.save('虚线上预测与实测相等。红色竖线是误差。本例测试集 R² 的基准是实测均值。',
                  actual=real,predicted=pred,r=1,mae=100,r2=r2)


@chart
def reliability():
    groups=[(.2,6,20),(.8,12,20)]
    bs=[(n*(1-v)**2+(N-n)*v*v)/N for v,n,N in groups]
    assert abs(mean(bs)-.25)<1e-9
    p=canvas('26-04-calibration','报出 80% 的那一组，实际有多少地块倒伏？',
             '两组各有 20 块地，预测 20% 的一组实际 6 块倒伏，预测 80% 的一组实际 12 块倒伏。点偏离等值线的距离是这组的观测差。')
    x=lambda value:143+385*value
    y=lambda value:435-255*value
    p.text(67,144,'实际发生比例',23,SOFT)
    for v in (0,.2,.4,.6,.8,1.):
        p.text(116,y(v)+7,f'{v:.0%}',22,SOFT,'end')
        p.line(x(0),y(v),x(1),y(v),LINE,1.5,'7 7')
    p.line(x(0),y(0),x(1),y(1),SOFT,3,'8 6')
    axis(p,x(0),x(1),435,[(x(v),f'{v:.0%}') for v in [0,.2,.4,.6,.8,1]],21)
    p.mid(342,500,'预测概率',21,SOFT)
    for j,(v,n,N) in enumerate(groups):
        c=[BLUE,RED][j]
        p.line(x(v),y(v),x(v),y(n/N),c,4)
        p.point(x(v),y(n/N),10,c,j==1)
        p.text(617,185+j*166,f'预测 {v:.0%}  ·  实际 {n} / {N} = {n/N:.0%}',25,c,'start',True)
        for k in range(N):
            p.point(639+(k%10)*38,231+j*166+(k//10)*37,11,c if k<n else '#D4DCE3',j==1)
    return p.save('每个符号代表一块地，深色表示发生倒伏。小组内的观察比例会有抽样波动。',
                  groups=groups,group_brier=bs,overall_brier=mean(bs))


@chart
def precision_recall():
    data=[(8,19,2,171),(32,16,8,144)]
    p=canvas('26-05-base-rate','同一条预警规则，报警中有几成是真的？',
             '第一园 27 次预警中有 8 棵树确实异常，第二园 48 次预警中有 32 棵。两园的灵敏度都为 80%，特异度都为 90%。')
    half(p,'甲园 · 异常率 5%','乙园 · 异常率 20%')
    for j,(tp,fp,fn,tn) in enumerate(data):
        x=286+504*j
        c=[BLUE,RED][j]
        assert tp/(tp+fn)==.8 and tn/(fp+tn)==.9 and tp+fp+fn+tn==200
        p.mid(x,230,f'{tp} 棵真异常   +   {fp} 棵误报',25,INK)
        bar(p,x-186,271,372,41,tp/(tp+fp),c)
        p.mid(x,383,f'{tp} / {tp+fp} = {tp/(tp+fp):.1%}',36,c,True)
        p.mid(x,463,f'另有 {fn} 棵异常树未报警',23,SOFT)
    return p.save('横条的整段代表本园所有报警。深色段的比例是精确率，分母不是园里全部 200 棵树。',
                  counts=data,order=['TP','FP','FN','TN'])


@chart
def transport():
    mixes=[(.8,.2),(.2,.8),(.2,.8)]
    errors=[(10,30),(10,30),(10,40)]
    total=[sum(a*b for a,b in zip(m,e)) for m,e in zip(mixes,errors)]
    assert total==[14,26,34]
    p=canvas('26-06-transport','构成和分层误差，分别让总体误差增加多少？',
             '旧区平地占八成，平均绝对误差为 14 千克。按新区平地两成的构成重算是 26 千克，再将坡地误差升至 40 千克就得到 34 千克。')
    p.text(65,153,'地块构成',24,SOFT)
    p.text(452,153,'平地 / 坡地误差',24,SOFT)
    p.text(1012,153,'加权均值（千克）',24,SOFT,'end')
    for j,lab in enumerate(['旧区','换构成','再换误差']):
        y=214+j*109
        p.text(62,y+7,lab,24,INK,'start',True)
        for k in range(10):
            is_flat=k<round(10*mixes[j][0])
            p.point(199+23*k,y,8,BLUE if is_flat else RED,not is_flat)
        p.mid(542,y+8,f'{errors[j][0]}  /  {errors[j][1]}',26,INK,True)
        p.rect(694,y-11,7*total[j],22,RED if j==2 else BLUE,4)
        p.text(1010,y+9,num(total[j]),26,INK,'end',True)
        if j<2:
            p.text(701,y+62,'增加 '+num(total[j+1]-total[j])+' 千克',22,SOFT)
    return p.save('圆点代表平地，方块代表坡地，每个符号是 10 块地。这里先换构成，再改坡地误差。',
                  shares=mixes,conditional_mae=errors,mae=total)



@chart
def preserved():
    lengths=[[40,45,50,55,60],[30,40,50,60,70]]
    assert [median(v) for v in lengths]==[50,50]
    p=canvas('22-01-a-length','中位数相同，留下来的长度分布却不同',
             '两组植物遗存分别展示五个可见片段，长度中位数都是 50 个碱基对。第二组的取值范围更宽。')
    x=lambda t:210+(t-30)*18
    p.text(62,161,'每个符号代表一个片段',24,SOFT)
    p.text(1014,161,'片段长度（碱基对，bp）',24,SOFT,'end')
    p.line(x(50),214,x(50),407,SOFT,2,'6 6')
    for j,(vals,y) in enumerate(zip(lengths,[253,358])):
        p.text(62,y+8,['甲组','乙组'][j],27,INK,'start',True)
        p.line(x(min(vals)),y,x(max(vals)),y,LINE,4)
        for v in vals:
            p.point(x(v),y,12,BLUE if not j else RED,j)
    axis(p,x(30),x(70),431,[(x(n),n) for n in range(30,71,5)])
    return p.save('虚线标出两组的中位数。假想中的十个片段只代表能看到的那一部分。',values_bp=lengths)


@chart
def age():
    spans=[[1800,2200],[900,1200]]
    p=canvas('22-01-b-ages','把长度信息和年代依据分开读',
             '与两组遗存相伴的材料有不同的年代范围。甲距今约 1800 至 2200 年，乙约 900 至 1200 年。')
    x=lambda n:290+(2400-n)*.30
    p.text(63,161,'同层材料',24,SOFT)
    p.text(1008,161,'距今年数 · 左侧更早',23,SOFT,'end')
    for j,((l,r),y) in enumerate(zip(spans,[244,358])):
        c=[BLUE,RED][j]
        p.text(62,y+9,'甲乙'[j]+'组',26,c,'start',True)
        p.line(x(2400),y,x(0),y,LINE,2)
        p.rect(x(r),y-11,x(l)-x(r),22,c,5)
        p.mid(x((l+r)/2),y-29,f'{l} 至 {r} 年',23,c,True)
    axis(p,x(2400),x(0),423,[(x(v),v) for v in range(2400,-1,-400)])
    return p.save('这些区间来自示例中的伴随材料。能否代表目标遗存的年代，要看两者的关系。',years_before_present=spans)


def shares(name,title,desc,rows,takeaway):
    p=canvas(name,title,desc)
    for x,lab in [(149,'档案范围'),(357,'甲类'),(530,'乙类'),(738,'甲类占比')]:
        p.mid(x,167,lab,24,SOFT)
    for j,(lab,a,b) in enumerate(rows):
        y=257+135*j
        p.text(65,y+10,lab,26,INK,'start',True)
        p.mid(357,y+9,a,29,BLUE,True)
        p.mid(530,y+9,b,29,SOFT,True)
        bar(p,630,y-18,244,36,a/(a+b),BLUE)
        p.text(1016,y+10,f'{a/(a+b):.0%}',31,RED,'end',True)
    p.line(61,322,1017,322,LINE,2)
    return p.save(takeaway,records=rows)


@chart
def observation():
    return shares('22-02-a-selection','原件各一半，为什么目录里甲类占六成？',
                  '甲类原件 50 份，有 45 份能登记。乙类原件也是 50 份，却只有 30 份能登记。被登记的 75 份中，六成属于甲类。',
                  [('全部原件',50,50),('目录记录',45,30)],'两类档案被登记的机会不同。深色段是在相应范围内甲类所占的份额。')


@chart
def unobserved():
    return shares('22-02-b-equivalent','同样是六成，也可能没有比例偏移',
                  '如果甲和乙原有 60 份和 40 份，两类都登记一半，目录里的 30 份和 20 份依旧保持原比例。',
                  [('全部原件',60,40),('目录记录',30,20)],'只知道目录里甲类占 60%，无法区分原本就有六成，还是两类记录机会不同。')


@chart
def models():
    p=canvas('22-03-a-proxies','同一个目标值，能由两种组合得到',
             '甲方案把 2 和 8 各取一半。乙方案把 4 取四分之三，8 取四分之一。两者的加权均值都是 5。','几何类比')
    x=lambda v:146+109*v
    for i,(lo,y,lab) in enumerate([(2,210,'A 占 50%   ·   B 占 50%'),(4,362,'C 占 75%   ·   D 占 25%')]):
        c=[BLUE,RED][i]
        p.text(64,y+9,['方案一','方案二'][i],25,INK,'start',True)
        p.line(x(lo),y,x(8),y,c,4)
        for name,v in zip(['AC'[i],'BD'[i]],[lo,8]):
            p.point(x(v),y,10,c)
            p.mid(x(v),y-27,name+' = '+str(v),23,c)
        p.point(x(5),y,11,INK,True)
        p.mid(690,y+51,lab,24,c,True)
    p.mid(x(5),160,'目标 5',26,INK,True)
    axis(p,x(1),x(8),442,[(x(i),i) for i in range(1,9)])
    return p.save('方块是加权结果。仅凭第一坐标，两种解释都和目标一致。',coordinates=[2,8,4,8],weights=[[.5,.5],[.75,.25]],target=5)


@chart
def constraints():
    p=canvas('22-03-b-extra-coordinate','加入第二个坐标，两个预测还能重合吗？',
             '两种方案的第一坐标都是 5，第二坐标分别是 2 和 1。目标在（5，2）。图中的两条线共享一个端点。','几何类比')
    x=lambda x:84+66*x
    y=lambda v:422-60*v
    p.text(51,148,'第二坐标',22,SOFT)
    for v in range(5):
        p.text(107,y(v)+7,v,22,SOFT,'end')
        p.line(x(1),y(v),x(8),y(v),LINE,2,'5 6')
    axis(p,x(1),x(8),422,[(x(i),i) for i in range(1,9)])
    p.mid(390,499,'第一坐标',21,SOFT)
    for i,(a,b) in enumerate([(2,2),(4,1)]):
        c=[BLUE,RED][i]
        p.line(x(a),y(0),x(8),y(4),c,4,'9 7' if i else None)
        p.point(x(a),y(0),8,c)
        p.mid(x(a)-19,y(0)-22,'AC'[i],22,c,True)
        p.point(x(5),y(b),11,c,True)
    p.point(x(8),y(4),9,INK)
    p.mid(x(8),y(4)-21,'B、D',22,INK,True)
    corner(p,677,172,342,128,'方案一 · 对上目标','（5，2）')
    corner(p,677,333,342,128,'方案二 · 偏低 1','（5，1）',True)
    return p.save('这里只比较两种给定解释，暂时忽略测量误差。符合目标并不证明它是唯一的历史。',
                  coordinates=[[2,0],[8,4],[4,0],[8,4]],target=[5,2],predictions=[[5,2],[5,1]])



@chart
def catchment():
    p=canvas('22-04-a-catchment','湖中的植物记录，可能来自多远？',
             '近岸草木和远处山坡上的植物都有机会留下线索。图中路径仅说明潜在范围，不能据此推算真实来源距离或贡献比例。','范围示意')
    p.node('polygon',points='54,350 54,269 156,190 337,314 456,326 539,360 737,408 912,358 1026,320 1026,478 54,478',fill=SAND)
    p.node('polygon',points='506,344 959,344 879,387 746,417 591,398',fill='#BBD2E0')
    p.node('path',d='M526 389 Q704 477 920 383 M545 421 Q704 487 895 424',stroke='#998E7B',stroke_width=4,fill='none')
    for x,y,h in [(112,238,66),(167,204,59),(233,251,61),(369,317,58),(406,321,72),(458,328,57),(983,334,72)]:
        p.line(x,y,x,y-h+7,BLUE,4)
        for k in range(3):
            p.line(x-14-k*2,y-h+27+k*11,x,y-h+7+k*11,BLUE,5)
            p.line(x+14+k*2,y-h+27+k*11,x,y-h+7+k*11,BLUE,5)
    p.text(278,174,'远坡',26,INK,'start',True)
    p.text(490,256,'近岸',26,INK,'start',True)
    for start,end,y,peak in [(319,802,190,127),(498,672,276,234)]:
        points=[]
        for i in range(22):
            t=i/21
            points.append((start+(end-start)*t,(1-t)**2*y+2*t*(1-t)*peak+t*t*333))
        for i in range(0,20,2):
            p.line(*points[i],*points[i+1],RED,3)
        p.arrow(*points[-2],*points[-1],RED,3,9)
    p.mid(735,380,'湖水',23,INK,True)
    p.text(77,445,'湖底不同层位可保存不同时期的材料',22,SOFT)
    return p.save('两条虚线只表示可能的来源。缺少其他证据时，无法从记录倒推植物距湖岸的距离。',
                  sources=['远坡','近岸'],scale='schematic')


@chart
def proxies():
    signals=[[1,1,0],[0,1,1],[0,1,1]]
    p=canvas('22-04-b-proxies','三份记录里，哪些植物都出现过？',
             '花粉见松和桦。大化石与沉积物中的植物 DNA 都见桦和柳。只有桦同时出现在三份记录中。')
    for j,l in enumerate(['松','桦','柳']):
        p.mid(493+j*196,173,l,28,INK,True)
    p.rect(613,191,152,263,ROSE,12)
    for j,row in enumerate(signals):
        y=238+83*j
        p.text(69,y+8,['花粉','植物大化石','沉积物植物 DNA'][j],25,INK,'start',True)
        for k,val in enumerate(row):
            x=493+k*196
            if val:p.point(x,y,13,RED if k==1 else BLUE,k==1)
            else:p.line(x-12,y,x+12,y,SOFT,3)
    p.mid(533,484,'有色符号表示见到记录，短线表示这一栏没有记录',22,SOFT)
    return p.save('桦在三类记录中都出现过。几类证据可能共享来源，不能简单按三个独立样本计数。',
                  observed=signals,plants=['松','桦','柳'])


@chart
def detection():
    p=canvas('22-05-a-detection','鸟在湖区时，连续三次都错过的机会有多大？',
             '在场且每次独立、观察到的机会为二分之一时，三次观察有八种等可能的结果。只有最后一种从未看到鸟。')
    p.text(65,158,'每列是一种观察记录',24,SOFT)
    p.point(635,149,10,BLUE)
    p.text(658,158,'看到',23,INK)
    p.line(817,149,837,149,SOFT,4)
    p.text(851,158,'没看到',23,INK)
    p.rect(915,191,99,291,ROSE,13)
    for j in range(3):
        p.text(63,245+74*j,f'第 {j+1} 次',24,INK)
        for i in range(8):
            x=224+i*106
            y=236+74*j
            if (7-i) & (1<<(2-j)):p.point(x,y,13,BLUE)
            else:p.line(x-12,y,x+12,y,RED if i==7 else SOFT,4)
    p.line(192,428,896,428,BLUE,3)
    p.mid(538,471,'7 种至少看到一次',25,BLUE,True)
    p.mid(966,464,'全漏',23,RED,True)
    return p.save('这里先假定鸟确实在场。每次看到的概率是 1/2，三次全漏的概率是 1/8。',p=.5,trials=3,miss=.5**3)


@chart
def occupied():
    total=800
    occ=.4
    occupied=total*occ
    missed=occupied*.5**3
    absent=total-occupied
    p=canvas('22-05-b-absence','三次都没看到，仍然有鸟的可能性呢？',
             '800 座湖中，期望 320 座有鸟，480 座无鸟。按示例模型，有鸟却没看到的约 40 座。因此在没看到鸟的湖中，有鸟的概率为 40/520。','期望座数')
    p.box(46,262,180,81,'800 座湖',SAND,INK,26)
    for j,label in enumerate(['有鸟  320','无鸟  480']):
        yy=207+206*j
        p.arrow(228,302,324,yy,SOFT,2,11)
        p.box(332,yy-32,208,66,label,LIGHT if not j else SAND,BLUE if not j else INK,25)
    for i,label in enumerate(['至少一次看到   280','有鸟却漏掉      40','无鸟也没看到   480']):
        yy=[169,296,413][i]
        p.arrow(548,207 if i!=2 else 413,666,yy,SOFT,2,10)
        p.box(677,yy-30,322,63,label,[LIGHT,ROSE,SAND][i],[BLUE,RED,INK][i],24)
    p.line(655,234,1011,234,RED,2,'7 7')
    p.mid(836,488,'没看到的共 520 座',23,RED,True)
    return p.save('在没有假阳性的前提下，分母是没看到鸟的 520 座湖。40 ÷ 520 约为 7.7%。',
                  total=total,prevalence=occ,missed=missed,absent=absent,posterior=missed/(missed+absent))


@chart
def evidence():
    probs=[.5,.005]
    p=canvas('22-06-a-evidence','先假设来源，再看标记出现的机会',
             '若来自甲库，出现标记的概率为 50%。若来自乙库，概率为 0.5%。这两种条件下的概率相除为 100。','档案例题')
    p.text(60,163,'假设来源',23,SOFT)
    p.text(1013,163,'出现标记的概率',23,SOFT,'end')
    x=lambda v:246+1062*v
    for j,prob in enumerate(probs):
        y=241+119*j
        c=[BLUE,RED][j]
        p.text(65,y+8,'来自'+'甲乙'[j]+'库',26,INK)
        p.rect(x(0),y-20,x(prob)-x(0),40,c)
        p.text(1011,y+9,['50%','0.5%'][j],29,c,'end',True)
    axis(p,x(0),x(.5),424,[(x(i/10),str(i*10)+'%') for i in range(6)])
    return p.save('在两个来源假设下观察到这项标记的概率之比为 100。此时还没有计算来源的概率。',
                  probability=probs,LR=probs[0]/probs[1])


@chart
def odds():
    denoms=[1,999]
    post=[100/(100+d) for d in denoms]
    p=canvas('22-06-b-odds','同一个似然比，两种不同的起点',
             '来源甲与乙的起始赔率为一比一或一比九百九十九。乘以 100 后，来自甲库的示例后验概率分别为百分之 99.01 和百分之 9.10。','档案例题')
    for x,s in [(175,'先验赔率'),(530,'后验赔率'),(887,'甲的后验概率')]:
        p.mid(x,170,s,24,SOFT)
    for j,d in enumerate(denoms):
        y=215+145*j
        p.box(57,y,219,77,f'1 ∶ {d}',SAND,INK,28)
        p.arrow(288,y+49,401,y+49,SOFT,3,12)
        p.mid(339,y+27,'× 100',22,SOFT)
        p.box(413,y,238,77,f'100 ∶ {d}',LIGHT,BLUE,28)
        p.arrow(668,y+39,758,y+39,SOFT,3,12)
        p.box(770,y,235,77,f'{post[j]:.2%}',ROSE,RED,30)
    return p.save('赔率的顺序均为甲比乙。只有这两个来源互斥且穷尽时，甲的概率才可这样换算。',
                  likelihood_ratio=100,prior_denominators=denoms,posterior=post)


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--check',action='store_true')
    args=cli.parse_args()
    painter.CHECK=args.check
    paths=[fn() for fn in CHARTS.values()]
    assert len(set(paths))==len(CHARTS)
    print('已核对' if args.check else '已绘制',len(paths),'张读图示例')
