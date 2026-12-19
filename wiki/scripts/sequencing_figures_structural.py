"""Chapter 05 synthetic teaching figures; shared SVG primitives, stdlib only."""
import math
import json


def block(s, x, y, label, col, reverse=False, w=52):
    """Arrow block: orientation denotes reference-forward sequence direction."""
    if reverse:
        d = f'M {x+w} {y} H {x+10} L {x} {y+16} L {x+10} {y+32} H {x+w} Z'
    else:
        d = f'M {x} {y} H {x+w-10} L {x+w} {y+16} L {x+w-10} {y+32} H {x} Z'
    s.path(d, col, 0, col)
    s.text(x+w/2, y+23, label, 18, 'white', 'middle', 700)


def chain(s, x, y, seq, C, step=58):
    for i, b in enumerate(seq):
        block(s, x+i*step, y, b.upper(), C[{'A':'ink','B':'teal','C':'blue','D':'ink','X':'coral'}[b.upper()]], b.islower())


def read(s, x, y, direction, col, length=34):
    u, v = (x, x+length) if direction == 'F' else (x+length, x)
    s.line(u, y, v, y, col, 5, arrow=True)


def sv_evidence(SVG, C, axes):
    s = SVG('05-sv-signals-and-evidence.svg', '结构变异：连接改变如何留下四类测序证据',
            '五类事件并列比较；示例深度以二倍体、单条同源染色体发生事件为前提', 1500)
    s.panel(48,158,1504,224,'A','共同参照：片段方向、正常读对与剂量基线',
            '模块是单条染色体结构；深度比值是两条同源染色体合计，不按物理长度绘制')
    chain(s,90,279,'ABCD',C)
    s.text(403,304,'参考',20,C['muted'])
    read(s,560,295,'F',C['blue']); read(s,735,295,'R',C['blue'])
    s.line(600,295,727,295,C['muted'],1.5,dash='4 4')
    s.text(665,343,'相向 FR · 350 bp',19,C['blue'],'middle')
    s.text(917,298,'正常：CN = 2 · 深度比 = 1.0',22,C['teal'],weight=600)
    s.text(917,339,'下方均是映射到参考后的证据示意',18,C['muted'])
    s.panel(48,408,1504,968,'B','五类事件 × 四类证据',
            '平衡 INV / TRA 保持总剂量；INS 的新增序列不应误画为已有参考区间的深度增益')
    for x,t in [(89,'样本结构'),(450,'① 异常读对'),(732,'② 分裂比对'),(1012,'③ 校正深度'),(1264,'④ 长 read / 组装')]:
        s.text(x,535,t,19,weight=700)
    rows=[('DEL','ACD','FR · 850 bp','跨过参考缺口',.5,'单条跨越缺失接缝'),
          ('INS','AXBCD','内部序列未定','新增段软剪切',1,'跨两侧锚 + 完整 X'),
          ('串联 DUP','ABBCD','RF · 外翻','B 末端接 B 起点',1.5,'跨重复接缝'),
          ('INV','AbCD','FF / RR · 同向','两断点反向拼接',1,'锚定翻转的 B'),
          ('平衡 TRA','ACD','跨染色体','两段跨染色体',1,'跨 chr1 / chr2 接口')]
    for i,(label,seq,pair,split,ratio,longnote) in enumerate(rows):
        y=575+i*150
        s.line(84,y-15,1517,y-15)
        s.text(89,y+17,label,22,C['teal'] if i<3 else C['blue'],weight=700)
        chain(s,89,y+38,seq,C)
        if i==4:
            s.text(89,y+112,'chr2：',16,C['muted']); chain(s,170,y+90,'B',C)
        elif i==3: s.text(89,y+112,'B 箭头反向',17,C['muted'])
        col=C['coral'] if i<3 else C['blue']
        dirs=[('F','R'),('F','R'),('R','F'),('F','F'),('F','R')][i]
        read(s,456,y+54,dirs[0],col); read(s,628,y+54,dirs[1],col)
        s.line(499,y+54,620,y+54,C['muted'],1.2,dash='4 5')
        s.text(450,y+106,pair,18,col)
        # Two separately aligned parts of one read, with a junction connector.
        s.rect(738,y+41,74,18,C['blue'],r=3)
        s.rect(846,y+61 if i==3 else y+41,74,18,C['teal'],r=3)
        s.line(812,y+50,846,y+70 if i==3 else y+50,C['muted'],1.5,dash='3 3')
        s.text(732,y+106,split,18,C['muted'])
        s.line(1015,y+78,1211,y+78,C['grid'])
        s.poly([(1015,y+43),(1060,y+43),(1060,y+78-35*ratio),(1157,y+78-35*ratio),(1157,y+43),(1211,y+43)],col,3)
        s.text(1012,y+106,f'{ratio:.1f}×'+(' · 参考侧翼' if i==1 else ''),18,col)
        s.line(1270,y+52,1485,y+52,C['teal'],5)
        if i==1:
            s.rect(1350,y+43,54,18,C['coral'],r=3)
            s.text(1377,y+30,'X',16,C['coral'],'middle',700)
        elif i==3:
            read(s,1350,y+52,'R',C['blue'],54)
        elif i==4:
            s.line(1376,y+52,1485,y+52,C['blue'],5)
            s.text(1298,y+29,'chr1',15,C['teal'],'middle')
            s.text(1454,y+29,'chr2',15,C['blue'],'middle')
        s.circle(1325,y+52,5,C['coral']);s.circle(1429,y+52,5,C['coral'])
        s.text(1264,y+106,longnote,17,C['teal'])
    s.text(89,1350,'分裂比对：Primary + Supplementary；软剪切片段不一定能成功得到补充比对。',18,C['muted'])
    s.foot('定性教学示意；DEL 示例为 500 bp 缺失 + 350 bp 文库跨度。重复区、读长和锚定质量共同决定可检出性。')
    s.save()


def bnd_brackets(SVG,C,axes):
    s=SVG('05-bnd-breakend-brackets.svg','BND 方括号：用两个视角描述同一条新连接',
          't 为本地锚定序列，p 为远端坐标；块内箭头表示参考正向序列在拼接产物中的方向',1430)
    forms=[('t[p[','左侧 + t','p 及其右侧','向右延伸 · 不反向互补',False,False),
           ('t]p]','左侧 + t','p 及其左侧','反向互补后接在 t 后',False,True),
           (']p]t','t + 右侧','p 及其左侧','从左侧延伸至 p · 不反向互补',True,False),
           ('[p[t','t + 右侧','p 及其右侧','反向互补后接在 t 前',True,True)]
    for i,(form,local,remote,note,before,rc) in enumerate(forms):
        x=48+(i%2)*764;y=158+(i//2)*324
        s.panel(x,y,740,298,chr(65+i),form+'  ·  '+('远端在 t 前' if before else '远端在 t 后'))
        s.text(x+27,y+93,'本地保留：'+local,20,C['teal'],weight=600)
        s.text(x+27,y+130,'远端取段：'+remote,20,C['blue'])
        lx=x+(416 if before else 108);rx=x+(108 if before else 416)
        block(s,lx,y+163,'t',C['teal'],False,200)
        block(s,rx,y+163,'p',C['blue'],rc,200)
        s.line(x+315,y+179,x+406,y+179,C['muted'],2)
        s.circle(x+360,y+179,5,C['coral'])
        s.text(x+27,y+248,note,20,C['blue'],weight=600)
        s.text(x+27,y+279,'拼接产物按页面从左到右阅读',16,C['muted'])
    s.panel(48,820,1504,500,'E','Mate 案例：chr1 左段连接 chr2 右段',
            '两条记录互指 MATEID，分别以各自本地断端为锚；不是两次独立重排')
    block(s,250,949,'chr1 ≤100',C['teal'],False,380)
    block(s,688,949,'chr2 ≥200',C['blue'],False,380)
    s.line(632,965,687,965,C['coral'],3);s.circle(659,965,6,C['coral'])
    s.text(1165,973,'同一 junction',22,C['coral'],weight=700)
    for j,(lab,record,mate,col) in enumerate([
        ('b1','chr1:100   REF=A   ALT=A[chr2:200[','MATEID=b2',C['teal']),
        ('b2','chr2:200   REF=T   ALT=]chr1:100]T','MATEID=b1',C['blue'])]):
        yy=1058+j*63
        s.rect(86,yy-32,1423,49,'#EAF0F4',r=8)
        s.text(108,yy,lab,22,col,weight=700);s.text(207,yy,record,23,col,weight=600)
        s.text(1270,yy,mate,21,col)
    s.text(89,1193,'1 条新连接 = 2 行成对 BND；简单倒位的两个新连接完整编码时为 4 行。',23,C['coral'],weight=700)
    s.text(89,1254,'连接数 ≠ 事件数：复杂事件需结合 EVENT / 连接图去重，不能仅按行数汇总。',20,C['muted'])
    s.foot('图中仅示断端保留侧与方向，不表示两坐标之间整段受影响；反向互补针对远端取出的序列。')
    s.save()


def cnv_baf(SVG,C,axes):
    s=SVG('05-cnv-log2-baf-loh.svg','深度 + BAF：区分缺失、增益与拷贝中性 LOH',
          '异常细胞比例 p = 0.5；正常背景 AB；以正常二倍体为固定深度参照，所有点为合成教学信号',1340)
    states=[('AB',1,1),('A',1,0),('AA',2,0),('AAB',2,1),('AAA',3,0)]
    values=[]
    for label,a,b in states:
        total=.5*(a+b)+1
        baf=(.5*b+.5)/total
        values.append(dict(state=label,cn_obs=total,log2=math.log2(total/2),baf_low=baf,baf_high=1-baf))
    s.root.set('data-mixture-states',json.dumps(values))
    s.panel(48,158,924,1044,'A','双轨剖面：相同坐标，不同信息',
            'BAF 仅示原本杂合 SNP；两带来自不同位点的等位标记方向')
    s.panel(998,158,554,1044,'B','二维联合状态图',
            '相同深度可对应不同等位组成')
    xx=[183+i*186 for i in range(4)]
    for i,v in enumerate(values[:4]):
        s.rect(xx[i]-80,282,166,697,'#F6ECE7' if i==2 else '#EDF3F5',r=10)
        s.text(xx[i]+3,316,v['state']+(' · CN-LOH' if i==2 else ''),19,C['coral'] if i==2 else C['ink'],'middle',700)
        s.text(xx[i]+3,350,f"CNobs={v['cn_obs']:.1f}",17,C['muted'],'middle')
    X,Y=axes(s,122,414,790,180,[],[-.5,0,.5],4,.5,'','Log₂Ratio',ymin=-.5)
    # No empty axis caption text node.
    for i,v in enumerate(values[:4]):
        cx=xx[i]+3
        s.line(cx-68,Y(v['log2']),cx+68,Y(v['log2']),C['coral'],3)
        for j in range(19):
            s.circle(cx-65+j*7.2,Y(v['log2']+.025*math.sin(j*2.3+i)),2.7,C['blue'])
        s.text(cx,636,f"{v['log2']:+.3f}" if v['log2'] else '0.000',20,C['coral'],'middle',700)
    X2,Y2=axes(s,122,728,790,190,[],[0,.25,.5,.75,1],4,1,'','BAF（B 等位比例）')
    for i,v in enumerate(values[:4]):
        cx=xx[i]+3
        bands=[.5] if i==0 else [v['baf_low'],v['baf_high']]
        for k,b in enumerate(bands):
            for j in range(22):
                s.circle(cx-67+j*6.4,Y2(b+.008*math.sin(j*1.9+k+i)),2.7,C['teal'])
        s.text(cx,969,' / '.join(f'{b:.3f}' for b in bands),17,C['teal'],'middle',600)
    s.text(93,1053,'AA：Log₂Ratio = 0，但 BAF = 0.25 / 0.75',22,C['coral'],weight=700)
    s.text(93,1102,'深度保持中性，等位平衡已明显改变。',21,C['muted'])
    s.text(93,1154,'横轴：四个连续示意区段（边界非真实基因组坐标）',18,C['muted'])
    XP,YP=axes(s,1083,402,399,494,[-.5,0,.5],[0,.1,.2,.3,.4],.5,.4,'Log₂Ratio','|BAF − 0.5|',xmin=-.5)
    placements=[(16,-16),(-5,-35),(16,4),(-20,-23),(-20,-25)]
    for i,(v,(dx,dy)) in enumerate(zip(values,placements)):
        px=XP(v['log2']);py=YP(abs(v['baf_low']-.5));col=C['coral'] if i==2 else C['teal']
        s.circle(px,py,7,col,'white',2)
        s.text(px+dx,py+dy,v['state'],21,col,'end' if dx<0 else 'start',700)
    s.line(XP(0),YP(.02),XP(0),YP(.23),C['coral'],1.5,dash='5 5')
    s.text(1032,1015,'AA 与 AB 的深度相同',22,C['coral'],weight=700)
    s.text(1032,1061,'AAA 与 AAB 的总剂量相同',21,C['teal'])
    s.text(1032,1105,'BAF 偏移分别为 0.30 与 0.10',19,C['muted'])
    s.text(1032,1153,'相图点为理论中心，无置信区间',18,C['muted'])
    s.text(62,1250,'Cobs = p·Ct + (1−p)·2',23,weight=600)
    s.text(555,1250,'r = log₂(Cobs / 2)',23,weight=600)
    s.text(969,1250,'BAF = [p·b + (1−p)·1] / Cobs',23,weight=600)
    s.foot('散点的确定性微扰仅用于显示点带；相对归一化、整体倍性改变和样本混合均需另行建模，不能直接套用 CN = 2×2ʳ。')
    s.save()


def pav_relationship(SVG,C,axes):
    s=SVG('05-sv-cnv-pav-relationship.svg','SV、CNV 与 PAV：结构、剂量和对象有无的三层答案',
          '计数对象固定为“个体基因组任意位置的完整 B 序列”；以下示例均已获得可靠分型',1470)
    s.panel(48,158,1504,644,'A','同一对象，不同投影：个体存在不等于两条单倍型都存在',
            '每组上、下两行表示两条同源染色体；易位示例把上行 B 移到 chr2，B 总剂量不变')
    cases=[('正常','ABCD','ABCD','无',2,'1 / 1'),('杂合缺失','ACD','ABCD','DEL',1,'0 / 1'),
           ('纯合缺失','ACD','ACD','双等位 DEL',0,'0 / 0'),('平衡易位','ACD','ABCD','TRA / BND',2,'1 / 1')]
    for i,(title,top,bottom,sv,cn,hap) in enumerate(cases):
        x=90+i*370
        s.text(x,285,title,24,C['teal'],weight=700)
        chain(s,x,319,top,C);chain(s,x,373,bottom,C)
        if i==3:
            s.text(x,456,'chr2：',18,C['muted']);block(s,x+100,431,'B',C['teal'])
        else:s.text(x,456,'对象 B：两条同源染色体合计',17,C['muted'])
        for yy,key,val,col in [(516,'SV',sv,C['blue']),(574,'CN',str(cn),C['ink']),
                              (632,'个体 PAV',str(int(cn>0)),C['coral'] if cn==0 else C['teal']),
                              (690,'单倍型 PAV',hap,C['blue'])]:
            s.text(x,yy,key,18,C['muted']);s.text(x+255,yy,val,22,col,'end',700)
    s.text(89,760,'P(C) = 0（C=0），1（C≥1）：CN=1、2、5 都折叠成个体 PAV=1，剂量信息随之丢失。',22,weight=600)
    s.panel(48,828,824,526,'B','群体 PAV 矩阵：必须保留第三态',
            '合成基因 × 样本矩阵；NA 表示证据不足，不是生物学缺失')
    matrix=[['1','1','0','NA'],['1','NA','1','1'],['0','1','NA','0'],['1','0','1','NA']]
    colors={'1':C['teal'],'0':C['coral'],'NA':'#758794'}
    for j in range(4):s.text(315+j*134,967,f'样本 {j+1}',20,C['muted'],'middle')
    for i,row in enumerate(matrix):
        y=998+i*73;s.text(91,y+36,f'基因 {chr(65+i)}',21,weight=600)
        for j,val in enumerate(row):
            x=265+j*134;s.rect(x,y,100,53,colors[val],r=8)
            if val=='NA':
                for k in range(4):s.line(x+8+k*22,y+4,x+30+k*22,y+49,'#B7C3CC',1)
            s.text(x+50,y+36,val,23,'white','middle',700)
    for j,(val,lab) in enumerate([('1','存在'),('0','真实缺失'),('NA','无法判定')]):
        x=91+j*254;s.rect(x,1305,26,21,colors[val],r=4);s.text(x+38,1325,lab,19,colors[val],weight=600)
    s.panel(898,828,654,526,'C','对象定义与证据门槛',
            '先定义对象，再判断是否存在')
    for j,(a,b) in enumerate([('易位后：任意位置完整 B = 1','原共线性位置的 B 可为 0'),
                             ('仅残留一个外显子 ≠ 完整基因','覆盖存在不能证明编码区完整'),
                             ('0× / 组装缺口 / 旁系折叠','缺乏充分证据 → NA / Unknown')]):
        yy=986+j*106;s.text(930,yy,a,21,C['teal'] if j<2 else C['muted'],weight=600)
        s.text(930,yy+39,b,20,C['muted'])
    s.rect(927,1263,594,61,'#F6ECE7',r=10)
    s.text(1224,1302,'禁止把 NA 强行填成 0',25,C['coral'],'middle',700)
    s.foot('完整序列存在不等同于功能已验证；单倍型 PAV 需要可靠分相。矩阵 0 的判定须有足以排除技术盲区的证据。')
    s.save()


def build_structural_figures(SVG,C,axes):
    for fn in (sv_evidence,bnd_brackets,cnv_baf,pav_relationship):
        fn(SVG,C,axes)
