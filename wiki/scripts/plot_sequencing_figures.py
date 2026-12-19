#!/usr/bin/env python3
"""Rebuild twenty-eight sequencing teaching figures; Python >=3.10, standard library only.
Run from anywhere: python scripts/plot_sequencing_figures.py
All plots are analytic teaching models, not experimental data or platform benchmarks.
Coordinates are SVG px; native text is retained and XML-escaped by ElementTree.
"""
from pathlib import Path
import math, json, hashlib
import xml.etree.ElementTree as E

OUT=Path(__file__).resolve().parents[1]/'01-测序技术与基因组变异/assets'
NS='http://www.w3.org/2000/svg'
E.register_namespace('',NS)
C={'ink':'#25384B','muted':'#596B79','teal':'#287F80','blue':'#527DA6','coral':'#BE6F60','gold':'#AA853D','purple':'#86739B','grid':'#DFE7EC','pale':'#F4F7F8','green':'#448B77'}
BASE=dict(A=C['green'],C=C['blue'],G=C['ink'],T=C['coral'])
FONT='Source Han Sans CN, Noto Sans SC, Noto Sans CJK SC, Microsoft YaHei, sans-serif'
manifest=[]
class SVG:
 def __init__(self,name,title,subtitle,h=1000):
  self.name=name; self.w=1600; self.h=h; self.i=0; self.g=0
  self.root=E.Element('svg',dict(xmlns=NS,width='1600',height=str(h),viewBox=f'0 0 1600 {h}',role='img',**{'aria-labelledby':'title desc'}))
  E.SubElement(self.root,'title',id='title').text=title
  E.SubElement(self.root,'desc',id='desc').text=subtitle+'。教学示意；曲线按图中公式计算，非实测数据；分子结构不按比例。'
  defs=E.SubElement(self.root,'defs')
  for id,col in [('arrow',C['muted']),('arrTeal',C['teal']),('arrCoral',C['coral'])]:
   m=E.SubElement(defs,'marker',id=id,viewBox='0 0 10 10',refX='8',refY='5',markerWidth='6',markerHeight='6',orient='auto-start-reverse')
   E.SubElement(m,'path',d='M 1 1 L 9 5 L 1 9 Z',fill=col)
  g=E.SubElement(defs,'linearGradient',id='metal',x1='0',x2='1',y1='0',y2='0')
  for pos,col in [('0%','#D7E1E9'),('45%','#F1F5F7'),('100%','#B1C2D0')]: E.SubElement(g,'stop',offset=pos,**{'stop-color':col})
  g=E.SubElement(defs,'linearGradient',id='light',x1='0',x2='0',y1='1',y2='0')
  for pos,op in [('0%','0.7'),('100%','0')]: E.SubElement(g,'stop',offset=pos,**{'stop-color':'#76C9C0','stop-opacity':op})
  self.rect(0,0,1600,h,'#FFFFFF',r=0)
  self.rect(48,37,5,63,C['teal'],r=2)
  self.text(73,65,title,32,weight=700)
  self.text(74,103,subtitle,18,C['muted'])
  self.line(48,128,1552,128,C['grid'])
 def el(self,tag,**a):
  self.g+=1;a.setdefault('id',f'g{self.g}')
  return E.SubElement(self.root,tag,{k.replace('_','-'):str(v) for k,v in a.items() if v is not None})
 def text(self,x,y,t,size=20,col=None,anchor='start',weight=400):
  self.i+=1
  e=self.el('text',id=f't{self.i}',x=x,y=y,fill=col or C['ink'],font_size=size,font_family=FONT,text_anchor=anchor,font_weight=weight)
  e.text=str(t); return e
 def rect(self,x,y,w,h,fill=C['pale'],stroke=None,r=14,**kw): return self.el('rect',x=x,y=y,width=w,height=h,rx=r,fill=fill,stroke=stroke,**kw)
 def line(self,x,y,u,v,col=None,sw=1.5,dash=None,arrow=False): return self.el('line',x1=x,y1=y,x2=u,y2=v,stroke=col or C['grid'],stroke_width=sw,stroke_dasharray=dash,marker_end='url(#arrow)' if arrow else None)
 def path(self,d,col=None,sw=3,fill='none',**kw): return self.el('path',d=d,stroke=col or C['teal'],stroke_width=sw,fill=fill,stroke_linecap='round',stroke_linejoin='round',**kw)
 def poly(self,pts,col,sw=3,**kw): return self.path('M '+' L '.join(f'{x:.3f},{y:.3f}' for x,y in pts),col,sw,**kw)
 def circle(self,x,y,r,col,stroke=None,sw=1.5): return self.el('circle',cx=x,cy=y,r=r,fill=col,stroke=stroke,stroke_width=sw)
 def panel(self,x,y,w,h,letter,title,sub=None):
  self.rect(x,y+4,w,h,'#ECF1F3',r=19); self.rect(x,y,w,h,'#FAFCFC',C['grid'],19)
  self.rect(x+22,y+22,34,34,C['ink'],r=9); self.text(x+39,y+47,letter,21,'white','middle',700)
  self.text(x+72,y+47,title,23,weight=700)
  if sub:self.text(x+24,y+82,sub,17,C['muted'])
 def foot(self,t):
  self.line(48,self.h-68,1552,self.h-68,C['grid']); self.text(54,self.h-34,t,17,C['muted'])
 def save(self):
  E.indent(self.root,space='  ')
  data=E.tostring(self.root,encoding='utf-8',xml_declaration=True)
  p=OUT/self.name;p.write_bytes(data);E.parse(p)
  manifest.append(dict(file=self.name,width=self.w,height=self.h,text_elements=self.i,sha256=hashlib.sha256(data).hexdigest()))

def axes(s,x,y,w,h,xvals,yvals,xmax,ymax,xlabel,ylabel,xmin=0,ymin=0):
 s.text(x,y-26,ylabel,18,C['muted'])
 for v in yvals:
  yy=y+h-h*(v-ymin)/(ymax-ymin);s.line(x,yy,x+w,yy);s.text(x-15,yy+6,str(v),17,C['muted'],'end')
 for v in xvals:
  xx=x+w*(v-xmin)/(xmax-xmin);s.line(xx,y+h,xx,y+h+6,C['muted']);s.text(xx,y+h+30,str(v),17,C['muted'],'middle')
 s.line(x,y,x,y+h,C['muted']);s.line(x,y+h,x+w,y+h,C['muted'])
 s.text(x+w/2,y+h+65,xlabel,18,C['muted'],'middle')
 return lambda a:x+w*(a-xmin)/(xmax-xmin),lambda b:y+h-h*(b-ymin)/(ymax-ymin)

def dna(s,x,y,n=12,step=17):
 for j in range(n):
  xx=x+j*step;dy=10*math.sin(j*.65)
  s.line(xx,y+dy,xx,y+27-dy,'#A9B9C6',2)
 for offset,col in [(0,C['teal']),(27,C['blue'])]:
  s.poly([(x+j*step/8,y+offset+(1 if offset==0 else -1)*10*math.sin(j*.65/8)) for j in range((n-1)*8+1)],col,3)

def sanger():
 s=SVG('01-sanger-indel-chromatogram.svg','Sanger 峰图：局部双峰，还是连续套峰？','相同片段长度在同一位置抵达检测窗；缺失使两条等位链从变异处持续错位',1120)
 for i,b in enumerate('ACGT'):
  x=1210+i*83;s.line(x,159,x+23,159,BASE[b],4);s.text(x+32,166,b,20,BASE[b],weight=700)
 panels=[('A','纯合参考','ACGTTACG','单峰：长度阶梯完全同步'),('B','第 5 位杂合 SNV','ACGTCACG','第 5 位 T/C 双峰；第 6 位恢复单峰'),('C','第 5 位杂合 1 bp 缺失','ACGTACG','第 5–7 位连续套峰；末端仅画已知序列')]
 xs=[390+i*140 for i in range(8)]
 for k,(letter,title,seq,note) in enumerate(panels):
  top=190+k*213;s.panel(48,top,1504,193,letter,title)
  s.text(73,top+90,note if k==0 else ('单点替换不改变后续相位' if k==1 else 'ACGTTACG / ACGTACG'),17,C['muted'])
  if k:
   s.rect(xs[4]-39,top+18,(72 if k==1 else 500),131,'#F8EDE8',r=9)
  by=top+138
  for i,x in enumerate(xs):
   s.line(x,top+60,x,by,'#E5EBEE',1,dash='2 5')
   b='ACGTTACG'[i];b2=seq[i] if i<len(seq) else '—';lb=b if b==b2 else b+'/'+b2
   s.text(x,top+48,lb,19,BASE[b] if b==b2 else C['coral'],'middle',700)
   s.text(x,by+28,str(i+1),16,C['muted'],'middle')
  for b in 'ACGT':
   pts=[]
   for j in range(900):
    x=337+j*1.28; val=0
    for i,cx in enumerate(xs):
     amp=(.5*('ACGTTACG'[i]==b)+.5*(i<len(seq) and seq[i]==b))*71
     # Slight channel-specific peak widths expose coincident heterozygous dyes.
     sigma={'A':12.3,'C':11.4,'G':13.0,'T':14.4}[b]
     offset={'A':-1.0,'C':-1.4,'G':0.7,'T':1.4}[b]
     val+=amp*math.exp(-.5*((x-cx-offset)/sigma)**2)
    pts.append((x,by-val-0.45*math.sin(j*.27)))
   s.poly(pts,BASE[b],2.6)
  s.text(73,top+153,'荧光强度（示意）',15,C['muted'])
 s.text(73,866,'缺失后的迁移对齐',22,weight=700)
 s.text(73,897,'按新生片段长度对齐',17,C['muted'])
 for r,(label,seq) in enumerate([('正常等位','ACGTTACG'),('缺失等位','ACGTACG—')]):
  y=939+r*43;s.text(73,y+7,label,19)
  for i,b in enumerate(seq):
   s.rect(xs[i]-27,y-24,54,35,'#E8F1F1' if i<4 else '#F8EDE8',r=7);s.text(xs[i],y+2,b,21,BASE.get(b,C['muted']),'middle',700)
 s.text(1120,1032,'→ 片段长度 / 迁移时间',17,C['muted'])
 s.foot('等位权重各 1/2；高斯峰形为合成教学信号，峰高不用于定量等位比例；— 表示所给片段已结束。');s.save()

def phasing():
 s=SVG('01-illumina-phasing-decay.svg','Illumina SBS：同步群体如何逐轮衰减','每轮以比例 f 脱离同步群体的简化模型：P(sync at c) = (1 − f)ᶜ',1000)
 s.panel(48,158,850,730,'A','同步模板占比','理想模型不允许已脱同步模板返回同步群体')
 X,Y=axes(s,128,310,695,385,[0,50,100,150,200,250,300],[0,20,40,60,80,100],300,100,'循环数 c','仍完全同步的模板（%）')
 for i,(f,col) in enumerate([(.002,C['teal']),(.005,C['blue']),(.01,C['coral'])]):
  s.poly([(X(c),Y(100*(1-f)**c)) for c in range(301)],col,3.5,stroke_dasharray=[None,'9 4','3 5'][i])
  xx=154+i*228;s.line(xx,261,xx+25,261,col,4);s.text(xx+35,267,f'f = {f*100:.1f}%',19,col)
  for c in [150,300]:s.circle(X(c),Y(100*(1-f)**c),5,col,'white',2)
 s.line(X(150),310,X(150),695,C['muted'],1.3,dash='5 5')
 s.text(112,804,'循环',17,C['muted']);s.text(280,804,'f = 0.2%',17,C['teal']);s.text(480,804,'f = 0.5%',17,C['blue']);s.text(680,804,'f = 1.0%',17,C['coral'])
 for r,c in enumerate([150,300]):
  y=838+r*31;s.text(112,y,str(c),18)
  for j,f in enumerate([.002,.005,.01]):s.text(280+j*200,y,f'{100*(1-f)**c:.1f}%',19,weight=600)
 s.panel(924,158,628,730,'B','同一簇，三个延伸位置','相邻位置的模板群体共同贡献本轮光信号')
 for r,(title,pos,col) in enumerate([('主同步群',5,C['teal']),('滞后 Phasing',4,C['blue']),('提前 Pre-phasing',6,C['coral'])]):
  y=316+r*151;s.text(956,y-28,title,21,col,weight=700);s.text(1518,y-28,['第 c 位','第 c − 1 位','第 c + 1 位'][r],18,C['muted'],'end')
  s.line(968,y+30,1507,y+30,'#C7D4DC',2)
  for i,b in enumerate('ACGTACGT'):
   x=978+i*72;s.rect(x,y,49,49,col if i<=pos else '#EDF1F3',r=9)
   s.text(x+24,y+33,b,22,'white' if i<=pos else '#9EAEB9','middle',600)
   if i==pos:s.circle(x+25,y+69,7,col)
 s.line(1040,762,1440,762,C['muted'],1.6,arrow=True)
 s.text(1238,803,'I(c) = 同步信号 + 前后位串扰',22,C['ink'],'middle',600)
 s.text(1238,847,'簇内混合信号使尾端解码更困难',18,C['muted'],'middle')
 s.foot('曲线为同步比例模型，不能直接换算为 FASTQ Q 值；真实 basecaller 会校正相位串扰。');s.save()

def bridge():
 s=SVG('01-bridge-pcr-vs-rca.svg','桥式 PCR 与 RCA：错误会不会成为下一代模板？','两条路线都放大光学信号；扩增误差的传播取决于子代产物是否继续充当模板',1040)
 s.panel(48,158,740,765,'A','桥式 PCR｜指数复制','表面固定 → 弯折成桥 → 延伸、变性 → 原位扩增')
 s.panel(812,158,740,765,'B','滚环扩增 RCA｜线性串联','同一单链环反复被抄写 → 串联长链 → 折叠成 DNB')
 s.rect(88,407,660,25,'url(#metal)',r=3)
 for x in range(108,733,43):s.line(x,406,x,383,C['blue'],3)
 s.path('M 190 405 C 175 280 350 280 338 405',C['teal'],5)
 s.path('M 200 405 C 187 293 338 293 328 405',C['blue'],3)
 for j in range(12):
  a=math.pi*j/11;s.line(264-71*math.cos(a),405-99*math.sin(a),264-61*math.cos(a),405-89*math.sin(a),'#AABCC8',2)
 s.text(415,326,'桥式弯折',21,C['teal'],weight=700);s.text(415,362,'新链也可成为模板',18,C['muted']);s.text(418,421,'流动槽表面',17,C['muted'])
 s.text(87,481,'第 1 轮错误 → 右侧子树继承',20,weight=600)
 levels=[]
 for lev in range(4):
  n=2**lev;row=[(126+(j+.5)*590/n,532+lev*76) for j in range(n)]
  if lev:
   for j,(x,y) in enumerate(row):
    px,py=levels[-1][j//2];s.line(px,py,x,y,C['coral'] if j>=n/2 else C['teal'],2.4)
  for j,(x,y) in enumerate(row):
   error=lev>0 and j>=n/2;s.circle(x,y,9,C['coral'] if error else C['teal'],'white',2)
   if error:s.text(x,y+5,'×',13,'white','middle',700)
  levels.append(row)
 s.rect(86,811,664,76,'#F7EDE9',r=12);s.text(108,842,'4 / 8 = 50%',26,C['coral'],weight=700);s.text(108,871,'理想平衡二叉树中，第 1 轮单次错误持续被继承',17,C['muted'])
 # circular template and outgoing concatemer
 s.circle(951,338,56,'none',C['teal'],5)
 for i in range(20):
  a=i*math.tau/20;s.line(951+49*math.cos(a),338+49*math.sin(a),951+61*math.cos(a),338+61*math.sin(a),'#91B9B6',2)
 s.circle(1005,352,21,C['blue']);s.text(1046,307,'单链环模板',20,C['teal'],weight=700);s.text(1046,341,'聚合酶持续绕环',18,C['muted'])
 s.path('M 997 368 C 1035 415 1118 365 1154 409 C 1184 446 1253 380 1289 414',C['teal'],4)
 s.text(1303,359,'DNB',20,C['teal'],weight=700)
 for k in range(12):
  pts=[(1409+(54-2*k)*math.sin(t*.18+k*.8),410+(45-1.5*k)*math.cos(t*.23+k)) for t in range(60)]
  s.poly(pts,C['blue'] if k%3==0 else C['teal'],1.5,opacity='.65')
 s.line(1290,411,1335,411,C['muted'],1.8,arrow=True)
 s.text(850,481,'第 2 圈错误 → 仅留在对应串联单元',20,weight=600)
 s.line(867,590,1500,590,C['teal'],3)
 for i in range(8):
  x=861+i*80;col=C['coral'] if i==1 else C['teal'];s.rect(x,553,66,75,'#F7EDE9' if i==1 else '#E9F2F0',col,9)
  s.text(x+33,582,str(i+1),20,col,'middle',700);s.text(x+33,610,'×' if i==1 else '✓',20,col,'middle')
 s.text(1184,674,'每个单元均由原始环复制，产物不互为模板',19,C['muted'],'middle')
 s.text(1184,728,'1 个环 → 1 条串联链 → 1 个 DNB',23,C['teal'],'middle',600)
 s.rect(850,811,664,76,'#EAF3F1',r=12);s.text(873,842,'错误占比 = 1 / N',26,C['teal'],weight=700);s.text(873,871,'N 为串联拷贝数；环化前已有错误仍会被全部复制',17,C['muted'])
 s.foot('分子结构与二叉树均为机制示意；PCR 的 50% 为理想化例子，真实比例随扩增动力学改变。');s.save()

def ion():
 s=SVG('01-ion-torrent-homopolymer-bayes.svg','Ion Torrent：从连续信号推断同聚物长度','固定观测 S = 2.6；仅比较 n = 2 与 n = 3，信号模型 S | n ∼ N(n, σ²)',1000)
 s.panel(48,158,790,730,'A','信号分布重叠带来长度不确定性','基准模型 σ = 0.4；两种长度具有相等先验概率')
 X,Y=axes(s,127,318,635,380,[1,1.5,2,2.5,3,3.5,4],[0,.25,.5,.75,1],4,1.05,'归一化离子信号 S','似然密度 p(S | n)',xmin=1)
 for mu,col in [(2,C['blue']),(3,C['coral'])]:
  pts=[(X(1+j*3/500),Y(math.exp(-.5*((1+j*3/500-mu)/.4)**2)/(.4*math.sqrt(2*math.pi)))) for j in range(501)]
  s.poly([(X(1),Y(0))]+pts+[(X(4),Y(0))],col,0,fill=col,opacity='.12');s.poly(pts,col,3.4)
 s.text(X(2),300,'n = 2',21,C['blue'],'middle',700);s.text(X(3),300,'n = 3',21,C['coral'],'middle',700)
 s.line(X(2.5),318,X(2.5),698,C['muted'],1.5,dash='6 5')
 s.line(X(2.6),342,X(2.6),698,C['gold'],2.2)
 s.text(490,789,'S* = 2.5',18,C['muted'],'end');s.text(553,789,'S = 2.6',18,C['gold'])
 s.text(104,838,'等先验后验：P(2 | S) = 34.9%   /   P(3 | S) = 65.1%',21,weight=600)
 s.panel(864,158,688,730,'B','噪声与先验改变后验判断','观测 S = 2.6 不变；条形长度表示两候选的后验概率')
 s.rect(904,268,19,15,C['blue'],r=3);s.text(934,283,'n = 2',18,C['blue']);s.rect(1060,268,19,15,C['coral'],r=3);s.text(1090,283,'n = 3',18,C['coral'])
 for i,(sig,prior) in enumerate([(.2,.5),(.4,.5),(.8,.5),(.4,.8)]):
  y=351+i*111
  p3=(1-prior)*math.exp(-.16/(2*sig**2));p2=prior*math.exp(-.36/(2*sig**2));p3/=p2+p3;p2=1-p3
  s.text(901,y,f'σ = {sig:.1f}  ·  '+('等先验' if prior==.5 else 'P(2) = 0.8，P(3) = 0.2'),20,weight=600)
  s.rect(901,y+18,610*p2,35,C['blue'],r=0);s.rect(901+610*p2,y+18,610*p3,35,C['coral'],r=0)
  # small component value is placed above/below, never inside a narrow segment
  s.text(901,y+80,f'{p2*100:.1f}%',18,C['blue']);s.text(1511,y+80,f'{p3*100:.1f}%',18,C['coral'],'end')
 s.text(903,844,'强先验使边界移至 S* ≈ 2.72，判别反转为 n = 2',19,C['muted'])
 s.foot('二候选高斯教学模型；真实同聚物信号还受非线性、饱和、残留与延伸不同步影响。');s.save()

def pacbio():
 s=SVG('02-pacbio-zmw-hifi-consensus.svg','PacBio HiFi：单分子脉冲如何变成高精度共识','ZMW 限制激发体积；SMRTbell 允许同一分子正反链重复遍历，形成环形共识',1100)
 s.panel(48,158,758,835,'A','ZMW 与同分子共识','结构不按比例；20–30 nm 表示孔底激发区的典型高度')
 # metal walls / silica / illumination
 s.rect(92,332,118,205,'url(#metal)',r=5);s.rect(392,332,118,205,'url(#metal)',r=5)
 s.rect(92,537,418,27,'#DDECF1',r=3);s.rect(210,475,182,62,'url(#light)',r=0)
 s.path('M 258 628 L 300 559 L 342 628',None,0,'url(#light)')
 s.line(300,621,300,565,C['teal'],3,arrow=True);s.text(107,614,'底部激光',18,C['teal'])
 # closed dumbbell near bottom, polymerase
 s.path('M 259 485 L 343 485 C 374 464 376 522 343 506 L 259 506 C 226 525 227 464 259 485',C['teal'],3)
 for x in range(260,344,12):s.line(x,486,x,505,'#90B0B7',1.5)
 s.el('ellipse',cx=301,cy=520,rx=29,ry=15,fill=C['blue']);s.text(553,527,'孔底单聚合酶',18,C['blue']);s.line(332,521,538,521,C['blue'],1.5)
 s.text(553,477,'SMRTbell',21,C['teal'],weight=700);s.line(367,490,538,470,C['teal'],1.2)
 s.text(553,398,'金属包层',18,C['muted']);s.line(509,391,540,391,C['muted'])
 s.line(228,477,228,533,C['gold'],1.5);s.text(553,574,'20–30 nm 激发区',18,C['gold']);s.line(391,504,537,568,C['gold'],1.3)
 # free nucleotide labelled phosphate chain
 for x,y,col in [(257,372,C['coral']),(333,409,C['gold']),(281,442,C['purple'])]:
  s.circle(x,y,6,col)
  for j in range(3):s.circle(x+11+j*8,y,2.5,'#9FAFBC')
 s.text(92,284,'磷酸末端标记 dNTP',19,C['muted']);s.text(553,322,'掺入后标记离去',18,C['muted']);s.path('M 337 489 Q 380 433 430 439',C['coral'],2,marker_end='url(#arrCoral)')
 # pulse plot
 s.text(92,675,'连续荧光脉冲',19,weight=600);s.line(92,742,752,742,C['muted'],1.2)
 for i,(x,b) in enumerate([(122,'A'),(195,'C'),(289,'G'),(353,'T'),(476,'A'),(551,'G'),(655,'C')]):
  s.path(f'M {x} 742 L {x} 710 Q {x+7} 700 {x+14} 710 L {x+14} 742',BASE[b],2.5)
 s.text(751,775,'时间 →',16,C['muted'],'end')
 for i,(lab,sub) in enumerate([('Polymerase Read','含接头的连续总轨迹'),('Subreads','切接头；正反向遍历'),('HiFi Read','同一分子的 1 条共识')]):
  x=83+i*239;s.rect(x,812,217,114,'#EAF2F2' if i==2 else '#EDF2F5',r=12)
  s.text(x+108,847,lab,20,C['teal'] if i==2 else C['ink'],'middle',700);s.text(x+108,882,sub,16,C['muted'],'middle')
  if i<2:s.line(x+219,867,x+235,867,C['muted'],1.6,arrow=True)
  if i==0:
   for j in range(5):s.rect(x+24+j*34,900,29,7,C['gold'] if j%2 else C['blue'],r=2)
  elif i==1:
   for j in range(3):s.line(x+44 if j%2==0 else x+173,897+j*9,x+173 if j%2==0 else x+44,897+j*9,C['blue'],1.8,arrow=True)
  else:s.line(x+35,907,x+182,907,C['teal'],5)
 s.text(427,967,'多次遍历提高分子内保真度，不增加独立分子数',18,C['muted'],'middle')
 s.panel(832,158,720,835,'B','独立多数票的理想降噪曲线','P(error) = Σ C(N,k) pᵏ(1−p)ᴺ⁻ᵏ；k > N/2')
 X,Y=axes(s,916,329,558,442,[1,3,5,7,9,11],[0,10,20,30,40,50,60],11,60,'独立遍历次数 N（奇数）','共识 Phred Q = −10 log₁₀ P(error)',xmin=1)
 s.line(916,Y(30),1474,Y(30),C['gold'],1.7,dash='6 5');s.text(974,Y(30)-15,'Q30',19,C['gold'],'end',600)
 ns=[1,3,5,7,9,11]
 for j,(p,col) in enumerate([(.1,C['blue']),(.05,C['teal'])]):
  qs=[-10*math.log10(sum(math.comb(n,k)*p**k*(1-p)**(n-k) for k in range(n//2+1,n+1))) for n in ns]
  s.poly([(X(n),Y(q)) for n,q in zip(ns,qs)],col,3.3,stroke_dasharray='7 4' if j==0 else None)
  for n,q in zip(ns,qs):
   s.circle(X(n),Y(q),5,col,'white',1.8);s.text(X(n),Y(q)+(28 if j==0 else -17),f'{q:.1f}',17,col,'middle',600)
  s.line(940+j*260,269,970+j*260,269,col,3);s.text(980+j*260,276,f'p = {p:.2f}',21,col,weight=600)
 s.text(873,897,'假设：各次遍历独立，且仅作二元多数票判别',18,C['muted']);s.text(873,936,'真实 CCS 利用比对、质量与上下文，表现不等同此曲线',17,C['muted'])
 s.foot('曲线由二项尾概率逐点计算；系统性上下文误差会限制共识收益。单分子多 passes ≠ 多倍基因组覆盖。');s.save()

def nanopore():
 s=SVG('02-nanopore-squiggle-decoding.svg','Nanopore：从孔道上下文到不等时长的电流轨迹','孔道检测相邻碱基共同形成的电流模式；神经网络联合完成序列识别与时间对齐',1100)
 s.panel(48,158,548,835,'A','单链过孔与双感知区','约 5 nt 上下文为概念示意，非精确孔道尺寸')
 # bilayer heads and tails with interrupted pore
 for x in list(range(85,231,21))+list(range(429,571,21)):
  for y,sgn in [(492,1),(566,-1)]:
   s.circle(x,y,8,'#B9CCCF');s.line(x-3,y+sgn*8,x-5,y+sgn*32,'#B9CCCF',2);s.line(x+3,y+sgn*8,x+5,y+sgn*32,'#B9CCCF',2)
 s.path('M 249 444 C 212 448 226 511 258 529 L 258 631 Q 280 667 303 631 L 303 561 Q 282 545 303 528 L 303 496 Q 286 478 307 461 L 319 437 Z',C['teal'],2,'#D8EAE6')
 s.path('M 410 444 C 447 448 433 511 401 529 L 401 631 Q 379 667 356 631 L 356 561 Q 377 545 356 528 L 356 496 Q 373 478 352 461 L 340 437 Z',C['teal'],2,'#D8EAE6')
 for yy in [484,552]:s.rect(295,yy,70,14,'#E8C9A7',r=5)
 # motor protein lobes
 for x,y,r in [(305,355,35),(345,349,33),(327,382,29)]:s.circle(x,y,r,'#B6CDE0',C['blue'],2)
 s.text(90,318,'马达蛋白',21,C['blue'],weight=700);s.line(195,325,273,350,C['blue'],1.3)
 s.path('M 325 280 C 295 313 351 334 326 370 C 313 395 334 417 327 452 L 327 626 C 304 677 361 691 326 730',C['ink'],2.8)
 for i,b in enumerate('GACTG'):
  yy=469+i*23;s.rect(310,yy,34,21,BASE[b],r=5);s.text(327,yy+16,b,15,'white','middle',600)
 s.text(91,424,'5′ DNA',19,C['muted']);s.text(85,608,'人工双层膜',18,C['muted']);s.line(183,596,218,566,C['muted'])
 s.text(425,470,'感知区 1',16,C['gold']);s.line(370,491,419,477,C['gold'],1.2)
 s.text(425,640,'感知区 2',16,C['gold']);s.line(370,558,420,622,C['gold'],1.2)
 s.text(393,723,'3′',18,C['muted']);s.line(385,355,385,411,C['blue'],2,arrow=True)
 s.text(85,799,'双感知区读取相邻碱基的联合上下文',19,weight=600)
 s.text(85,840,'跨膜电势驱动离子流；阻塞电流反映序列',18,C['muted'])
 s.text(85,894,'同一个 A：AAAAA ≠ GACTG',22,C['teal'],weight=600)
 s.text(85,936,'相同中心碱基不保证相同电流水平',18,C['muted'])
 s.panel(622,158,930,835,'B','Squiggle → 序列与修饰','电流幅度、噪声与修饰偏移均为合成示意，不是校准查找表')
 X,Y=axes(s,710,333,760,280,[0,2,4,6,8,10,12],[60,80,100,120],12,120,'时间 t（ms）','离子电流 I（pA，示意）',ymin=60)
 # Put the current-axis title above the k-mer headers.
 for e in s.root.findall('text'):
  if e.text=='离子电流 I（pA，示意）':e.set('y','273')
 times=[0,1.7,4.2,5.0,8.6,10.0,12];vals=[100,79,112,90,108,84];names=['AAAAA','AAAAC','AAACG','AACGT','ACGTA','CGTAC']
 points=[]
 for k,v in enumerate(vals):
  x1,x2=X(times[k]),X(times[k+1]);s.rect(x1,333,x2-x1,280,'#EDF4F3' if k%2==0 else '#F6F8FA',r=0,opacity='.6')
  s.line(x1,Y(v),x2,Y(v),C['blue'],2)
  s.text((x1+x2)/2,307,names[k],15,C['muted'],'middle',600)
  for j in range(int(times[k]*30),int(times[k+1]*30)):
   t=j/30;vv=v+1.5*math.sin(j*2.3)+.7*math.cos(j*.87);points.append((X(t),Y(vv)))
 s.poly(points,C['teal'],1.7)
 for j,(x,y) in enumerate(points):
  if j%4==0:s.circle(x,y,1.7,C['teal'])
 s.text(707,728,'停留时间不均：采样点数 T 与碱基数 L 无 1:1 对应',20,weight=600)
 s.line(727,752,809,752,C['gold'],2);s.line(727,747,727,757,C['gold']);s.line(809,747,809,757,C['gold']);s.text(831,759,'Dwell time',18,C['gold'])
 s.rect(704,790,778,62,'#E8F0F4',r=12);s.text(1093,829,'Dorado：神经网络 + CTC / CRF 时序解码',23,C['blue'],'middle',600)
 s.line(1093,856,1093,876,C['muted'],1.8,arrow=True)
 for i,b in enumerate('AAAAACGTAC'):
  x=720+i*45;s.rect(x,886,35,39,'#EAF3F0',r=6);s.text(x+17,914,b,23,BASE[b],'middle',700)
 s.text(1205,911,'5mC 修饰偏移',20,C['coral'],weight=600)
 s.text(1205,946,'原始电流 → 修饰模型',17,C['muted'])
 s.line(962,930,962,940,C['coral'],1.5);s.text(962,961,'m',16,C['coral'],'middle',700)
 # local modification signal cue
 s.poly([(1265,772),(1285,772),(1285,753),(1310,753),(1310,772),(1340,772)],C['coral'],2.5)
 s.text(1514,981,'序列与修饰需结合上下文联合解释',16,C['muted'],'end')
 s.foot('示意信号使用确定性正弦噪声；k-mer 标签为滑动窗口。5mC 偏移仅示意，修饰识别需使用适配模型。');s.save()

def spanning():
 s=SVG('02-long-read-spanning-probability.svg','长读长的价值：跨越区间，而不仅是读对碱基','固定 C = 30×；等长读段、均匀随机起点模型：E(Nspan) ≈ C × max(0, 1 − W/R)',1060)
 s.panel(48,158,806,793,'A','完整跨越的期望读段数','线性坐标：W 为目标及必要锚定区的总长度')
 X,Y=axes(s,128,331,652,380,[0,10,20,30,40,50,60],[0,5,10,15,20,25,30],60,30,'目标区间长度 W（kb）','E(Nspan)（条）')
 for i,(r,col,lab) in enumerate([(.15,C['coral'],'Illumina 0.15 kb'),(16,C['blue'],'HiFi 16 kb'),(50,C['teal'],'ONT 50 kb')]):
  s.poly([(X(w),Y(30*max(0,1-w/r))) for w in sorted(set([j*.1 for j in range(601)]+[r]))],col,3.5,stroke_dasharray=['3 4',None,'9 4'][i])
  x=92+i*250;s.line(x,281,x+25,281,col,4);s.text(x+33,287,lab,17,col,weight=600)
 for w,r,lab,col,xx,yy in [(1.2,16,'W = 1.2 kb → 27.75 条',C['blue'],258,390),(20,50,'W = 20 kb → 18.0 条',C['teal'],454,495)]:
  q=30*(1-w/r);s.circle(X(w),Y(q),6,col,'white',2);s.line(X(w)+8,Y(q)+2,xx-8,yy-5,col,1.3);s.text(xx,yy,lab,18,col,weight=600)
 s.text(129,819,'150 bp 曲线在 W = 0.15 kb 即归零',19,C['coral']);s.text(129,859,'HiFi：16 kb 归零；ONT：50 kb 归零',19,C['muted'])
 s.text(129,902,'只讨论单条连续 read；不含双端推断或局部组装',17,C['muted'])
 s.panel(880,158,672,793,'B','同均值，不同长尾','两组各 10 条 read，总量均 100 kb，平均均为 10 kb')
 # ruler 0..20, repeat spanning 2.5..17.5
 x0=1050;scale=22.3
 s.text(916,290,'对齐示意',18,C['muted']);s.rect(x0+2.5*scale,318,15*scale,516,'#F5ECE4',r=4)
 s.text(x0+10*scale,307,'15 kb 重复区',19,C['gold'],'middle',600)
 for v in [0,5,10,15,20]:
  x=x0+v*scale;s.line(x,320,x,834,'#E1DCD6',1,dash='3 5');s.text(x,862,str(v),16,C['muted'],'middle')
 s.text(1498,893,'位置（kb）',16,C['muted'],'end')
 s.text(916,365,'A 组',20,C['blue'],weight=700);s.text(916,397,'10 × 10 kb',16,C['muted'])
 for i in range(10):s.line(x0+5*scale,350+i*17,x0+15*scale,350+i*17,C['blue'],7)
 s.text(916,570,'B 组',20,C['teal'],weight=700);s.text(916,602,'5 × 2 kb',16,C['muted']);s.text(916,632,'5 × 18 kb',16,C['muted'])
 for i in range(5):s.line(x0+9*scale,555+i*19,x0+11*scale,555+i*19,C['blue'],7)
 for i in range(5):s.line(x0+scale,683+i*23,x0+19*scale,683+i*23,C['teal'],7)
 s.text(918,914,'长度满足：A 组 0 条；B 组 5 条',20,weight=600)
 s.foot('右图将读段刻意居中展示长度资格；真实跨越还取决于起点。N50：A = 10 kb、B = 18 kb，仍需结合完整分布。');s.save()

def tradeoff():
 s=SVG('02-sequencing-generations-tradeoff.svg','测序路线选型：读长与准确度之外，还要看信息类型','依据配套正文的典型范围绘制概念地图；同分子原始读出与共识读出的 Q 值需区分',1120)
 # custom log plot with external badge column
 x,y,w,h=144,249,1082,627
 X=lambda r:x+w*(math.log10(r)-2)/(math.log10(200000)-2)
 Y=lambda q:y+h-h*(q-10)/40
 s.text(144,201,'单 read 原始 / 共识准确度（Phred Q）',20,C['muted'])
 for q in [10,20,30,40,50]:
  yy=Y(q);s.line(x,yy,x+w,yy);s.text(123,yy+7,f'Q{q}',18,C['muted'],'end')
 for r,lab in [(100,'100 bp'),(1000,'1 kb'),(10000,'10 kb'),(100000,'100 kb')]:
  xx=X(r);s.line(xx,y,xx,y+h,C['grid'],1);s.text(xx,y+h+31,lab,18,C['muted'],'middle')
 s.line(x,y,x,y+h,C['muted']);s.line(x,y+h,x+w,y+h,C['muted'])
 s.text(686,954,'典型单条有效读长（log₁₀ 坐标）',21,C['muted'],'middle')
 # task sweet spots, dashed regions, direct labels outside regions
 for lo,hi,qlo,qhi,col in [(105,340,29,39,C['blue']),(108,280,40,50,C['purple']),(9000,40000,27,37,C['teal']),(47000,180000,17,24,C['gold'])]:
  s.rect(X(lo),Y(qhi),X(hi)-X(lo),Y(qlo)-Y(qhi),'none',col,10,stroke_dasharray='6 5',stroke_width=1.4)
 # ranges as slim envelopes, representative positions are no measured bubble encoding
 entries=[('Sanger',800,42,600,1000,40,44,C['ink']),('Illumina / DNBSEQ',215,34,150,300,30,40,C['blue']),('Avidity / SBB',150,46,140,160,40,50,C['purple']),('PacBio HiFi',20000,33,15000,25000,30,35,C['teal']),('ONT Simplex',28000,22,10000,50000,20,24,C['coral']),('ONT Duplex',16000,29,10000,30000,28,31,C['blue']),('ONT Ultra-long',90000,20,50000,150000,18,22,C['gold'])]
 for name,r,q,lo,hi,ql,qh,col in entries:
  s.rect(X(lo),Y(qh),X(hi)-X(lo),Y(ql)-Y(qh),col,r=6,opacity='.11')
  s.line(X(lo),Y(q),X(hi),Y(q),col,2.2);s.circle(X(r),Y(q),6,col,'white',2)
 labels=[('Sanger',X(800)+32,Y(42)-21,C['ink']),('Illumina / DNBSEQ',X(150)+5,Y(34)-35,C['blue']),('Avidity / SBB',X(150)+32,Y(46)+6,C['purple']),('PacBio HiFi',X(10000),Y(33)-72,C['teal']),('ONT Simplex',X(10000),Y(22)+58,C['coral']),('ONT Duplex',X(10000)-105,Y(29)+62,C['blue']),('ONT Ultra-long',X(50000)+5,Y(20)+77,C['gold'])]
 for name,xx,yy,col in labels:s.text(xx,yy,name,21,col,weight=700)
 s.text(1258,207,'任务甜蜜点与信息徽章',20,weight=700)
 badges=[(C['blue'],'大队列低成本定型','高通量 · 短读长'),(C['purple'],'超低频 ctDNA','高精读出 + 分子纠错'),(C['teal'],'SV 与单倍型分相','长片段物理联系'),(C['gold'],'T2T 超级重复补洞','超长尾部 · 完整跨越')]
 for i,(col,a,b) in enumerate(badges):
  yy=250+i*163;s.rect(1258,yy,294,137,'#F5F8F9',r=13);s.rect(1258,yy+14,4,108,col,r=2)
  s.text(1278,yy+40,a,20,col,weight=700);s.text(1278,yy+78,b,17,C['muted'])
  s.text(1278,yy+111,['群体 WGS / WES','低错误率 ≠ 检出限','HiFi / ONT 互补','配合高精度骨架'][i],17,C['muted'])
 s.text(145,1005,'范围带表示正文典型区间；圆点为标识锚点，面积不编码通量。超长坐标扩展至 200 kb。',18,C['muted'])
 s.foot('这是教学概览，不是同批样本基准测试；结果随样本、建库、化学与模型而变。任务框不表示仅凭两轴即可保证性能。');s.save()

def umi_collision():
 s=SVG('03-umi-collision-and-duplication.svg','UMI：把扩增读数还原为分子数，也要防止标签碰撞','同一去重上下文内计数；PCR 扩增改变 read 支持度，短随机标签则会合并独立分子',1120)
 s.panel(48,158,706,841,'A','谱系去重：23 条 reads → 2 个分子','两个分子在 PCR 前分别获得标签；扩增倍数可不相同')
 for j,(tag,n,col) in enumerate([('ACGT',20,C['teal']),('TGCA',3,C['blue'])]):
  y=300+j*256
  dna(s,98,y+19,8,15)
  s.rect(93,y-36,115,35,col,r=7);s.text(150,y-11,tag,21,'white','middle',700)
  s.text(243,y-10,'原始分子 '+str(j+1),20,col,weight=600)
  s.line(240,y+40,328,y+40,col,1.8,arrow=True);s.text(279,y+18,'PCR',17,C['muted'],'middle')
  # Each small bar is one read: all 20 / 3 copies are drawn.
  for k in range(n):
   xx=359+(k%5)*57;yy=y-25+(k//5)*27
   s.rect(xx,yy,44,10,col,r=3)
  s.text(493,y+117,f'{n} 条 reads · UMI {tag}',19,col,'middle',600)
  s.line(493,y+139,493,y+173,col,1.5,arrow=True)
  s.rect(366,y+184,255,35,'#E7F0F0' if j==0 else '#E8EFF5',r=8)
  s.text(493,y+209,'合并为 1 个独立分子',19,col,'middle',600)
 s.rect(80,798,642,160,'#F7EFEB',r=13)
 s.text(103,833,'UMI 的 1 bp 错误会制造“假分子”',21,C['coral'],weight=700)
 s.text(103,873,'ACGT（高支持）→ ACGC（1 read）',20,C['coral'])
 s.text(103,913,'按编辑距离 + 支持度校正，再做分子计数',19,C['muted'])
 s.panel(780,158,772,841,'B','标签占用与碰撞饱和','E(U) = M[1 − (1 − 1/M)ⁿ]；M = 4ᴸ')
 # Both axes logarithmic, with a genuinely logarithmic tick placement.
 x,y,w,h=884,358,582,390
 X=lambda n:x+w*math.log10(n)/4
 Y=lambda u:y+h-h*math.log10(u)/4
 s.text(x,y-27,'期望可区分标签数 E(U)（log₁₀）',18,C['muted'])
 for v in [1,10,100,1000,10000]:
  lab=f'{v:,}';xx=X(v);yy=Y(v)
  s.line(x,yy,x+w,yy);s.text(x-15,yy+6,lab,16,C['muted'],'end')
  s.line(xx,y+h,xx,y+h+6,C['muted']);s.text(xx,y+h+31,lab,16,C['muted'],'middle')
 s.line(x,y,x,y+h,C['muted']);s.line(x,y+h,x+w,y+h,C['muted'])
 s.text(x+w/2,y+h+68,'原始分子数 n（log₁₀）',18,C['muted'],'middle')
 s.poly([(X(1),Y(1)),(X(10000),Y(10000))],C['muted'],2,stroke_dasharray='5 5')
 for j,(l,col,dash) in enumerate([(4,C['coral'],None),(6,C['blue'],'9 4'),(8,C['teal'],'3 4')]):
  m=4**l;pts=[]
  for i in range(241):
   n=10**(i/60);u=-m*math.expm1(n*math.log1p(-1/m));pts.append((X(n),Y(u)))
  s.poly(pts,col,3.2,stroke_dasharray=dash)
  xx=817+j*239;s.line(xx,278,xx+25,278,col,3);s.text(xx+33,284,f'L={l} · M={m:,}',17,col,weight=600)
 s.line(1323,318,1350,318,C['muted'],1.8,dash='5 5');s.text(1361,324,'理想 y = n',17,C['muted'])
 for l,n,tx,ty,col in [(4,100,914,482,C['coral']),(8,1000,1162,408,C['teal'])]:
  m=4**l;u=-m*math.expm1(n*math.log1p(-1/m));s.circle(X(n),Y(u),6,col,'white',2)
  s.line(X(n)-7,Y(u)-5,tx+20,ty+12,col,1.3)
  s.text(tx,ty,f'n={n:,} → {u:.1f}',18,col,weight=700)
 for j,(a,b,col) in enumerate([('4 bp · n = 100','82.9 个标签 · 损耗 17.1%',C['coral']),('8 bp · n = 1,000','992.4 个标签 · 损耗 0.76%',C['teal'])]):
  xx=817+j*357;s.rect(xx,849,335,107,'#F0F5F6',r=12)
  s.text(xx+17,881,a,19,col,weight=600);s.text(xx+17,923,b,18,col)
 s.foot('碰撞模型假设标签独立、均匀分配且测序充分；计数范围应限定为同一细胞 / 基因或同一基因组起止坐标。');s.save()


def library_pe():
 s=SVG('03-library-structure-pe-insert.svg','文库的物理长度，决定 PE150 究竟读到了什么','区分平台接头、样本索引、分子标签与目标插入片段；下方面板统一按 bp 比例绘制',1280)
 s.panel(48,158,1504,359,'A','双端文库分子解剖','5′ → 3′ 单链展开示意；各模块不按长度比例，具体结构与读序依试剂和平台而定')
 parts=[('P5',110,C['ink']),('i5',115,C['blue']),('Rd1 SP',170,C['teal']),('UMI / CB',175,C['purple']),('Insert',390,C['teal']),('Rd2 SP',170,C['blue']),('i7',115,C['coral']),('P7',110,C['ink'])]
 x=120;centres={}
 s.text(84,337,'5′',20,weight=600)
 for lab,ww,col in parts:
  s.rect(x,305,ww-6,51,col,r=8);s.text(x+(ww-6)/2,338,lab,21,'white','middle',600);centres[lab]=x+(ww-6)/2;x+=ww
 s.text(1498,337,'3′',20,weight=600)
 s.line(515,285,781,285,C['teal'],2.4,arrow=True);s.text(648,270,'R1 →（可先读取 UMI / CB）',18,C['teal'],'middle',600)
 s.line(1074,390,808,390,C['blue'],2.4,arrow=True);s.text(941,423,'← R2',19,C['blue'],'middle',600)
 for lab in ['i5','i7']:
  xx=centres[lab];s.line(xx-30,391,xx+30,391,C['coral'],2,arrow=True);s.text(xx,425,f'{lab} Index Read',17,C['coral'],'middle')
 s.text(89,474,'SP：测序引物结合位点；CB：细胞条形码。索引箭头仅示意独立读出；i5 方向依机型 / 拆分约定。',18,C['muted'])
 s.panel(48,543,1504,653,'B','PE150 的三种几何关系','每端固定 150 个测序循环；重叠区与接头不增加目标分子的物理长度')
 # Common origin / scale; negative coordinates show R2 read-through into left adapter.
 origin=613;scale=1.9
 for j,(length,headline,detail) in enumerate([(400,'中间 100 bp 未测','R1 + R2 之间仍有缺口'),(200,'中央重叠 100 bp','300 个读出碱基 ≠ 300 bp 分子'),(100,'每端读穿接头 50 bp','接头碱基应识别并去除')]):
  yy=712+j*150;col=C['coral'] if length==100 else C['teal']
  s.text(88,yy,f'Insert = {length} bp',23,weight=700)
  s.text(88,yy+39,headline,21,col,weight=600);s.text(88,yy+72,detail,18,C['muted'])
  end=origin+length*scale
  s.rect(origin-100,yy-8,94,19,'#DCE5EC',r=3);s.rect(end+6,yy-8,94,19,'#DCE5EC',r=3)
  s.rect(origin,yy-8,length*scale,19,'#C8DEDE',r=3)
  if length==400:s.rect(origin+150*scale,yy-8,100*scale,19,'#EBE4D8',r=0)
  if length==200:s.rect(origin+50*scale,yy-8,100*scale,19,'#A1C7C6',r=0)
  # R1 on upper track; R2 on lower track, always 150 bp each.
  for start,stop,dy,c,lab in [(origin,origin+150*scale,33,C['teal'],'R1'),(end,end-150*scale,70,C['blue'],'R2')]:
   if length==100:
    boundary=end if lab=='R1' else origin
    s.line(start,yy+dy,boundary,yy+dy,c,5)
    s.line(boundary,yy+dy,stop,yy+dy,C['coral'],5,arrow=True)
   else:s.line(start,yy+dy,stop,yy+dy,c,5,arrow=True)
   # Track labels stay beyond the longer rightmost trace.
   s.text(max(end,origin+150*scale)+123,yy+dy+6,lab+' 150',18,c,weight=600)
  if length==400:
   s.line(origin+150*scale,yy-30,origin+250*scale,yy-30,C['gold'],1.5)
   s.text(origin+200*scale,yy-43,'未测 100 bp',17,C['gold'],'middle')
  elif length==200:
   s.line(origin+50*scale,yy-30,origin+150*scale,yy-30,C['teal'],1.5)
   s.text(origin+100*scale,yy-43,'重叠 100 bp',17,C['teal'],'middle')
  else:
   s.text(origin-50*scale,yy-27,'50 bp 接头',16,C['coral'],'middle')
   s.text(end+50*scale,yy-27,'50 bp 接头',16,C['coral'],'middle')
 s.foot('下部几何仅计目标 Insert，不含 UMI / CB；若标签占用 R1 循环，目标有效读长需扣除标签长度。图形箭头表示读取方向。');s.save()


def poisson_depth():
 s=SVG('03-poisson-coverage-depth.svg','覆盖深度是一个分布：平均 30×，并非处处 30×','理想均匀随机覆盖服从 Poisson(C)；真实建库与有效分子过滤会引入局部缺失和过离散',1160)
 s.panel(48,158,772,881,'A','理想泊松分布与 ≥10× 广度','P(N=k) = exp(−C) Cᵏ/k!；门槛仅作教学参考')
 X,Y=axes(s,144,369,602,390,[0,10,20,30,40,50,55],[0,.05,.10,.15,.20],55,.20,'位点深度 k（×）','位点概率 P(N=k)')
 s.rect(X(0),369,X(10)-X(0),390,'#F4E9E3',r=0,opacity='.65')
 s.line(X(10),369,X(10),759,C['coral'],1.7,dash='6 5');s.text(X(10)+13,398,'10× 门槛',18,C['coral'])
 for j,(c,col,dash) in enumerate([(5,C['coral'],None),(10,C['blue'],'8 4'),(15,C['teal'],'3 4'),(30,C['ink'],'12 4 3 4')]):
  probs=[math.exp(-c)]
  for k in range(1,56):probs.append(probs[-1]*c/k)
  s.poly([(X(k),Y(p)) for k,p in enumerate(probs)],col,3,stroke_dasharray=dash)
  # Explicit mean labels near each peak, separated from the threshold caption.
  k=c-1;s.text(X(k)+(0 if c!=10 else 28),Y(probs[k])-18,f'{c}×',20,col,'middle',700)
  tail=100*(1-sum(probs[:10]));xx=91+(j%2)*356;yy=886+(j//2)*82
  s.line(xx,yy-8,xx+27,yy-8,col,3,dash=dash)
  value=f'{tail:.3f}%' if c==30 else f'{tail:.1f}%'
  s.text(xx+39,yy,f'C={c}×：≥10× 占 {value}',19,col,weight=600)
 s.text(91,278,'同一平均深度下，各位点仍有抽样波动',20,weight=600)
 s.text(91,312,'C=10×：只有 54.2% 位点达到 ≥10×',19,C['blue'])
 s.panel(846,158,706,881,'B','理想模型与过离散示意','同均值 30×：窄峰对比零覆盖盲区与更宽长尾')
 # A transparent synthetic mixture, not measured data: 6% structural zeros,
 # 94% negative binomial(r=8, mean=30/.94). Total mean remains exactly 30.
 r=8;mu=30/.94;p=r/(r+mu)
 ideal=[math.exp(-30)];broad=[p**r]
 for k in range(1,101):
  ideal.append(ideal[-1]*30/k);broad.append(broad[-1]*(k-1+r)/k*(1-p))
 broad=[.94*v+(.06 if k==0 else 0) for k,v in enumerate(broad)]
 X2,Y2=axes(s,938,369,531,390,[0,20,40,60,80,100],[0,.02,.04,.06,.08],100,.08,'有效位点深度（×）','概率（合成分布示意）')
 s.poly([(X2(k),Y2(v)) for k,v in enumerate(ideal)],C['teal'],3)
 s.poly([(X2(k),Y2(v)) for k,v in enumerate(broad)],C['coral'],3,stroke_dasharray='7 4')
 for yy,col,lab,dash in [(278,C['teal'],'均匀随机：Poisson(30)',None),(319,C['coral'],'过离散：零膨胀负二项混合','7 4')]:
  s.line(889,yy-7,919,yy-7,col,3,dash=dash);s.text(930,yy,lab,19,col,weight=600)
 s.text(960,450,'零覆盖盲区',18,C['coral']);s.line(956,461,X2(0)+5,Y2(broad[0])+7,C['coral'],1.3)
 s.text(1258,663,'更宽长尾',18,C['coral']);s.line(1320,674,X2(77),Y2(broad[77])-7,C['coral'],1.3)
 for j,(a,b) in enumerate([('GC 极端区','建库效率下降 → 局部脱落'),('重复序列','低 MAPQ 过滤 → 有效覆盖减少'),('PCR 重复','read 数偏高 → 独立分子深度较低')]):
  yy=864+j*55;s.text(886,yy,a,19,C['ink'],weight=700);s.text(1022,yy,b,18,C['muted'])
 s.foot('右图为合成示意：6% 结构零 + 94% NB(r=8, μ=30/0.94)，总体均值 30×；非实测拟合。≥10× 并不保证分型可靠。');s.save()


def qc_gallery():
 s=SVG('03-qc-diagnostics-gallery.svg','QC 诊断画廊：先解释信号，再决定如何清洗','FastQC / fastp / NanoPlot 的六类概念图；所有轨迹与散点均为合成教学示例',1440)
 # 2 rows × 3 columns, with identical plotting rectangles and generous note lanes.
 cards=[('A','位置质量：滑坡与断崖','物理 / 正常；断崖需处理',C['blue']),('B','双色化学的 Poly-G 尾','需处理 / 化学伪影',C['coral']),('C','RNA-seq 首端碱基偏好','正常设计 / 切忌盲切',C['teal']),('D','接头含量沿位置攀升','需处理 / 短片段读穿',C['coral']),('E','GC 分布的第二峰','污染预警 / 结合设计',C['coral']),('F','长读长：长度与质量','物理 / 分布；按目标过滤',C['blue'])]
 for i,(letter,title,badge,col) in enumerate(cards):
  x=48+(i%3)*510;y=158+(i//3)*584
  s.panel(x,y,484,556,letter,title)
  s.rect(x+22,y+69,440,37,'#EAF2F0' if col==C['teal'] else '#EEF2F5' if col==C['blue'] else '#F6ECE8',r=8)
  s.text(x+37,y+95,badge,18,col,weight=600)
  # Tiny charts use the same native typography and axes as the larger figures.
  ax=x+72;ay=y+180;ww=365;hh=225
  if i in [0,1,3]:
   ymax=40 if i==0 else 100 if i==1 else 60
   ylabel='Phred Q' if i==0 else '碱基占比（%）' if i==1 else '接头比例（%）'
   X,Y=axes(s,ax,ay,ww,hh,[1,50,100,150],[0,ymax/2,ymax],150,ymax,'读段位置（bp）',ylabel,xmin=1)
   if i==0:
    s.poly([(X(k),Y(36-10*(k/150)**1.4)) for k in range(1,151)],C['teal'],3)
    s.poly([(X(k),Y(35-.03*k if k<50 else 12-5*(k-50)/100)) for k in range(1,151)],C['coral'],3,stroke_dasharray='6 4')
    s.line(X(50),ay,X(50),ay+hh,C['muted'],1,dash='3 5')
    s.text(x+27,y+128,'实线：温和滑坡',17,C['teal']);s.text(x+246,y+128,'虚线：50 bp 断崖',17,C['coral'])
    notes=['温和下降：结合 R1 / R2 与循环解释。','早期断崖：回查运行，再评估剪切。']
   elif i==1:
    s.poly([(X(k),Y(25+65/(1+math.exp(-(k-117)/6)))) for k in range(1,151)],C['coral'],3)
    # High base quality is an annotation rather than a misleading dual axis.
    s.text(x+28,y+128,'末端 G 占比 ↑；同期 Q 仍可 ≥30',18,C['coral'])
    s.line(X(112),ay+17,X(149),ay+17,C['blue'],2,dash='4 4');s.text(ax+23,ay+40,'高 Q ≠ 真实 G',17,C['blue'])
    notes=['双色体系无信号可被判为 G。','核查化学版本，按需去除 Poly-G。']
   else:
    s.poly([(X(k),Y(55/(1+math.exp(-(k-104)/14)))) for k in range(1,151)],C['coral'],3)
    s.text(x+28,y+128,'短 Insert 使接头读穿率升高',18,C['coral'])
    notes=['识别并切除接头，检查有效读长。','与插入片段分布及降解情况联查。']
  elif i==2:
   X,Y=axes(s,ax,ay,ww,hh,[1,10,20,30],[0,25,50],30,50,'读段位置（bp）','A / C / G / T（%）',xmin=1)
   s.rect(X(1),ay,X(10)-X(1),hh,'#E6F0ED',r=0,opacity='.7')
   # Four bases sum to exactly 100% at every position.
   for b,phase,dash in [('A',0,None),('C',math.pi/2,'8 4'),('G',math.pi,'3 4'),('T',3*math.pi/2,'10 3 2 3')]:
    s.poly([(X(k),Y(25+19*math.exp(-(k-1)/4.8)*math.sin(k*1.5+phase))) for k in range(1,31)],BASE[b],2.4,stroke_dasharray=dash)
   for j,b in enumerate('ACGT'):s.text(x+37+j*105,y+128,b,18,BASE[b],weight=700)
   notes=['随机六聚体 / 建库偏好：常见首端震荡。','结合标签与引物位置，切忌为红叉盲切。']
  elif i==4:
   X,Y=axes(s,ax,ay,ww,hh,[0,25,50,75,100],[0,.03,.06],100,.06,'每条 read 的 GC（%）','密度（示意）')
   gauss=lambda v,m,sd:math.exp(-.5*((v-m)/sd)**2)/(sd*math.sqrt(2*math.pi))
   s.poly([(X(k),Y(gauss(k,43,8))) for k in range(101)],C['teal'],3)
   s.poly([(X(k),Y(.65*gauss(k,43,8)+.35*gauss(k,68,5))) for k in range(101)],C['coral'],3,stroke_dasharray='6 4')
   s.text(x+27,y+128,'实线：单峰',17,C['teal']);s.text(x+246,y+128,'虚线：双峰混合',17,C['coral'])
   notes=['WGS 第二峰：排查外源污染或混样。','RNA-seq / 宏基因组需按设计解释。']
  else:
   # Deterministic scatter; N50 is computed from the displayed synthetic reads.
   X,Y=axes(s,ax,ay,ww,hh,[2,3,4,5],[0,10,20,30],5,30,'read 长度（log₁₀ bp）','每条 read 的平均 Q',xmin=2)
   reads=[]
   for j in range(100):
    loglen=2.15+2.72*((j*37)%101)/100
    q=6+19*((j*53)%103)/102+2*math.sin(j*.9)
    reads.append((10**loglen,q));s.circle(X(loglen),Y(q),3.3,C['teal'] if q>=10 else C['coral'])
   lengths=sorted((r[0] for r in reads),reverse=True);acc=0
   for n50 in lengths:
    acc+=n50
    if acc>=sum(lengths)/2:break
   xx=X(math.log10(n50));s.line(xx,ay,xx,ay+hh,C['blue'],1.7,dash='6 4')
   s.line(ax,Y(10),ax+ww,Y(10),C['coral'],1.7,dash='4 4')
   s.text(ax+8,Y(10)-12,'Q10',17,C['coral'],weight=600)
   s.text(x+28,y+128,f'Read N50 = {n50/1000:.1f} kb（本图合成点）',18,C['blue'])
   notes=['N50 按碱基总量累计，非 read 中位数。','Q10 为示例过滤线；保留关键长分子。']
  for j,note in enumerate(notes):s.text(x+25,y+499+j*31,note,17,C['muted'])
 s.foot('质控判读须结合文库设计、平台化学和清洗前后指标；概念轨迹不代表诊断阈值。GC 双峰本身不能确证污染。');s.save()

if __name__=='__main__':
 from sequencing_figures_variants import build_variant_figures
 from sequencing_figures_structural import build_structural_figures
 from sequencing_figures_repeats import build_repeat_figures
 from sequencing_figures_postprocessing import build_postprocessing_figures
 OUT.mkdir(parents=True,exist_ok=True)
 for fn in [sanger,phasing,bridge,ion,pacbio,nanopore,spanning,tradeoff,umi_collision,library_pe,poisson_depth,qc_gallery]:fn()
 build_variant_figures(SVG,C,axes)
 build_structural_figures(SVG,C,axes)
 build_repeat_figures(SVG,C,axes)
 build_postprocessing_figures(SVG,C,axes)
 assert len(manifest)==28 and len({m['file'] for m in manifest})==28
 (OUT/'sequencing-figures-manifest.json').write_text(json.dumps({'generator':'scripts/plot_sequencing_figures.py','model':'analytic/synthetic teaching illustrations','font_stack':FONT,'source_sha256':{str(p.relative_to(OUT.parent)):hashlib.sha256(p.read_bytes()).hexdigest() for p in [OUT/'配图任务清单-for-Codex.md',OUT.parent/'01-一代与二代测序原理.md',OUT.parent/'02-三代单分子长读长测序原理.md',OUT.parent/'03-从核酸样本到FASTQ.md',OUT.parent/'04-基因组变异全景与小变异检测.md',OUT.parent/'05-结构变异CNV与PAV.md',OUT.parent/'06-重复区变异STR与TE.md',OUT.parent/'07-变异后处理基准评估与功能注释.md']},'figures':manifest},ensure_ascii=False,indent=2)+'\n')
 print('\n'.join(f"{m['file']}  {m['width']}×{m['height']}  {m['text_elements']} text nodes" for m in manifest))
