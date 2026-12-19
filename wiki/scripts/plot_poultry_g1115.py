#!/usr/bin/env python3
"""Build ten editable teaching SVGs for Topic 13 Chapters 11–15."""

from argparse import ArgumentParser
from pathlib import Path
import sys

sys.dont_write_bytecode = True

from plot_poultry_g13 import OUT, PoultrySVG
from plot_spatial_g12 import audit, smart_card, smart_table
from plot_struct_g34 import (
    BLUE, CORAL, GOLD_INK, INK, MINT, MUTED, PALE, ROSE,
    SAND, SKY, TEAL, axes, center, key, pair,
)


def pangenome_pav_liftoff():
    s = PoultrySVG('13-11-chicken-pangenome-pav-and-liftoff.svg',
                   '鸡图泛基因组与 PAV 深度防伪：捕获非参考变异及 Liftoff 排除微染色体漏注',
                   '单一 GRCg7w/b 丢失地方鸡与抗病插入；构造鸡图泛基因组后须用 Liftoff 重投射与测序深度防止微染色体漏注假缺失', 920)
    pair(s, 678,
         ('多品种鸡图泛基因组（PGGB / Minigraph-Cactus）', '接纳来航、褐壳及地方蛋鸡结构插入，配合 PanGenie 短读长分型'),
         ('高 GC 微染色体“注释漏切假 PAV 缺失”排查闭环', 'Liftoff / miniprot 同源对齐与原始 WGS 深度双重否定伪缺失'))

    smart_card(s, 78, 266, 678, 174, SKY, '为什么蛋鸡科研也需要跨出单一 GRCg7b/w 参考线？',
               ('商用来航纯系经历极端闭锁瓶颈丢失大量古老序列；中国地方绿壳、乌骨与散养耐逆蛋鸡携带着丰富非参考 SV 插入！',
                '图泛基因组把多组装差异纳为气泡路径（Bubble），让地方鸡与商业系同图共比。'), BLUE)
    smart_card(s, 78, 458, 678, 174, MINT, 'PanGenie 低成本推广到大规模蛋鸡群',
               ('一旦利用几份高质量三代组装搭建好分相图泛基因组气泡 VCF，后续上千只鸡直接拿常规 Illumina 短读长 k-mer',
                '就能高准确分型大插入 SV 与免疫多态区域！'), TEAL)
    smart_card(s, 78, 650, 678, 164, PALE, '分染色体建图铁律',
               ('宏、微染色体及 chr16 MHC 高多态区必须预先分染色体群建图，严禁全基因组盲目混缠成毛球（Hairball）。',), MUTED)

    smart_card(s, 842, 266, 678, 184, ROSE, '蛋鸡特有 PAV 灾难：微染色体高 GC 引发预测漏切伪装基因丢失！',
               ('鸡 chr11–38 微染色体 GC 高达 50%–65% 且外显子极短；对多个品种各自从头跑 BRAKER 注释后再跑 OrthoFinder，',
                '往往发现“某地方鸡丢了一大批微染色体基因”，其实只是局部测序覆盖薄或模型漏预测！'), CORAL)
    smart_card(s, 842, 468, 678, 174, MINT, '两步铁证剔除假 PAV（Liftoff + 原始深度互验）',
               ('1. 用 Liftoff / miniprot 把全泛基因 CDS 反向强制重比对至裸基因组，完整 ORF >90% 覆盖即还原为存在；',
                '2. 组装有缺口者再查原鸡未组装原始 FASTQ 是否高深度覆盖该外显子！'), TEAL)
    smart_card(s, 842, 660, 678, 154, SAND, 'Heaps 开放曲线验证注意',
               ('仅在经 Liftoff 净化后的真物理存在基因集上运行多轮随机置换绘制 Heaps 开放生长包络带！',), GOLD_INK)

    s.foot('鸡图泛基因组架构结合 Topic 12 Minigraph-Cactus / PanGenie / Liftoff 规范，严控微染色体高 GC 假缺失。')
    return s.save(dict(
        pipeline=['Minigraph-Cactus / PGGB', 'PanGenie k-mer genotyping', 'Liftoff CDS projection >90%'],
        micro_gc_trap_pct=[50, 65],
    ))


def alve_insertion_catalog():
    s = PoultrySVG('13-11-chicken-alve-insertion-catalog.svg',
                   '鸡内源禽白血病病毒（ALVE）多态图谱与跨界断点精确定位',
                   'ALVE 兼具品系指纹与慢羽/耐受等表型效应，禁止简单硬屏蔽全 N 丢弃；须抓取“染色体边界 + LTR”断点精准入库', 920)
    pair(s, 678,
         ('鸡基因组内 ALVE / EAV-HP 插入多态双面角色', '既是商业纯系重要遗传指纹（如 ev21），也干扰病毒检测'),
         ('短读长 / 长读长精准 Call 非参考 ALVE 插入准则', '禁止靠内部计数估多态，唯一真金标准是跨边界 Split-reads'))

    smart_table(s, (78, 224, 462, 756), 270, 68,
                ('内源病毒特征', '典型代表位点', '在蛋鸡育种与生信中的双重意义'),
                [('固定与分离并存', 'ALVE1 / ALVE3 / ev21', '部分纯系固定作指纹，某些编码残余干扰外源毒'),
                 ('直接调控宿主表型', 'SLCO1B3 EAV-HP (蓝壳)', '4.2 kb 插入激活邻近基因，形成显性高价值性状'),
                 ('RepeatMasker 坑', '把全部 LTR 打成 N 硬屏蔽', '错把多态功能位点当作无效垃圾抹零失去分析权')],
                color=BLUE, highlights=(1, 2), font_size=15)

    smart_card(s, 78, 560, 678, 254, SAND, '为什么绝对禁止拿“比对到 ALVE 内部序列的读段数”判断新插入？',
               ('每只正常鸡本身已拥有几十份序列几乎一模一样的内源 ALVE / EAV-HP 固有拷贝；',
                '内部比对覆盖度只能证明“鸡带内源成分”，根本分不清读段究竟来自哪一条染色体的哪个古老位点或新多态位点！'), GOLD_INK)

    smart_card(s, 842, 266, 678, 184, MINT, '非参考 ALVE 多态精准调用法（obsERVer / MELT / TEFLoN）',
               ('唯一确凿证据是同时跨越物理插入断口两端的读段信息：',
                '• Discordant Mate：配对双端一端唯一锚定单拷贝宿主坐标，另一端落进 ALVE LTR；',
                '• Split-read：单条长/短读段从宿主唯一侧翼直接跨切进 5′ 或 3′ LTR 边界！'), TEAL)
    smart_card(s, 842, 468, 678, 174, SKY, '完善参考面板前置：务必纳入完整 chrW 序列',
               ('鸡 chrW 异染色质是内源逆转录病毒极大聚集库；漏掉 chrW 的参考库会把 W 上海量内源读段逼往常染色体伪造假断点！',), BLUE)
    smart_card(s, 842, 660, 678, 154, PALE, '三代长读长一网打尽',
               ('若条件允许利用 HiFi / ONT 跨过完整 ~7.5 kb 全长病毒直入两侧唯一宿主旁侧序列，是定锚纯杂合终极答案。',), MUTED)

    s.foot('ALVE 多态定位依靠唯一宿主旁侧 + LTR 跨界断点（obsERVer 等专用工具）；分析母鸡样品切忌缺失 chrW。')
    return s.save(dict(
        elements=['ALVE', 'EAV-HP', 'ev21'],
        valid_evidence=['discordant_mate_host_LTR', 'split_read_breakpoint'],
        requires_chrW=True,
    ))


def recessive_lethal_depletion():
    s = PoultrySVG('13-12-recessive-lethal-homozygote-depletion.svg',
                   '蛋鸡隐性胚胎致死单倍型扫除：无需剖检死胚的纯合子缺失扫描法',
                   '在数万活鸡基因型库中检索高频存在（p≥2%）却实测纯合活鸡数 O(H/H) = 0 的区段，配种端直接避开携手直提孵化率', 920)
    pair(s, 678,
         ('Fritz / Derks 纯合子缺失扫描（Homozygote Depletion）', '从活鸡高密 SNP 中按期望数 E(H/H) vs 实测数 0 揪出胚胎致死'),
         ('为什么高产蛋鸡纯系长期藏着高频致死单倍型？', '连锁拖带/平衡多效性使载体看似高产；只需选配避开即可零损解救'))

    smart_card(s, 78, 266, 678, 286, ROSE, '单倍型 H（频率 5%）在携带亲本相配（N=200 后代）中的纯合缺失', (), CORAL)
    xp, yp = axes(s, 196, 348, 440, 114, (), [0, 25, 50], 3, 60, '', '载体婚配后代 H/H 个体数', xmin=0)
    s.rect(xp(0.8) - 44, yp(50), 88, yp(0) - yp(50), BLUE, r=4)
    center(s, xp(0.8), yp(50) - 10, '期望 E = 50 (25%)', 15, BLUE, 700)
    center(s, xp(0.8), yp(0) + 22, '孟德尔分离期望', 15, INK, 700)
    s.rect(xp(2.2) - 44, yp(0) - 3, 88, 3, CORAL, r=2)
    center(s, xp(2.2), yp(0) - 18, '实测 O = 0 (死胚淘汰)', 15, CORAL, 700)
    center(s, xp(2.2), yp(0) + 22, '活鸡库实测纯合', 15, INK, 700)

    smart_card(s, 78, 568, 678, 120, SAND, '统计学筛选阈值',
               ('在几万只芯片/填补活鸡中，利用精确泊松/二项卡方检验筛选 E(H/H) ≥ 5–10 且 O(H/H) = 0 (或极端匮乏) 的单倍型窗！',), GOLD_INK)
    smart_card(s, 78, 702, 678, 112, PALE, 'WGS 因果追根',
               ('命中区段后对比载体系高深 WGS 即可迅速锁定隐匿在必需胚胎发育基因上的无义/移码或大缺失突变。',), MUTED)

    smart_card(s, 842, 266, 678, 174, SKY, '为什么强人工选择没有把致死基因自己洗掉？',
               ('1. 单纯显性高产关联（Pleiotropy）：某段杂合个体反而产蛋极高或开产早；',
                '2. 强连锁拖带（Hitchhiking）：致死位点恰好死死绑在低重组着丝粒/核心 QTL 旁侧随选育升频！'), BLUE)
    smart_card(s, 842, 458, 678, 174, MINT, '立竿见影产业止损：OptiSel / 选配软件“单倍型避配规则”',
               ('完全不必因为某个公鸡是优良杂合携带者（H/+）就把高产基因一并杀掉淘汰！',
                '只需软件强行禁配“公 H/+ × 母 H/+”组合，让载体只跟非载体（+/+）配，立刻 100% 根除 25% 胚胎致死！'), TEAL)
    smart_card(s, 842, 650, 678, 164, PALE, '排查前提提醒',
               ('切忌把单倍型定相失误或基因型芯片探针错读造成的假缺失误判成致死单倍型——先用高可靠三代/父子家系核清相位！',), MUTED)

    s.foot('Fritz et al., PLoS Genet 2013; Derks et al. 将纯合子缺失扫描推广至商业蛋鸡纯系死胚率发掘与配种避害。')
    return s.save(dict(
        scan_method='homozygote_depletion',
        carrier_mating_expected_hom_pct=25,
        observed_live_hom=0,
        mitigation='prohibit carrier x carrier matings',
    ))


def sst_and_inovo_sexing():
    s = PoultrySVG('13-12-sst-fertility-and-inovo-sexing.svg',
                   '繁殖持续力（SST 储精腺）与禁杀公雏前沿：孵前蛋内性别鉴定技术矩阵',
                   '母鸡 UVJ 储精腺可令单次授精连续产出受精卵 10–14+ 天；面对禁扑杀法规已涌现第 9 天 E1S 生测与第 11–14 天高光谱两翼方案', 920)
    pair(s, 678,
         ('母鸡输卵管储精腺（SST）延长有效受精天数', '单次输精保活 10–14+ 天：靠 UVJ 局部免疫抑制与脂能稳态调控'),
         ('两代“孵前蛋内性别鉴定（In-ovo Sexing）”对比', '第 9 天尿囊液 E1S（痛觉前，广谱）vs 第 11–14 天高光谱（无损，限羽色）'))

    smart_card(s, 78, 266, 678, 184, MINT, '为什么蛋鸡种鸡场特别看重储精腺（SST）受精持续期？',
               ('母鸡子宫–阴道结合部（UVJ）管状储精腺能让单次人工授精精子静默保活长达 10–14+ 天并持续受精产蛋；',
                '该性状直接决定父母代种鸡场每周人工授精频次与劳力成本！UVJ 差异转录与 GWAS 显著富集 TGF-β 免疫耐受及脂转运基因。'), TEAL)
    smart_card(s, 78, 468, 678, 174, SKY, '公鸡精液质控表型与遗传相关',
               ('把精液量、精子密度及前向活力纳入父系纯系（A×B）选择指数，防止过度单向压低体重引发授精率崩溃。',), BLUE)
    smart_card(s, 78, 660, 678, 154, PALE, '法规变革背景',
               ('在德/法等国逐步禁止孵出后扑杀一日龄商品公雏大趋势下，“孵出前剔除雄胚蛋”正重构蛋鸡繁殖遗传接口。',), MUTED)

    smart_table(s, (842, 998, 1254, 1520), 270, 74,
                ('孵前鉴定路线', '操作原理与时间窗', '品种普适性与生信/成本评估'),
                [('生物标志法', '第9天抽微量尿囊液测雌酮硫酸盐 E1S', '早于痛觉发育且全品种通用，需微孔激光采样'),
                 ('高光谱成像', '第11–14天 400–1000 nm 无创光学透射', '完全不破壳无损伤，强依赖胚期羽色分化差异'),
                 ('早胚分子标记', '微量羊水/膜测 chrW (HINTW) 或转基因光标记', '高精准但受限于采样速度或跨国基因编辑法规')],
                color=BLUE, highlights=(0, 1), font_size=15)

    smart_card(s, 842, 608, 678, 206, SAND, '遗传育种与高光谱工程耦合新机会',
               ('为了让高光谱模型（PCA / LDA / 深度学习）在第 11 天即获得极高区分率，育种公司开始反过来利用',
                'chrZ 伴性黑/褐胚羽多态（扩充对比度）配合光学特征筛选高对比亲本品系！',), GOLD_INK)

    s.foot('SST 保活 10–14+ 天；第 9 天尿囊液 Estrone sulfate 见 Einspanier 等；高光谱一般窗口在第 11–14 胚龄。')
    return s.save(dict(
        sst_sperm_storage_days=[10, 14],
        in_ovo_routes=['Day 9 allantoic estrone sulfate (E1S)', 'Day 11-14 VIS/NIR hyperspectral (400-1000 nm)'],
    ))


def ige_feather_pecking():
    s = PoultrySVG('13-13-laying-hen-ige-feather-pecking.svg',
                   '福利散养啄癖困局：Muir–Bijma 社会间接遗传效应（IGE）模型解析',
                   '鸡群死亡率受自身抗啄（DGE）与同群 (n−1) 只同伴遗传攻击性（IGE）累加支配；σ_T² 随 (n−1)² 倍增，忽略 IGE 会错选霸凌鸡', 920)
    pair(s, 678,
         ('传统单鸡模型为何选出“伤害全群的凶狠冠军”？', '反社会啄癖鸡自己占料多下蛋，却害死一笼 5–10 只高产姐妹'),
         ('Muir–Bijma 总可遗传方差分解公式', 'σ_T² = σ_AD² + 2(n−1)σ_ADS + (n−1)² σ_AS²：核心潜力全在同伴效应'))

    smart_card(s, 78, 266, 678, 184, ROSE, '未断喙群养 / 散养的残酷现实：高产单鸡背后的群死淘陷阱',
               ('在断喙禁令与福利平养（Cage-Free）推进下，严重拔羽啄癖与啄肛会拖垮整栋蛋鸡存活率！',
                '若只用传统直接育种值 y_i = a_D,i + e_i 选择每只鸡自身产蛋，往往把抢食最凶、最喜欢狂啄弱鸡的母鸡当作“高产明星”留下种用！'), CORAL)
    smart_card(s, 78, 468, 678, 174, SKY, 'Muir 群体选择试验突破',
               ('将整个笼组/同群家系视为“选择基本单元”，同步淘汰引发同伴大批掉毛致死的高攻击性家庭，数代之内大幅压低群死淘率！',), BLUE)
    smart_card(s, 78, 660, 678, 154, PALE, '数据记录要求',
               ('入模绝对前提是精准登记每只鸡在哪一个多鸡笼或隔离围栏内与哪几只同伴一起生活。',), MUTED)

    smart_card(s, 842, 266, 678, 206, MINT, 'Bijma 间接遗传效应（IGE）标准双效应动物模型',
               ('对于群规模为 n 的群体中个体 i 的存活日或羽毛评分表型：',
                '  y_i = Xb + a_D,i（自身直接遗传） + Σ_{j≠i} a_S,j（n−1 个同伴间接遗传 IGE） + e_i',
                '总育种值进步看总可遗传方差：',
                '  σ_T² = σ²(A_D) + 2(n − 1) σ(A_DS) + (n − 1)² σ²(A_S)'), TEAL)
    smart_card(s, 842, 490, 678, 154, SAND, '警惕直接–间接负相关冲突（σ_ADS < 0）',
               ('如果竞争抢食越强的鸡（高 a_D）越把同伴压抑致死（负 a_S），忽视交叉项会让选择产生零进度乃至越选群越惨！',), GOLD_INK)
    smart_card(s, 842, 662, 678, 152, SKY, '基因组定位验证',
               ('多篇蛋鸡 GWAS 已专门针对“同伴存活 IGE 育种值”筛出神经元多巴胺/五羟色胺等温和社交通路调控位点！',), BLUE)

    s.foot('Muir (1996) 与 Bijma et al., Genetics 2007 奠基蛋鸡社交间接遗传效应理论，是无断喙散养育种必备数学底座。')
    return s.save(dict(
        authors=['William M. Muir', 'Piter Bijma'],
        components=['Direct Genetic Effect (DGE)', 'Indirect Genetic Effect (IGE)'],
        variance_amplification='(n - 1)^2 * sigma_AS^2',
    ))


def heat_stress_thi():
    s = PoultrySVG('13-13-heat-stress-thi-reaction-norm.svg',
                   '无汗腺蛋鸡热应激困局：呼吸性碱中毒软壳蛋与 THI 反应规范模型',
                   '温湿指数 THI > 75 后鸡靠喘息排出过量 CO₂ 引爆呼吸性碱中毒，切断血浆 HCO₃⁻ 与钙供应；用 THI 斜率选耐热稳产系', 920)
    pair(s, 678,
         ('热天突发批量薄壳/无壳软蛋生理连锁链', '喘息 → CO₂ 狂丢 → 碱中毒 → HCO₃⁻ 暴跌与游离 Ca²⁺ 被白蛋白螯合'),
         ('环境温湿指数 THI 反应规范（Reaction Norm）选育', '分解舒适区基准高产值（截距）vs 高热浪掉蛋缓急斜率（耐热力）'))

    steps = [
        (268, 126, SAND, GOLD_INK, '1. 环境触发：无汗腺蛋鸡 THI 突破 70–75 舒适上限',
         ('全身覆羽且无汗腺散热，气温叠加高湿时只能张口急促喘息（Panting）加快肺部蒸发散失热量。',)),
        (412, 126, ROSE, CORAL, '2. 生化塌方：呼吸性碱中毒（血液 CO₂ 排空、pH 升）',
         ('肺通气过度排出海量二氧化碳打破酸碱平衡，不仅耗竭血液 HCO₃⁻，高 pH 更导致血钙紧密绑在蛋白上失效！',)),
        (556, 126, ROSE, CORAL, '3. 壳腺断供：子宫碳酸钙原料骤断引爆批量软壳蛋',
         ('叠加采食量减退双重夹击，当日及次日立刻表现为蛋壳厚度变薄、破蛋率倍增与产蛋滑坡。',)),
        (698, 116, PALE, MUTED, '4. 伴生指标提示',
         ('夏季高产蛋场监测应将鸡舍精确小时级 THI 与蛋重/壳厚日报并轨，严防拿热应激周次混算常规遗传力。',)),
    ]
    for top, h, fill, ink, title, lines in steps:
        smart_card(s, 78, top, 678, h, fill, title, lines, ink)

    smart_card(s, 842, 266, 678, 286, SKY, '反应规范（Reaction Norm）模型下蛋鸡耐热分化曲线', (), BLUE)
    xp, yp = axes(s, 940, 348, 460, 114, [60, 70, 80], [0, 50, 100], 85, 108, '环境温湿指数 THI', '相对蛋壳强/产蛋 (%)', xmin=58)
    ts = [60, 68, 73, 78, 83]
    tolerant = [95, 95, 92, 87, 81]
    sensitive = [96, 95, 86, 68, 48]
    s.poly([(xp(t), yp(y)) for t, y in zip(ts, tolerant)], TEAL, 3.2)
    s.poly([(xp(t), yp(y)) for t, y in zip(ts, sensitive)], CORAL, 2.8, stroke_dasharray='8 5')
    key(s, 980, yp(26), '耐热稳产型（小抗逆负斜率）', TEAL)
    key(s, 980, yp(10), '热敏崩溃型（THI>75 陡跌）', CORAL)

    smart_card(s, 842, 568, 678, 246, MINT, 'THI 反应规范随机回归选育落地方案',
               ('将每只母鸡记录期匹配实测 THI，把表型对标准化 THI_j 做一阶随机回归：',
                '• 截距遗传值：保证常温适温环境下（THI ≈ 65）的基准超高产蛋性能；',
                '• 热斜率遗传值：直接选拔遇高温高湿仅微降甚至稳产的抗热应激个体，联合 HSP70 / 微血管通路位点定向改良！'), TEAL)

    s.foot('THI 超过 70–75 进入蛋鸡中重度热应激区；反应规范结合温度协变量实现常温高产与抗热稳产两全。')
    return s.save(dict(
        thi_threshold_range=[70, 75],
        physiological_cascade=['no sweat glands', 'panting', 'respiratory alkalosis', 'low HCO3- and free Ca2+'],
        model='THI reaction norm',
    ))


def blupf90_hiblup_pipeline():
    s = PoultrySVG('13-14-blupf90-hiblup-layer-pipeline.svg',
                   '蛋鸡商业评估计算流：PLINK 38 常染色体 → RENUMF90 RRM 与 HIBLUP APY',
                   '忽略 --chr-set 38 会截断 30–38 微染色体；renumf90 随机回归漏设 pe 项导致 h² 虚高；二分类注意极端全同批次', 920)
    pair(s, 678,
         ('前端质控与格式对齐铁律（--chr-set 38 + 剥离 chrZ）', '切勿拿人类/牛默认染色体数把 chr29–38 全部丢进异常弃置堆'),
         ('RENUMF90 / BLUPF90+ 与 HIBLUP 蛋鸡 RRM 核心参数模板', '加配 pe 永久环境、tunedG 2 校准及 >3 万样本启动 APY'))

    steps = [
        (268, 126, SKY, BLUE, 'Step 1：PLINK 常染色体清洗（必须显式 --chr-set 38）',
         ('plink --bfile raw --chr-set 38 --chr 1-38 --geno 0.05 --maf 0.01 --hwe 1e-7 --make-bed',)),
        (412, 126, MINT, TEAL, 'Step 2：性染色体 chrZ 单独核验 Sex Check 与半倍体分离',
         ('依据 chrZ 覆盖深度 (0.5× vs 1.0×) 与芯片杂合度校验农场性别；non-PAR chrZ 单建 Z 协方差阵，不混入常染 HWE。',)),
        (556, 126, SAND, GOLD_INK, 'Step 3：生成随周龄正则化的 Legendre 正交多项式协变量表',
         ('把产蛋周次映射至 t ∈ [−1, 1]，生成 φ₀, φ₁, φ₂ 并为每条个体保留原始测定鸡舍-批次当代组标志。',)),
        (698, 116, PALE, INK, 'Step 4：接驳 BLUPF90 / HIBLUP 实时求逆求解 GEBV',
         ('核心分型数突破 2.5–3 万只时激活 APY（Algorithm for Proven and Young）大幅节省内存耗时。',)),
    ]
    for top, h, fill, ink, title, lines in steps:
        smart_card(s, 78, top, 678, h, fill, title, lines, ink)

    smart_table(s, (842, 1020, 1252, 1520), 270, 68,
                ('关键配置项', '蛋鸡标准实战参数', '遗漏后果与排错对策'),
                [('永久环境项 pe', 'RANDOM_REGRESSION 同加 pe', '漏加令同鸡纵产重复关联假变遗传，h² 虚高！'),
                 ('G/A22 匹配调校', 'OPTION tunedG 2 + AlphaBeta 0.95 0.05', '防止近交历史不同导致 ssGBLUP 矩阵非正定'),
                 ('稀疏加速求逆', 'OPTION use_yams / APY 核心集', '把十万系谱 × 万只分型评估压在分钟级收工'),
                 ('阈值性状 0/1', 'THRGIBBS 防某组全 0 或全 1', '合并极小全同当代组排除 Extreme Category 错')],
                color=TEAL, highlights=(0, 1), font_size=15)

    smart_card(s, 842, 608, 678, 206, ROSE, '最高发低级事故自检：PLINK 默认参数暗中吞掉微染色体',
               ('PLINK 默认按照人类 22 对常染色体运转——只要忘了敲 --chr-set 38，chr23–38 共 16 条极具价值的微/点染色体',
                '基因型会在无声或报错截断中被悄悄砍光，令后续微染色体高重组区间 GBLUP 与 GWAS 颗粒无收！'), CORAL)

    s.foot('蛋鸡基因型务必锁死 --chr-set 38；BLUPF90 跑纵向下蛋 RRM 强制对齐加性与永久环境两路多项式阶数。')
    return s.save(dict(
        plink_chr_set=38,
        blupf90_options=['OPTIONAL pe', 'tunedG 2', 'AlphaBeta 0.95 0.05', 'use_yams'],
        common_pitfalls=['missing --chr-set 38', 'missing pe in RRM', 'Extreme Category Problem'],
    ))


def optisel_and_qtldb():
    s = PoultrySVG('13-14-optisel-ocs-and-qtldb-annotation.svg',
                   '从 GEBV 到配种清单：OptiSel 最优贡献选配与 ChickenQTLdb/VEP 注释流',
                   'OptiSel 依托 G 阵锁定纯系 ΔF ≤ 0.5% 并避开同胞及致死携带者；发现显著峰须经版本核对落入 ChickenQTLdb/OMIA/VEP', 920)
    pair(s, 678,
         ('育种工程落盘最后一步：OptiSel / AlphaMate 选配清单', '综合产蛋+壳质+RFI 指数下最大化 ΔG，同时硬锁 ΔF 与全同胞避配'),
         ('蛋鸡关联位点功能注释三件套（QTLdb / OMIA / VEP）', '防止拿 Galgal5 旧物理坐标瞎猜“全新首次发现产蛋 QTL”'))

    smart_card(s, 78, 266, 678, 174, MINT, '第一步：构建蛋鸡多性状商业综合选择指数（Index）',
               ('例如 Index = 0.45·GEBV(φ₀) + 0.25·GEBV(φ₁) + 0.15·GEBV(ESS) − 0.15·GEBV(RFI)，',
                '确保早期选出的公鸡既保高峰与 100 周持久，又护蛋壳与省料高效！'), TEAL)
    smart_card(s, 78, 458, 678, 174, SKY, '第二步：OptiSel / AlphaMate 基因组贡献约束求解',
               ('写入基因组关系阵 G，设定纯系单代近交增量上限 ΔF ≤ 0.5%、限定顶尖公鸡最大人工授精配母鸡上限（如 ≤20 羽），',
                '求出既保遗传进展又防寡头垄断的每只种鸡最佳后代配额向量 c。'), BLUE)
    smart_card(s, 78, 650, 678, 164, SAND, '第三步：最小近交配偶分配（+ 隐性致死单倍型禁用）',
               ('禁止全/半同胞互配，并在配对矩阵中把双携带第 12 篇隐性胚胎致死单倍型的公母配对权重设为禁止（∞惩罚）！',), GOLD_INK)

    smart_table(s, (842, 1008, 1244, 1520), 270, 68,
                ('蛋鸡注释仓库', '核心数据内容', '版本对齐与生信使用规矩'),
                [('Chicken QTLdb', '数万条已报道产蛋/品质/抗病 QTL', '务必先把历史 Galgal5 坐标转至 GRCg7b 再查重'),
                 ('OMIA (Gallus)', '经典孟德尔遗传性状与致病基因表', '核实 FMO3/VLDLR/SLCO1B3/K/S 官方标准名'),
                 ('Ensembl VEP', 'GRCg7b 转录本影响与 SIFT 预测', '锁定本地离线版本号并筛除微染色体假重叠剪接')],
                color=BLUE, highlights=(0, 2), font_size=15)

    smart_card(s, 842, 588, 678, 226, ROSE, '科研审稿常见惨败：拿未转版本的 GRCg7b 区间比照老 GRCg6a 文献',
               ('由于微染色体及 chr16、chr4 坐标跨版本经过多次翻转重锚，拿未做 liftOver 统一的基因组坐标比对文献 QTL 库',
                '会把老早就报道过十次的产蛋核心区误吹成“空白新位点”——查重前全库务必锁定同一参考坐标系！',), CORAL)

    s.foot('Animal QTLdb (ChickenQTLdb)、OMIA 与 Ensembl VEP 构成鸡遗传定位标准注释与文献查重工具链。')
    return s.save(dict(
        mating_tools=['OptiSel', 'AlphaMate'],
        max_delta_f_pct=0.5,
        annotation_dbs=['Chicken QTLdb', 'OMIA', 'Ensembl VEP (GRCg7b)'],
    ))


def flhs_multiomics():
    s = PoultrySVG('13-15-layer-flhs-fatty-liver-multiomics.svg',
                   '高产代谢陷阱：脂肪肝出血综合征（FLHS）脂输出轴与组学偏斜双防线',
                   '蛋鸡每日 5–6 g 卵黄脂全靠肝从头合成；高能笼养压破 MTTP/APOB 外排引发破裂出血，测序必除 VTG 偏斜防颠倒因果', 920)
    pair(s, 678,
         ('蛋鸡脂肪肝出血综合征（FLHS）病理多组学轴', 'SREBP1/FASN 合成暴走 + MTTP/APOB 运输出口堵塞 + 盲肠胆汁酸失衡'),
         ('FLHS 肝转录组致命假象：健康对照高表达 VTG 反向扭曲病肝！', '不剥离极高表达卵黄基因计算 sizeFactor 会把正常炎性通路标成假反常'))

    smart_card(s, 78, 266, 678, 174, SKY, '特殊生理负担：日产 5–6 g 卵黄脂的单一肝脏',
               ('不像哺乳动物脂肪组织也参与大量合成，鸡体内绝大多数脂肪酸从头合成集中在肝脏完成；',
                '高产周期叠加持久高雌激素下，肝细胞每天必须向外泵出极其惊人的极低密度脂蛋白。'), BLUE)
    smart_card(s, 78, 458, 678, 174, ROSE, 'FLHS 破裂机制：脂质合成暴走（FASN）遇上外排限速（MTTP/APOB）',
               ('高能日粮限制活动进一步点燃 SREBP1 / FASN / SCD 脂肪堆积，当微粒体甘油三酯转运蛋白 MTTP 与 APOB 合成',
                '因内质网应激跟不上外排节奏时，脂滴撑破肝细胞引发致命腹腔内出血猝死！'), CORAL)
    smart_card(s, 78, 650, 678, 164, MINT, '盲肠胆汁酸–肝肠轴切入',
               ('肠道菌群失调降低次级胆汁酸激活核受体 FXR/TGR5，进一步削弱肝胆固醇排泄与抗氧化稳态。',), TEAL)

    smart_card(s, 842, 266, 678, 198, ROSE, 'FLHS 转录组最高频翻车现场：与第 09 篇反向发作的文库偏斜',
               ('正常健康产蛋对照肝里 VTG1/2/3 与 APOVLDLII 狂占文库一半 reads；',
                '而重度 FLHS 病肝往往伴随卵巢萎缩、雌激素降、VTG 断崖下跌！',
                '这导致普通 TPM 或未去极值的相对定量里，FLHS 病肝看似“上百个不相关的正常代谢酶全被高表达”——全系测序占比重分配假象！'), CORAL)
    smart_card(s, 842, 482, 678, 166, MINT, 'FLHS 差异分析强制纠偏流程',
               ('1. 运行 DESeq2 / edgeR 前从计数矩阵临时移除 VTG/APOVLDLII/APOB 等分泌巨头重新估计 sizeFactors；',
                '2. 或以细胞级外源 ERCC Spike-in 标定真实绝对变化，验证内质网应激标志真假上调。'), TEAL)
    smart_card(s, 842, 666, 678, 148, SAND, '遗传与营养选育联动',
               ('联合高通量血清甘油三酯、肝脂变评分（B 超/死后分级）做 GWAS 剔除极易发脂代谢堵车纯系。',), GOLD_INK)

    s.foot('蛋鸡卵黄日脂需求约 5–6 g/天全部源于肝脏；FLHS 组学分析务必与第 09 篇组分偏斜矫正联动处理。')
    return s.save(dict(
        daily_yolk_lipid_g=[5, 6],
        pathways=['SREBP1/FASN synthesis', 'MTTP/APOB export bottleneck', 'cecal bile acid FXR axis'],
        skew_fix='remove VTG/APOVLDLII when estimating sizeFactors or use ERCC',
    ))


def ibv_and_anp32a():
    s = PoultrySVG('13-15-ibv-false-layer-and-anp32a.svg',
                   '蛋鸡病毒防线前沿：IBV 假母鸡综合征与 ANP32A (N129I/D130N) 抗流感基因编辑边界',
                   '雏鸡早龄感染 IBV 摧毁输卵管制造无蛋“假母鸡”；CRISPR 编辑 ANP32A 阻断 9/10 低剂量流感但高剂量病毒劫持 ANP32B/E 逃逸', 920)
    pair(s, 678,
         ('传支 IBV 摧毁雏鸡苗勒管造出高耗料“假母鸡”', '表面鸡冠红润每日蹲窝，剖检却系输卵管闭锁囊肿零产蛋'),
         ('Idoko-Akoh 等 (Nat Commun 2023)：ANP32A 编辑与逃逸真相', 'N129I + D130N 挡住 9/10 低剂感染，高剂迫使病毒改用 ANP32B/E'))

    smart_card(s, 78, 266, 678, 184, SAND, '蛋鸡生产隐形大损：传染性支气管炎（IBV）“假母鸡综合征”',
               ('雏鸡出壳后 1–14 天内感染嗜生殖/肾型 IBV（如 QX 株），病毒严重毁损尚在分化的输卵管苗勒管上皮；',
                '母鸡成年后卵巢正常排卵、外观鸡冠鲜红、天天进窝，却因输卵管局部闭锁形成巨大积液囊肿彻底无法下蛋！'), GOLD_INK)
    smart_card(s, 78, 468, 678, 174, SKY, '生信记录清洗与黏膜抗性挖掘',
               ('评估核心群产蛋率必须挑出早龄疫情引起的零产蛋“假母鸡异常群”，避免拉歪纯种遗传力估算；',
                '抗性育种聚焦呼吸道及生殖道早期干扰素应答、IgA 及 Chr16 MHC-B 病毒清除效率。'), BLUE)
    smart_card(s, 78, 660, 678, 154, PALE, '成年期温和感染警示',
               ('开产期遭受温和 IBV 攻毒虽不致完全绝产，但可直接破坏壳腺上皮产出褶皱蛋与沙皮蛋！',), MUTED)

    smart_card(s, 842, 266, 678, 184, MINT, '抗禽流感宿主编辑突破：ANP32A (N129I + D130N)',
               ('甲型流感病毒聚合酶依赖鸡宿主核蛋白 ANP32A 辅佐复制（Idoko-Akoh 等, Nat Commun 2023）；',
                'CRISPR 精准替换 N129I 与 D130N 后，正常低剂量 H9N2 攻毒下 9/10 (90%) 编辑鸡完全未受感染且健康无异常！'), TEAL)
    smart_card(s, 842, 468, 678, 174, ROSE, '高剂量突破逃逸红线：单基因编辑绝非免死金牌',
               ('当承受极高病毒载量攻毒时发生突破感染：测序揭露病毒一面突变聚合酶 PB2/PA 适应，',
                '另一面直接转头征用鸡体内同族替补蛋白 ANP32B 与 ANP32E！'), CORAL)
    smart_card(s, 842, 660, 678, 154, SKY, '未来协同编辑战略结论',
               ('为彻底堵死高突变 RNA 病毒进化逃逸通道，未来抗流感设计必须迈向 ANP32A + ANP32B + ANP32E 多靶联合敲变。',), BLUE)

    s.foot('Idoko-Akoh et al., Nat Commun 2023 (ANP32A N129I/D130N: 9/10 protected low-dose, high-dose escape via ANP32B/E)。')
    return s.save(dict(
        anp32a_edits=['N129I', 'D130N'],
        reference='Idoko-Akoh et al., Nat Commun 2023',
        low_dose_protected=[9, 10],
        escape_paralogs=['ANP32B', 'ANP32E'],
        ibv_risk='false_layer_syndrome_1_14_days',
    ))


FIGURES = (
    pangenome_pav_liftoff,
    alve_insertion_catalog,
    recessive_lethal_depletion,
    sst_and_inovo_sexing,
    ige_feather_pecking,
    heat_stress_thi,
    blupf90_hiblup_pipeline,
    optisel_and_qtldb,
    flhs_multiomics,
    ibv_and_anp32a,
)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--audit', type=Path, help='render PNG previews and write a geometry audit report')
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    paths = [figure() for figure in FIGURES]
    if args.audit:
        return 0 if audit(paths, args.audit, prefix='poultry-g1115-preview-') else 1
    for path in paths:
        print(path.name)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
