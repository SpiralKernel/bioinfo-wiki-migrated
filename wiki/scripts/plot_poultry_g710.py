#!/usr/bin/env python3
"""Build eight editable teaching SVGs for Topic 13 Subdomains 03–04."""

from argparse import ArgumentParser
from pathlib import Path
import sys

sys.dont_write_bytecode = True

from plot_poultry_g13 import OUT, PoultrySVG
from plot_spatial_g12 import audit, smart_card, smart_table
from plot_struct_g34 import (
    BLUE, CORAL, GOLD_INK, INK, MINT, MUTED, PALE, ROSE,
    SAND, SKY, TEAL, axes, center, pair,
)


def four_way_cross_rpc():
    s = PoultrySVG('13-07-layer-four-way-cross-and-rpc.svg',
                   '蛋鸡商业四系配套（A×B × C×D）与纯杂遗传相关 r_pc < 1 核心症结',
                   '纯系核群单笼测试与商业大群混笼/散养存在 G×E、显性互作及微染色体 LD 相位反转，致 r_pc 常仅 0.55–0.85', 920)
    pair(s, 678,
         ('四系配套金字塔（(A×B)♂ × (C×D)♀ → 商品代）', '制种母系偏产蛋与自别标记，父系偏蛋重/壳质/RFI，终代释放杂种优势'),
         ('为何“核心纯系冠军”≠“商业蛋鸡最赚钱”？(r_pc < 1)', '单笼优胜 vs 商业高密度应激/啄癖 G×E 加上跨系 LD 脱链'))

    smart_card(s, 78, 266, 678, 174, SKY, '父母代专业分工：解除制种成本与商品蛋重冲突',
               ('• 母本祖代 (C × D → 杂交母鸡 CD)：主攻极高产蛋数、受精孵化率、零就巢并携带 K / S 自别显性基因；',
                '• 父本祖代 (A × B → 杂交公鸡 AB)：主攻后期大蛋重、硬蛋壳、超低料蛋比 RFI 与公鸡精液活力。'), BLUE)
    smart_card(s, 78, 458, 678, 174, MINT, '商业商品代 ABCD 双重战略红利',
               ('1. 杂种优势最大化：全纯系混血遮掩各自长年闭锁积累的隐性微弱不良突变，抗死淘与产蛋持久力跃升 5%–15%；',
                '2. 天然品种知识产权锁：商业代 F2 自留混交后性状分离严重，从遗传学底层防止核心品系被轻易盗繁。'), TEAL)
    smart_card(s, 78, 650, 678, 164, PALE, '关键评估指标定义',
               ('r_pc = Cor(u_Purebred, u_Crossbred)：若产蛋后期与抗死淘 r_pc 仅 0.55–0.85，只看纯系评估将浪费近半进展！',), INK)

    smart_card(s, 842, 266, 678, 174, ROSE, 'r_pc < 1 成因一：核群单笼 vs 商业大笼/平养极端 G×E 差距',
               ('纯系核心场单只独笼、精准防啄、消毒严密；商业鸡舍往往 6–12 只挤大笼或福利平养，',
                '抢食、啄肛、死淘及病原负荷截然不同，核群里根本测不出商业高发的社交应激遗传方差！'), CORAL)
    smart_card(s, 842, 458, 678, 174, SAND, 'r_pc < 1 成因二：显性偏差与微染色体 LD 相位反转',
               ('纯系 A 与 D 各自封闭百年且微染色体 cM/Mb 重组极快，导致相同 SNP 芯片在 A 系连高产突变、',
                '在 D 系却连低产等位（LD Phase Reversal）！同时纯/杂等位基因频率 p≠q 改写加性替代效应 α=a+d(q−p)。'), GOLD_INK)
    smart_card(s, 842, 650, 678, 164, SKY, '解决方案预告',
               ('必须把商业杂交半同胞现场测试成绩直接拉入遗传评估模型（CCPS）并引入单倍型 BOA 溯源！',), BLUE)

    s.foot('现代蛋鸡普遍采用四系配套 (A×B)×(C×D)；抗死淘与后期持久力性状常见 r_pc ≈ 0.55–0.85。')
    return s.save(dict(
        architecture='(A x B) male x (C x D) female -> Commercial hybrid',
        rpc_typical_range=[0.55, 0.85],
        causes_rpc_lt_1=['cage vs group GxE', 'dominance', 'LD phase reversal across purelines'],
    ))


def ccps_boa_models():
    s = PoultrySVG('13-07-ccps-and-boa-crossbred-models.svg',
                   '跨纯杂评估双引擎：CCPS 联合模型与等位基因品系来源（BOA）分解',
                   'CCPS 用半同胞商业女儿直推纯系对商业表现育种值；BOA 凭长块单倍型定相精确标定父系 vs 母系血统源等位效应', 920)
    pair(s, 678,
         ('纯杂联合选择（CCPS）双性状矩阵模型', '用多性状协方差矩阵 Σ_PC ⊗ H 直接连接核群 P 与商业杂交群 C'),
         ('等位基因品系来源（BOA, Breed-of-Origin of Alleles）', '解决跨品系微染色体 LD 相位逆转导致混跑 GBLUP 效应抵消'))

    smart_card(s, 78, 266, 678, 198, SKY, '方案一：CCPS（Combined Crossbred & Purebred Selection）',
               ('• 数据采集设计：核心群每只候选纯系公鸡除了繁育纯系后代（测单笼精准记录 P）外，',
                '  同时取精人工授精合作系母鸡，下放到商业大鸡舍测半同胞杂交女儿群体表型（C：大笼产蛋与存活率）；',
                '• 模型直接估计 Cov(u_P, u_C) = σ_aPC ⊗ H，反算出“能最赚钱地改良商品代杂交表现的纯系育种值 û_C”！'), BLUE)
    smart_card(s, 78, 482, 678, 166, MINT, 'CCPS 工程门槛较低且见效最快',
               ('哪怕商业杂交测试鸡只做了系谱标记（无须全部买芯片分型），ssGBLUP 通过父系公鸡基因型照样能贯通信息流！',), TEAL)
    smart_card(s, 78, 666, 678, 148, PALE, '特别收益性状',
               ('在商业散养啄癖死亡率、后期 80–100 周破壳率这类 r_pc 偏低性状上效果极为显著。',), INK)

    smart_card(s, 842, 266, 678, 198, MINT, '方案二：BOA（Breed-of-Origin of Alleles）单倍型溯源矩阵',
               ('• 痛点：对四系或两系杂交母鸡基因型而言，简单写成 0 / 1 / 2 会把“父系 A 贡献的 A”和“母系 D 贡献的 A”混为一谈；',
                '• 解法：利用长区间定相与局部单倍型库比对（AlphaAssign / Beagle），将每个位点精准切分为父本源与母本源两路：',
                '  y_C = Xb + Z_P u_P + Z_M u_M + e，对应打造分系关系阵 G_BOA！'), TEAL)
    smart_card(s, 842, 482, 678, 166, SAND, '为什么 BOA 尤其适配蛋鸡？',
               ('白壳系与褐壳系、中国地方鸡间长期隔离且微染色体重组猛，普通 GBLUP 混训常常把正向和负向 LD 彼此抵消；',
                'BOA 允许同一位点在父系背景与母系背景拥有各自独立 SNP 效应权重！'), GOLD_INK)
    smart_card(s, 842, 666, 678, 148, ROSE, 'BOA 落地前提红线',
               ('必须持有纯净代表性的父母本纯系 SNP 基准单倍型库，并在商业鸡芯片上保证跨品系足够高的覆盖密度。',), CORAL)

    s.foot('CCPS 联合纯杂选择与 BOA 模型是现代跨品系商业蛋鸡和猪联合评估的主流框架。')
    return s.save(dict(
        models=['CCPS bivariate pure-cross', 'BOA phased origin GRM'],
        phasing_tools=['AlphaAssign', 'Beagle', 'FImpute'],
    ))


def rooster_ssgblup():
    s = PoultrySVG('13-08-rooster-sex-limited-ssgblup.svg',
                   '破解公鸡“零产蛋”限性瓶颈：幼龄公鸡 ssGBLUP 早期选留与世代间隔减半',
                   '公鸡无法产蛋导致传统全同胞兄弟 EBV 完全无差别且周期冗长；出壳即跑 ssGBLUP 可在 20 周性成熟前精确选留', 920)
    pair(s, 678,
         ('传统 PBLUP 死结：同窝 10 只亲兄弟公鸡 EBV 完全相同！', '只能靠半/全同胞姊妹平均值，白白等 1 年才看到产蛋成绩'),
         ('ssGBLUP 破局：出壳抽血分型 → 20–24 周性成熟即配种', '清晰识别孟德尔随机抽样优胜者，世代间隔 L 近乎腰斩'))

    smart_card(s, 78, 266, 678, 286, ROSE, '幼龄候选公鸡产蛋育种值早期预测准确度（r）与世代间隔比较', (), CORAL)
    xp, yp = axes(s, 196, 348, 440, 114, (), [0.0, 0.5, 1.0], 3, 1.05, '', '早期产蛋评估准确度 (r)', xmin=0)
    s.rect(xp(0.8) - 44, yp(0.22), 88, yp(0) - yp(0.22), MUTED, r=4)
    center(s, xp(0.8), yp(0.22) - 10, '~0.25–0.35 (PBLUP)', 15, MUTED, 700)
    center(s, xp(0.8), yp(0) + 22, '传统系谱 (等姊妹)', 15, INK, 700)
    s.rect(xp(2.2) - 44, yp(0.65), 88, yp(0) - yp(0.65), TEAL, r=5)
    center(s, xp(2.2), yp(0.65) - 10, '提升 35%–70%+ (ssGBLUP)', 15, TEAL, 700)
    center(s, xp(2.2), yp(0) + 22, '幼龄分型 (20周选配)', 15, INK, 700)

    smart_card(s, 78, 568, 678, 120, SKY, '为什么 ssGBLUP 能把全同胞亲兄弟拉开差距？',
               ('同胞兄弟平均共享 50% 相同片段但具体继承哪半条染色体完全随机（孟德尔抽样）；基因型把这些片段实实在在照了出来！',), BLUE)
    smart_card(s, 78, 702, 678, 112, PALE, '世代间隔（L）红利',
               ('公鸡 20–24 周性成熟即凭早期 GEBV 采精配种，不必熬过 60–72 周同胞测蛋周期，代间隔缩至近半。',), MUTED)

    smart_card(s, 842, 266, 678, 174, MINT, '为什么蛋鸡评估绝对不能丢弃未测序母鸡去只跑 GBLUP？',
               ('蛋鸡场常有几十万只留了产蛋记录但未抽血分型的历代母鸡，而只挑选精英小公鸡分型；',
                '强行丢弃未测序群体只跑 GBLUP 会产生极度严重的 Pre-selection Bias 选择偏倚！必须用 H⁻¹ 单步法！'), TEAL)
    smart_card(s, 842, 458, 678, 174, SKY, '突破十万级大系谱计算壁垒：BLUPF90 / HIBLUP 的 APY 算法',
               ('当核群累积分型蛋鸡突破 2.5–3 万只后直接对稠密 G 求逆速度慢；',
                '依托高代表性核心动物集（Core animals, 约等于有效独立片段数）执行 APY 稀疏逆近似使求解保持线性耗时！'), BLUE)
    smart_card(s, 842, 650, 678, 164, SAND, '防模型过拟合验证准则',
               ('验证早期 GEBV 时严禁随机打乱年代做 5 折交叉！必须把最近 1–2 个完整新世代公鸡留出作时间前瞻校准检验（LR 法）。',), GOLD_INK)

    s.foot('育种公式 ΔG = (i · r · σ_A) / L；蛋鸡行业靠幼龄公鸡早期分型把 L 减半并明显提升早期选种准确度 r。')
    return s.save(dict(
        rooster_maturity_weeks=[20, 24],
        traditional_wait_weeks=[60, 72],
        accuracy_boost_pct=[35, 70],
        required_method='ssGBLUP with APY for >25k genotyped birds',
    ))


def rfi_and_ocs():
    s = PoultrySVG('13-08-rfi-feed-efficiency-and-ocs.svg',
                   '蛋鸡降本之王与防近交刹车：剩余采食量 RFI 与 OCS 最优贡献选配',
                   '饲料占养殖总成本 60%–70%；RFI 从采食中剥离蛋重与代谢体重实现正交省料，OCS 压低纯系每代 ΔF ≤ 0.5%', 920)
    pair(s, 678,
         ('剩余采食量 RFI（饲料成本占 60%–70% 的核心抓手）', 'RFI < 0 即同等蛋重下省料高效鸡；必纳入 ΔBW 防止选出掉膘瘦鸡'),
         ('闭锁纯系人工授精防崩盘护栏：OCS（G 阵共祖管控）', '按单代近交增量 ΔF ≤ 0.5% 分配公鸡配种数，禁单一家系垄断'))

    smart_card(s, 78, 266, 678, 184, SKY, '剩余采食量 RFI 精准多元回归拆分',
               ('RFI_i = 实测日采食 FI_i − (β₀ + β₁·BW_i^0.75 + β₂·ΔBW_i + β₃·日蛋重 EM_i)',
                '• 相比常规粗暴压“料蛋比 FCR”，RFI 与维持体重 BW 及蛋重 EW 保持独立正交；',
                '• 负值越小（如 −5 g/天）代表在产出等重优质蛋下生理消化代谢利用率越高！'), BLUE)
    smart_card(s, 78, 468, 678, 174, ROSE, 'RFI 测定工程两大地雷：漏记体重增量 ΔBW 与混槽刨料',
               ('1. 必须精确称量测定前、后体增重变化 ΔBW：如果只看单点体重，那些“拼命消耗自身胸肌储备下蛋”的瘦鸡会被伪装成超级省料冠军；',
                '2. 单笼防撒防刨精准投喂装置测定窗口常设于高峰期（32–36w）与持久后期（68–72w）。'), CORAL)
    smart_card(s, 78, 660, 678, 154, PALE, '多性状选择指数权衡',
               ('综合指数兼顾：产蛋数 φ₀/φ₁ + 蛋壳强度 ESS + RFI 省料系数 − 晚期过大蛋重惩罚。',), MUTED)

    smart_card(s, 842, 266, 678, 184, SAND, '人工授精（AI）放大效应下的纯系近交灾难隐患',
               ('蛋鸡 1 只优质种公鸡一次人工授精轻松配 15–30 只母鸡；闭锁白来航核群本就只有 Ne ≈ 40–100，',
                '若只顾着拿 ssGBLUP 前 5 名同家系兄弟公鸡大扩繁，两三代内全群近交增量 ΔF 会狂飙至 1.5%+ 引爆弱雏与死胎！'), GOLD_INK)
    smart_card(s, 842, 468, 678, 174, MINT, '最优贡献选择（OCS）：用基因组矩阵 G 替代系谱 A 控近交',
               ('以最大化群体期望育种值 cᵀû 为目标，强行加上基因组平均共祖上限约束：½ cᵀ G c ≤ C_target（锁死 ΔF ≤ 0.5% / 代）；',
                '因 G 能穿透系谱看见同胞间实际共享片段重合率，拦截隐性近交远胜纯系谱法！'), TEAL)
    smart_card(s, 842, 660, 678, 154, PALE, '保种地方蛋鸡特殊法则',
               ('针对非商业高选育地方保种鸡群，权重彻底切向最小化 ½ cᵀ G c 共祖（POCS）以锁定最大等位基因丰富度。',), MUTED)

    s.foot('蛋鸡饲料占总成本 60%–70%；商业纯系国际通行安全红线要求每世代近交增量 ΔF ≤ 0.5%–1.0% (Ne ≥ 50–100)。')
    return s.save(dict(
        feed_cost_share_pct=[60, 70],
        rfi_covariates=['metabolic BW^0.75', 'delta BW', 'egg mass EM'],
        max_delta_f_pct=0.5,
    ))


def chickengtex_and_hepatic_skew():
    s = PoultrySVG('13-09-chickengtex-and-hepatic-vtg-skew.svg',
                   'ChickenGTEx 顺式调控与开产母鸡肝脏 VTG 转录大偏斜陷阱',
                   'ChickenGTEx 囊括 28 组织 ~297 万 cis-eQTL；开产肝 VTG/APOVLDLII 劫持过半测序通量致常规标准化全面假下调', 920)
    pair(s, 678,
         ('ChickenGTEx & FAANG：把非编码 GWAS 峰锚定靶基因', '28 核心组织（>7,000 样本）与 ENSGALG / LOC 直系同源映射'),
         ('Bulk RNA-seq 排雷：蛋鸡肝脏“卵黄前体转录劫持”效应', 'VTG1/2/3 与 APOVLDLII 压垮文库比例，引发常规 TPM/TMM 失真'))

    smart_card(s, 78, 266, 678, 184, SKY, 'ChickenGTEx（FarmGTEx 门户）核心资源规格',
               ('• 整合超 7,000 份高质量转录组与对应全基因组，精细刻画 28 个核心组织的调控版图；',
                '• 共计产出 ~297 万个蛋白编码 cis-eQTL，同步覆盖 lncQTL、剪接 sQTL 与 3′aQTL；',
                '• 配套鸡 FAANG 染色质开放（ATAC）与 H3K27ac 加强 GWAS 非编码共定位（coloc/SMR）精度！'), BLUE)
    smart_card(s, 78, 468, 678, 174, SAND, '跨物种工具富集踩坑：ENSGALG 与 LOC 占位基因名丢 30% 信号',
               ('鸡注释中存在大量尚未赋名标准 Symbol 的 ENSGALG / LOC 编号；',
                '跑人类通路富集库前必须经 Ensembl BioMart / g:Profiler 直系同源映射，并校验 1 对多旁系基因导致的分母膨胀！'), GOLD_INK)
    smart_card(s, 78, 660, 678, 154, PALE, '组织对齐法则',
               ('产蛋、蛋壳与脂肪肝调控优先查阅 ChickenGTEx 中的卵巢、输卵管/子宫、肝脏与下丘脑面板。',), MUTED)

    smart_card(s, 842, 266, 678, 198, ROSE, '开产期肝脏 RNA-seq 极度组分偏斜（Compositional Skew）灾难',
               ('在雌二醇飙升驱动下，仅仅 VTG1/2/3、APOVLDLII、APOB 等极少数卵黄前体基因即可占据整个肝脏文库总测序量的 50%+！',
                '当总测序深度固定为 40M reads 时，其余所有维持绝对转录量不变的正常糖脂代谢看家基因，',
                '在 TPM 和未校偏的常规相对尺度下被强制摊薄腰斩——产生“全肝几乎一切其余通路均显著假下调”的荒唐幻觉！'), CORAL)
    smart_card(s, 842, 482, 678, 166, MINT, '正确纠偏方案：ERCC Spike-in 或剥离 Top 卵黄基因重算 sizeFactor',
               ('1. 湿实验提前滴加外源等量 ERCC Spike-in 校准绝对转录量增长；',
                '2. 干实验排除 Top 5 极端卵黄高表达基因，用剩余背景稳健基因子集重新估计 DESeq2 sizeFactor / edgeR TMM！'), TEAL)
    smart_card(s, 842, 666, 678, 148, SAND, '脂肪肝出血综合征（FLHS）对比警示',
               ('在比较高产健康肝 vs FLHS 病肝或停产鸡时，未核查组分偏斜几乎必定误读调控方向。',), GOLD_INK)

    s.foot('ChickenGTEx: ~2.97M cis-eQTLs across 28 tissues (>7,000 RNA-seq); 肝卵黄偏斜同理适用于强烈分泌蛋白爆发组织。')
    return s.save(dict(
        chickengtex=dict(tissues=28, rna_seq_samples=7000, cis_eqtls_million=2.97),
        hepatic_skew_genes=['VTG1', 'VTG2', 'VTG3', 'APOVLDLII', 'APOB'],
    ))


def nucleated_rbc_scrna():
    s = PoultrySVG('13-09-avian-nucleated-rbc-scrna-trap.svg',
                   '全鸟类单细胞第一杀手：鸡红细胞有核导致的 ACK 裂解失效与 HBA1/HBAD 污染',
                   '哺乳成熟红细胞无核，而鸡成熟红细胞终身有核且满载血红蛋白 mRNA；未除红与不去 Soup 将直接毁灭 10x scRNA/snRNA 数据', 920)
    pair(s, 678,
         ('生物学鸿沟：鸡红细胞保留完整细胞核与活跃转录组！', '传统哺乳类 ACK 裂解失败；连 snRNA-seq 抽核也会被红细胞核挤爆'),
         ('从湿实验 Ficoll 到干实验 SoupX 四步标准化排雷闭环', '强制监控 pct_counts_hb (HBA1/HBAD/HBE1) 并数学洗脱背景“汤”'))

    smart_table(s, (78, 232, 492, 756), 270, 68,
                ('环节特征', '哺乳动物（人 / 鼠）', '蛋鸡 / 鸟类实战现实'),
                [('成熟红细胞状态', '完全脱核且残余 RNA 极少', '终身保有完整细胞核与活跃血红蛋白基因'),
                 ('ACK 红细胞裂解', '数分钟高效裂解清除干净', '常规 ACK 裂解常失效或反伤免疫白细胞'),
                 ('组织 / 血液 10x', '极少数红系残留易过滤', '可抢占 50%–85% 液滴并破损泄海量 Soup'),
                 ('冻存抽核 snRNA', '几乎彻底规避成熟红细胞', '因红细胞有核，照样连核一起抽进上机！')],
                color=CORAL, highlights=(0, 3), font_size=15)

    smart_card(s, 78, 594, 678, 220, ROSE, '破损“RNA 汤”（Ambient Soup）污染机制',
               ('卵巢/肝脏解离时极脆的有核红细胞破裂，将海量 HBA1、HBAD、HBE1 mRNA 播撒到细胞悬液中；',
                '10x 凝胶珠把这些游离 RNA 装入每一颗正常的颗粒细胞与巨噬细胞液滴，引发全局假共表达，甚至伪造跨细胞沟通假象！',), CORAL)

    steps = [
        (268, 126, MINT, TEAL, '防线 1：湿实验改用禽源 Ficoll 密度梯度离心 + 死细胞磁性去除',
         ('血液或富血组织制备悬液优先通过调配密度的 Ficoll 精准分离白细胞/实质细胞层与沉底有核红细胞。',)),
        (412, 126, SKY, BLUE, '防线 2：单细胞 QC 增加鸡血红蛋白占比强制门槛 pct_counts_hb',
         ('与 pct_counts_mt 并列计算 HBA1/HBAD/HBE1/HBBA 总占比，高于红线（如 >10%–20%）即标出预警！',)),
        (556, 126, BLUE, BLUE, '防线 3：数学去环境污染汤 —— SoupX / DecontX / CellBender',
         ('依据空液滴（Empty droplets）中漂浮的 HBA1/HBAD 比例模型反推并从每个真实细胞计数矩阵扣除残留背景！',)),
        (698, 116, SAND, GOLD_INK, '防线 4：显式剔除红系簇并做 SVA/RUV 协变量检查',
         ('非造血研究应在初步聚类后完整隔离红系细胞簇；作细胞通讯与发育拟时序前复核无血红蛋白残留驱动假分裂。',)),
    ]
    for top, h, fill, ink, title, lines in steps:
        smart_card(s, 842, top, 678, h, fill, title, lines, ink)

    s.foot('禽类 nRBC 高表达 HBA1 / HBAD / HBE1；snRNA-seq 在鸡同样会捕获大量红细胞核，必须靠梯度+SoupX清洗。')
    return s.save(dict(
        avian_nrbc_markers=['HBA1', 'HBAD', 'HBE1', 'HBBA'],
        decontamination_tools=['Ficoll gradient', 'SoupX', 'DecontX', 'pct_counts_hb QC'],
        snrna_also_affected=True,
    ))


def chr16_mhc_and_alv():
    s = PoultrySVG('13-10-chr16-minimal-mhc-and-alv-nhe1.svg',
                   '蛋鸡抗病遗传双支柱：Chr16 极简 MHC-B (92 kb) 与 ALV-J 净化 / chNHE1 W38',
                   'Chr16 核心 MHC-B 仅 ~92 kb / 19 基因（为人 HLA 1/40）直接主宰马立克 B21/B19 抗性；ALV 生信鉴伪必盯 env 与 chNHE1 W38', 920)
    pair(s, 678,
         ('Chr16 极简必需 MHC-B (~92 kb, 19 基因) 与 MDV 抗性', '少冗余致单一主单倍型直接定生死：B21 抗病 vs B19 易感'),
         ('禽白血病（ALV）生信去伪与受体 chNHE1 W38 基因阻断', '禁凭保守 gag/pol 乱报阳；精准锁定亚群 env 与宿主 W38 缺失'))

    smart_card(s, 78, 266, 678, 174, SKY, '第 16 号微染色体进化奇迹：极简必需 MHC-B（Kaufman 1999）',
               ('人 HLA 绵延近 4 Mb 数百基因；鸡 MHC-B（BF-BL 区）却被极限压缩到仅约 92 kb、19 个基因（人 HLA 的 1/40）！',
                '缺乏庞大冗余基因库令鸡主要依赖单一占优Ⅰ类（BF2）与Ⅱ类（BLB2）分子对抗病原协同进化。'), BLUE)
    smart_card(s, 78, 458, 678, 174, MINT, '马立克病病毒（MDV）T 细胞肿瘤生死单倍型：B²¹ vs B¹⁹',
               ('经典攻毒与蛋鸡育种跟踪实证：B²¹ 单倍型展现极强广谱遗传抗病力与肿瘤免疫清除率；',
                '相反 B¹⁹（与 B¹³）呈现极度易感，暴露出极简 MHC 与病原高度一对一锁定效应！'), TEAL)
    smart_card(s, 78, 650, 678, 164, SAND, 'MHC-B 短读长分型坑',
               ('BF1/BF2 及 BLB1/BLB2 旁系高度近似叠加高 GC，普通芯片易丢失；须借助专门 90–120 位点 MHC 面板或长扩增子定相。',), GOLD_INK)

    smart_card(s, 842, 266, 678, 184, ROSE, '禽白血病（ALV）种源净化头号误判：拿 gag/pol 误报内源假阳性！',
               ('正常鸡染色体自带海量内源逆转录病毒片段（ev / EAV-HP），其保守 gag/pol 序列与致病性 ALV-J/A/B 极似！',
                '直接拿病毒全长跑 Kraken2/BLAST 会让 100% 健康鸡背锅！必须严格只比对高变包膜基因 env (gp85) 与外源 U3 LTR 断点！'), CORAL)
    smart_card(s, 842, 468, 678, 174, MINT, '从监测净化跃迁至基因本质抗性：chNHE1 W38 位点',
               ('ALV-J 入侵蛋鸡细胞的唯一必需表面受体是钠氢交换体 1（chNHE1）胞外第一环第 38 位色氨酸（W38）；',
                '通过 CRISPR 精准删除 W38（或筛选 TVA/TVB 抗性受体基因型）可赋予鸡只 100% 先天抵抗力！'), TEAL)
    smart_card(s, 842, 660, 678, 154, PALE, '原种鸡净化双保险',
               ('结合体细胞新插入位点（LTR 嵌入非固有染色体断口）追踪外源新发整合与垂传路径，彻底清零种蛋污染源。',), MUTED)

    s.foot('Kaufman et al., Nature 1999 (MHC-B ~92 kb, 19 genes); chNHE1 W38 为抗 ALV-J 精准分子育种靶点。')
    return s.save(dict(
        mhc_b=dict(chr='chr16', size_kb=92, genes=19, scale_vs_human_hla='1/40', resistant='B21', susceptible='B19'),
        alv_target=dict(receptor='chNHE1', residue='W38', subgroup='ALV-J', distinguish_by=['env gp85', 'U3 LTR', 'de_novo_LTR_breakpoints']),
    ))


def cecal_oviduct_salmonella():
    s = PoultrySVG('13-10-layer-cecal-oviduct-salmonella-axis.svg',
                   '蛋鸡“盲肠–输卵管–蛋壳”微生物组：钙吸收、有核宿主去污染与沙门氏菌防线',
                   '短链脂肪酸促老龄鸡高产钙吸收；输卵管鸟枪测序中高达 85–98% reads 为有核宿主 DNA，需全剔除并严防肠炎沙门氏菌', 920)
    pair(s, 678,
         ('盲肠微生物组与产蛋后期钙代谢 / 蛋壳硬度轴', '极短肠道靠成对盲肠产生 SCFA 降 pH 提高膳食钙利用'),
         ('低生物量输卵管–蛋品鸟枪法除污与沙门氏菌垂直拦截', '必含 chrW+MT 去核宿主 85–98% DNA 与空白控防 Kitome 假菌'))

    smart_card(s, 78, 266, 678, 174, MINT, '第一站：成对盲肠（Ceca）发酵与老龄蛋鸡壳质增益',
               ('蛋鸡小肠排空极快（2–4 小时），发酵主力退守成对盲肠；',
                '厚壁菌/拟杆菌生成丁酸、乙酸等短链脂肪酸（SCFA）酸化肠腔，提高 70–100 周龄高产母鸡的钙离子主动吸收！'), TEAL)
    smart_card(s, 78, 458, 678, 174, SKY, '第二站：输卵管–泄殖腔生态位与“生物量极低 + 高宿主背景”冲突',
               ('输卵管峡部/子宫粘膜菌群生物量比盲肠低数个数量级，而刮拭脱落上皮连带鸡有核红细胞',
                '让原始全基因组鸟枪法 reads 中高达 85%–98% 全是鸡本身 DNA！'), BLUE)
    smart_card(s, 78, 650, 678, 164, ROSE, '蛋品公共卫生死敌：肠炎沙门氏菌（S. Enteritidis）垂直定植',
               ('不同于壳表沾粪污染，S. Enteritidis 可直接长期定植于输卵管上皮进而垂直包裹入完好无损鲜蛋内部！',), CORAL)

    smart_card(s, 842, 266, 678, 184, SAND, '输卵管 / 蛋壳微生物组防伪四步流程',
               ('1. 湿实验采用微量微生物特异性宿主脱除试剂并必加无菌空气/缓冲液空白对照（Blank Control）；',
                '2. 干实验利用 Bowtie2/minimap2 对准完整鸡基因组（务必纳入 chrW + 线粒体 MT 与最新点染色体）双端彻底斩除宿主；',
                '3. 低丰度 16S/鸟枪跑 decontam 剥离试剂盒污染源“Kitome”，防伪造虚高菌属关联。'), GOLD_INK)
    smart_card(s, 842, 468, 678, 174, MINT, '联合宿主的微生物全基因组关联（MWAS）闭环',
               ('把盲肠丁酸合成通路丰度、输卵管定植抗性表型连同宿主抗病通路（SLC11A1 / TLR4）SNP 合并入模，',
                '筛选“既抗沙门氏菌定植又支撑后期硬壳钙稳态”的蛋鸡核心微生态组合！'), TEAL)
    smart_card(s, 842, 660, 678, 154, PALE, '环境变量必控项',
               ('日粮钙磷比、笼养 vs 地面垫料散养与采血/采拭日龄强影响菌群β多样性，不可遗漏协变量。',), MUTED)

    s.foot('输卵管等低生物量禽类样本宿主比例常达 85%–98%，漏除 chrW 或点染色体易诱发 Kraken2 跨界误标。')
    return s.save(dict(
        transit_hours=[2, 4],
        host_dna_pct=[85, 98],
        pathogen='Salmonella Enteritidis',
        gates=['Include chrW + MT in host index', 'Blank controls + decontam', 'SCFA caecal calcium axis'],
    ))


FIGURES = (
    four_way_cross_rpc,
    ccps_boa_models,
    rooster_ssgblup,
    rfi_and_ocs,
    chickengtex_and_hepatic_skew,
    nucleated_rbc_scrna,
    chr16_mhc_and_alv,
    cecal_oviduct_salmonella,
)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--audit', type=Path, help='render PNG previews and write a geometry audit report')
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    paths = [figure() for figure in FIGURES]
    if args.audit:
        return 0 if audit(paths, args.audit, prefix='poultry-g710-preview-') else 1
    for path in paths:
        print(path.name)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
