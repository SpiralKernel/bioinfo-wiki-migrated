#!/usr/bin/env python3
"""Build six editable teaching SVGs for Topic 18 Chapters 03–04."""

from argparse import ArgumentParser
import sys
import xml.etree.ElementTree as ET

sys.dont_write_bytecode = True

from plot_meta_g12 import normalize_description
from plot_spatial_g12 import audit, smart_card
from plot_struct_g34 import (
    BLUE, CORAL, GOLD_INK, INK, MINT, MUTED, PALE, ROOT, ROSE,
    SAND, SKY, TEAL, SVG as StructSVG, axes, center, key, pair,
)

OUT = ROOT / '18-系统生物学与代谢通量建模/assets'


class SysBioSVG(StructSVG):
    def save(self, model):
        self.model(model)
        normalize_description(self.root)
        ET.indent(self.root, space='  ')
        path = OUT / self.name
        ET.ElementTree(self.root).write(path, encoding='utf-8', xml_declaration=True)
        return path


def single_double_ko():
    s = SysBioSVG('18-03-single-vs-double-knockout-synthetic-lethality.svg',
                  '合成致死（Synthetic Lethality）与基因敲除筛选及 Gap-filling 同源边界',
                  '单敲基因 A 或 B 靠并行旁路仍可维持近 100% 生长，同时双敲 A+B 则生长瞬间归零（SL 抗肿瘤靶点）；Gap-filling 填补反应须经 BLASTP/Pfam 审核', 920)
    pair(s, 678,
         ('单基因缺失 vs 合成致死（Synthetic Lethality）双基因绝杀', '肿瘤预先天然突变丢掉 A 时，单药阻断 B 即完成特异性选择杀伤'),
         ('必需基因依赖培养基边界与 Gap-filling 填补审计红线', '营养富集 LB vs 限糖基培养基差异巨大；严禁凭空硬填跨物种假反应'))

    smart_card(s, 78, 266, 678, 286, ROSE, 'COBRApy 虚拟敲除生长比预测（WT vs ΔA vs ΔB vs ΔAΔB）', (), CORAL)
    xp, yp = axes(s, 188, 350, 440, 116, [0, 1, 2, 3], [0, 60, 120], 3.5, 138, '基因敲除扰动组别', '相对野生型生长率 %', xmin=0)
    for x0, val, fill, lbl in [(0.5, 100, BLUE, 'WT: 100%'), (1.3, 94, TEAL, 'ΔA: 94%'), (2.1, 92, TEAL, 'ΔB: 92%'), (2.9, 0, CORAL, 'ΔAΔB: 0% (SL!)')]:
        bx = xp(x0) - 24
        by = yp(val)
        s.rect(bx, by, 48, max(yp(0) - by, 4), fill, r=4, opacity=0.88)
        center(s, xp(x0), by - 8, lbl, 11, fill, 700)

    smart_card(s, 78, 572, 678, 224, SKY, '核心判别阈值与培养基高度依存性警示',
               ('• 常规定义：若扰动后比生长速率 v_KO / v_WT < 5%–10% 即判为必需或合成致死；',
                '• 强烈依赖模拟培养基摄取边界：同一基因在最低限葡萄糖培养基上是生死必需，',
                '  一旦打开全套氨基酸/核苷酸培养基摄取门就变成完全非必需（旁路绕入）！'), BLUE)

    smart_card(s, 842, 266, 678, 252, MINT, '为什么合成致死基因对（SL Pairs）是精准抗癌与抗菌金矿？',
               ('• 若直接敲除本身也是正常人体必需的高重要中心基因，全身毒性往往不可接受；',
                '• 如果肿瘤微演化已先天然丢失了基因 A（如特定抑癌或代谢旁路缺失），此时',
                '  只需研发针对补偿旁路基因 B 的小分子抑制剂，即可在肿瘤细胞产生 ΔAΔB 致死，',
                '  同时因正常细胞还好好留着基因 A 而几乎全无毒性！'), TEAL)

    smart_card(s, 842, 538, 678, 258, SAND, 'Gap-filling 缺口填补的“防作弊审查”红线',
               ('• 当初建模型无法产生某个必需前体时，Gap-filling 算法从参考大全里挑出最少',
                '  几个反应填进图里强行恢复生长；',
                '• 绝对禁忌：绝不盲信算法输出！必须提取该填补反应对应的参考蛋白序列在本地',
                '  基因组跑一次 BLASTP / HMMER Pfam 弱同源确认确实有潜在编码序列支持！'), GOLD_INK)

    s.foot('COBRApy single_gene_deletion & double_gene_deletion; synthetic lethality threshold <5-10% WT growth.')
    return s.save(dict(
        essentiality_cutoff_pct=[5, 10],
        synthetic_lethality=True,
        gapfilling_requires=['BLASTP', 'Pfam'],
    ))


def optknock_bilevel():
    s = SysBioSVG('18-03-optknock-bilevel-growth-coupling.svg',
                  '代谢工程双层优化 OptKnock（Burgard 2003）：消除高产与生长矛盾',
                  '单靠最大化产物 FBA 会算出零生长废解；OptKnock 外层敲除 2–5 个副产物基因，逼迫内层追求最高生长的菌株必须协同耦合分泌高额工业产物', 920)
    pair(s, 678,
         ('错误直觉：直接设定 max v_product 产出“零生长假最优”', '细胞自然选择只想自我倍增，不敲除旁路绝不会白白浪费碳去造工业品'),
         ('OptKnock 双层嵌套：外层焊死逃逸出口，内层自动生长偶联', '生长包络线（Production Envelope）底线直接斜向上抬高！'))

    smart_card(s, 78, 266, 678, 286, MINT, '生长包络线对比（Production Envelope）：野生型 vs OptKnock 改造株', (), TEAL)
    xp, yp = axes(s, 178, 350, 290, 116, [0, 0.5, 1.0], [0, 10, 20], 1.1, 22, '比生长速率 v_Biomass (/h)', '目标物分泌 v_Prod', xmin=0)
    wt_env = [(0.0, 20), (0.5, 16), (0.98, 2), (0.98, 0), (0.0, 0)]
    ok_env = [(0.0, 0), (0.35, 6), (0.72, 15), (0.72, 12), (0.0, 0)]
    s.poly([(xp(x), yp(y)) for x, y in wt_env], CORAL, 2.5, dash='6 4')
    s.poly([(xp(x), yp(y)) for x, y in ok_env], BLUE, 3)
    key(s, 498, 382, '野生型: 最快生长产0!', CORAL)
    key(s, 498, 414, 'OptKnock: 越长越高产!', BLUE)

    smart_card(s, 78, 572, 678, 224, SKY, '为什么“生长偶联（Growth Coupling）”在实验室自适应演化里威力无穷？',
               ('• 如果产生物与生长毫不挂钩，发酵传几代细菌一旦出现失去工程质粒的野生回复',
                '  突变体，后者长得更快瞬间统治全罐；',
                '• 经 OptKnock 改造后，“产该分子是菌株平衡 NADH 或回吐辅酶继续生长的唯一通道”，',
                '  人工定向实验室进化（ALE）传代只会把它挑得越长越快且产量越来越狂！'), BLUE)

    smart_card(s, 842, 266, 678, 252, SAND, 'OptKnock（Burgard 等, Biotechnol Bioeng 2003）双层 MILP 数学架构',
               ('• 外层（代谢工程师决策，Mixed-Integer 选 2–5 个最小敲除基因集合 y_j ∈ {0,1}）：',
                '    最大化 目标化工品分泌速率 max v_chemical',
                '• 受制于内层（微生物自身进化规律）：',
                '    在已敲除这些阀门后的子网络上，细胞自私求解 max v_biomass！'), GOLD_INK)

    smart_card(s, 842, 538, 678, 258, ROSE, '使用前置条件：绝对不可带入能量循环 EGC 漏洞',
               ('• 如网络尚未先通过 MEMOTE 清掉无中生有产 ATP 循环，OptKnock 极易抓出荒诞的',
                '  无效绕环路径当成偶联出口！先确保无循环再利用 OptKnock / OptForce 寻靶。'), CORAL)

    s.foot('Burgard et al., Biotechnol Bioeng 2003 (OptKnock bilevel strain design & growth-coupled production envelopes).')
    return s.save(dict(
        optknock_ref='Burgard et al., Biotechnol Bioeng 2003',
        knockouts_typical=[2, 5],
        growth_coupled=True,
    ))


def flux_sampling():
    s = SysBioSVG('18-03-flux-sampling-achr-optgpsampler.svg',
                  '无特定生长目标下的通量空间解析：ACHR 与 OptGpSampler 均匀采样',
                  '成熟脑神经或心肌细胞不以最大化倍增生长为目标；ACHR 与 OptGpSampler 在实验境界限定的多面体里随机抽样 5,000–10,000 次得各反应分布', 920)
    pair(s, 678,
         ('超越单目标优化：分化组织并非“分裂越快越好”', '强行拿微生物 max biomass 套在成熟肝脑神经元极其荒诞'),
         ('可行多面体均匀随机游走（ACHR / OptGpSampler）', '把每条反应从一个冰冷单数值扩展成严谨可比的概率密度曲线'))

    smart_card(s, 78, 266, 678, 286, SKY, '多组学条件对比：两组采样通量概率密度曲线偏移直观检验（KS Test）', (), BLUE)
    xp, yp = axes(s, 178, 350, 290, 116, [0, 5, 10, 15], [0, 50, 100], 16, 115, '反应通量 (mmol/gDW/h)', '采样密度 %', xmin=0)
    ctrl_d = [(1, 2), (3, 18), (5, 86), (7, 36), (9, 6), (12, 1)]
    trt_d = [(5, 2), (7, 16), (9.5, 78), (12, 42), (14, 10), (15, 2)]
    s.poly([(xp(x), yp(y)) for x, y in ctrl_d], TEAL, 3)
    s.poly([(xp(x), yp(y)) for x, y in trt_d], CORAL, 2.8, stroke_dasharray='6 4')
    key(s, 498, 382, '正常组织采样分布', TEAL)
    key(s, 498, 414, '疾病样本整体右移', CORAL)

    smart_card(s, 78, 572, 678, 224, MINT, '为什么在无生长目标下还能框定出这么清晰的差异空间？',
               ('• 即使不填 BOF 最大化假设，实测血液/培养基糖耗、氧耗与乳酸分泌边界',
                '  以及结合单细胞/Bulk RNA-seq 表达式缩放的酶上限约束，已经把可行解高维多面体',
                '  修剪得高度紧凑；均匀随机采样即可敏锐暴露潜在分流偏移与互作相关性！'), TEAL)

    smart_card(s, 842, 266, 678, 168, SAND, 'ACHR vs OptGpSampler（Megchelenbrink 2014）采样架构对比',
               ('• ACHR (Artificial Centering Hit-and-Run)：自适应沿伸展主轴加速抽样方向；',
                '• OptGpSampler：改进多步预热并支持多核心完全并行抽样，收敛快、消除自相关！'), GOLD_INK)
    smart_card(s, 842, 452, 678, 168, SKY, '核心实战超参标准：抽样点数 n = 5,000–10,000 & 稀疏化（Thinning）',
               ('• 在 COBRApy 执行 cobra.sampling.sample(model, n=5000, thinning=100)；',
                '• Thinning 每隔 100 步记录 1 次，保障采样样本真正摆脱前后依赖达到近似独立！'), BLUE)
    smart_card(s, 842, 638, 678, 158, PALE, '采样分布验证收敛指标',
               ('• 建议跑两条不同起点随机链核对各反应均值偏移或 Geweke 诊断已充分混合平稳。',), MUTED)

    s.foot('Megchelenbrink et al., PLoS One 2014 (OptGpSampler); ACHR flux sampling in COBRApy.')
    return s.save(dict(
        samplers=['ACHR', 'OptGpSampler'],
        sampler_ref='Megchelenbrink et al., PLoS One 2014',
        typical_n_samples=[5000, 10000],
    ))


def isotopomer_13c_splitting():
    s = SysBioSVG('18-04-13c-isotopomer-splitting-parallel-pathways.svg',
                  '13C 同位素代谢流示踪原理：[1,2-13C2]-葡萄糖解析平行与可逆途径',
                  '仅凭糖耗速率 FBA 无法分辨糖酵解 EMP 与磷酸戊糖 oxPPP 分流比；[1,2-13C2]-葡萄糖经 EMP 生成 M+2 丙酮酸而经 oxPPP 脱 C1 生成 M+1 丙酮酸', 920)
    pair(s, 678,
         ('纯质量守恒盲区：EMP 与 oxPPP 在化学式上互为黑箱', '消耗同样 1 分子葡萄糖并产出还原力/丙酮酸，外部计量分不清谁走几成'),
         ('[1,2-13C2]-葡萄糖重碳原子裂分指纹：M+2 vs M+1', '用质谱精准测定质量同位素异构体分布 MID 反推胞内绝对碳分流比'))

    smart_card(s, 78, 266, 678, 286, SKY, '碳骨架裂变图解：同一颗 [1,2-13C2]-葡萄糖（1,2 位挂重碳 ●）双路命运', (), BLUE)
    s.rect(112, 344, 210, 44, SAND, r=6, stroke=GOLD_INK, stroke_width=2)
    center(s, 217, 371, '[1,2-13C2] 葡萄糖: ●-●-○-○-○-○', 12, GOLD_INK, 700)

    s.line(326, 356, 390, 336, BLUE, 2.5, arrow=True)
    s.rect(396, 316, 316, 44, SKY, r=6, stroke=BLUE, stroke_width=2)
    center(s, 554, 343, 'EMP 糖酵解: 直接劈半 → M+2 丙酮酸 (●●○)', 12, BLUE, 700)

    s.line(326, 378, 390, 412, TEAL, 2.5, arrow=True)
    s.rect(396, 392, 316, 56, MINT, r=6, stroke=TEAL, stroke_width=2)
    center(s, 554, 416, 'oxPPP 氧化途径: 脱去 C1 重碳变成 ●CO2！', 12, TEAL, 700)
    center(s, 554, 438, '回流再编重组 → 特征产生 M+1 丙酮酸 (●○○)', 12, CORAL, 700)
    s.text(112, 504, '• 只需要测量胞内乳酸或丙酮酸在 GC-MS / LC-MS 上 M+1 vs M+2 峰面积占比，精确直算通路比！', 12, INK, weight=700)

    smart_card(s, 78, 572, 678, 224, MINT, '同位素还能看破最隐蔽的“正逆双向快速交换流（Exchange Flux）”',
               ('• 某些反应（如净流率只有 v_net = 1 单位，但其实正反应冲过去 50、逆反应',
                '  同时又冲回来 49！）在传统代谢学里完全隐身；重同位素混合洗牌的快慢直接',
                '  暴露这股惊人的 50 vs 49 双向交换底流！'), TEAL)

    smart_card(s, 842, 266, 678, 286, SAND, '实测丙酮酸 Mass Isotopomer Distribution (MID) 质谱图谱对照', (), GOLD_INK)
    xp, yp = axes(s, 962, 350, 420, 116, [0, 1, 2, 3], [0, 45, 90], 3.5, 102, '重同位素增量 (M + k)', '占总丙酮酸摩尔比 %', xmin=-0.3)
    for m_k, val, fill, lbl in [(0, 58, MUTED, 'M+0: 58%'), (1, 14, CORAL, 'M+1(PPP): 14%'), (2, 28, BLUE, 'M+2(EMP): 28%')]:
        bx = xp(m_k) - 24
        by = yp(val)
        s.rect(bx, by, 48, yp(0) - by, fill, r=4, opacity=0.88)
        center(s, xp(m_k), by - 8, lbl, 11, fill, 700)

    smart_card(s, 842, 572, 678, 224, PALE, '实验前务必用 13C-MFA 算法预先模拟最佳示踪剂组合！',
               ('• [1,2-13C2]-Glc 对分离糖酵解/PPP 最敏；而追踪线粒体谷氨酰胺回补与还原羧化',
                '  （癌细胞常用）则须换用 [U-13C5]-谷氨酰胺或 [1-13C]-谷氨酰胺配对组合！'), MUTED)

    s.foot('13C-MFA resolves parallel EMP (M+2) vs oxPPP (M+1) pathways and reversible exchange fluxes via MID.')
    return s.save(dict(
        tracer='[1,2-13C2]-Glucose',
        emp_signature='M+2',
        oxppp_signature='M+1',
    ))


def antoniewicz_emu():
    s = SysBioSVG('18-04-antoniewicz-emu-decomposition.svg',
                  '基本代谢单元 EMU（Antoniewicz 2007）：打破同位素组合指数级维数灾难',
                  '完整同位素异构体随碳原子数呈 2^k 爆炸致百万方程；EMU 只从实际质谱测量碎片反向追踪最小原子子集网络并按尺寸分层解耦降维百千倍', 920)
    pair(s, 678,
         ('组合指数噩梦：Full Isotopomers (2^k) 变量爆炸', '6 碳含 64 种、16 碳脂肪酸竟飙升 65,536 种，方程联立破百万'),
         ('Antoniewicz（2007）EMU 框架：只算必算之原子子集', '反向追踪图谱＋按尺寸 Size 解耦，将方程总数暴力压缩几个数量级'))

    smart_card(s, 78, 266, 678, 286, ROSE, '方程变量数量级断崖式压缩（中心碳加脂肪酸网络示意）', (), CORAL)
    xp, yp = axes(s, 188, 350, 440, 116, [0, 1, 2, 3], [0, 4, 8], 3.3, 9.2, '建模数学表征体系', '方程维数数量级 log10(N)', xmin=0)
    for x0, val, fill, lbl in [
        (0.55, 5.2, CORAL, 'Full Isotopomer ~10⁵'),
        (1.55, 2.3, GOLD_INK, 'Cumomer ~10³'),
        (2.55, 1.5, TEAL, 'EMU 分解仅 ~10²!'),
    ]:
        bx = xp(x0) - 28
        by = yp(val)
        s.rect(bx, by, 56, yp(0) - by, fill, r=4, opacity=0.88)
        center(s, xp(x0), by - 8, lbl, 10, fill, 700)

    smart_card(s, 78, 572, 678, 224, SKY, '什么是 Elementary Metabolite Unit (EMU)？',
               ('• 定义：为了计算实验中某个具体可测质谱碎片的质量分布 MID，在全网中',
                '  真正必须跟踪其碳迁移历史的那个“最小碳原子任意组合子集”！',
                '• 凡是与实测观测端子集在原子转移链上毫不交集的其余长链碳排布一概抛弃不建方程！'), BLUE)

    smart_card(s, 842, 266, 678, 252, MINT, 'EMU 两大降维神技（Antoniewicz et al., Metab Eng 2007）',
               ('1. 逆向拓扑追溯（Network Tracing）：由已知测得的终点碎片反向倒查前体原子；',
                '2. 按原子个数“Size”级联解耦（Decoupled Subsystems）：',
                '   Size 1 (单碳 EMU) → 独立求完 → 喂给 Size 2 (双碳聚合卷积) → 再喂 Size 3！',
                '   瞬间把耦合巨无霸大矩阵肢解成一系列微型极速解线性方程链！'), TEAL)

    smart_card(s, 842, 538, 678, 258, PALE, '支撑起现代全部通用 13C/2H/15N-MFA 计算软件生态',
               ('• 当今标准工业与学术黄金工具包（如 INCA、Metran、OpenFLUX2）内核清一色',
                '  采用 EMU 分解算法，使全中心碳流率非线性最小二乘迭代与置信区间蒙特卡洛',
                '  （Monte Carlo / Parameter Continuation）在普通笔记本上几秒极速完成！'), MUTED)

    s.foot('Antoniewicz et al., Metab Eng 2007 (Elementary Metabolite Units EMU framework, INCA/Metran core).')
    return s.save(dict(
        emu_ref='Antoniewicz et al., Metab Eng 2007',
        isotopomer_scaling='2^k',
        software=['INCA', 'Metran', 'OpenFLUX2'],
    ))


def inst_mfa_pools():
    s = SysBioSVG('18-04-inst-mfa-nonstationary-pools.svg',
                  '非稳态同位素代谢流 INST-MFA 与池大小测定及血清稀释排雷',
                  '光自养 13CO2 稳态全标失分辩力须靠 INST-MFA 测量秒/分钟级爬坡曲线；拟合前必先校正 1.1% 天然丰度并加建未标稀释项过 χ² 检验', 920)
    pair(s, 678,
         ('经典稳态 13C-MFA 失灵处：光自养或超慢超大池', '吃单一 13CO2 等到稳态全体变成 100% 重碳再也区分不出路径'),
         ('INST-MFA（非稳态动力学示踪）与必除混杂因子', '秒/分钟时间序列 ODE 拟合同步测流量 v 与胞内代谢池 C 尺寸'))

    smart_card(s, 78, 266, 678, 286, SKY, '时间序列爬坡动力学曲线：同一总流率 v，大池 vs 小池爬升速度大不同！', (), BLUE)
    xp, yp = axes(s, 165, 350, 265, 116, [0, 5, 10, 15], [0, 50, 100], 16, 115, '取样时间 (min)', '富集度 %', xmin=0)
    fast = [(0, 0), (1.5, 52), (3, 76), (6, 91), (10, 96), (15, 97)]
    slow = [(0, 0), (2, 16), (5, 38), (9, 62), (12, 74), (15, 82)]
    s.poly([(xp(x), yp(y)) for x, y in fast], TEAL, 3)
    s.poly([(xp(x), yp(y)) for x, y in slow], CORAL, 2.8, stroke_dasharray='6 4')
    key(s, 462, 382, '小池 (周转 τ=v/C 快)', TEAL)
    key(s, 462, 414, '大池/稀释 (爬坡慢)', CORAL)

    smart_card(s, 78, 572, 678, 224, MINT, 'INST-MFA 独特物理回报：直接解锁绝对池容量 C 与通量 v 联合推断',
               ('• 通过求解 d(M·C)/dt = 进流标定 - 出流带走 的 EMU 一阶 ODE 系统；',
                '• 因为爬坡时间常数正比于池容量 C / 反应流率 v，INST-MFA 既能算净流量',
                '  又能顺带测出传统方法难以准确定量的特定关键中间池有效活跃大小 C！'), TEAL)

    smart_card(s, 842, 266, 678, 252, ROSE, '13C-MFA 拟合惨遭高卡方 χ² 拒批的三大实验室坑',
               ('1. 忘做天然重同位素丰度校正：自然碳自带 1.1% 13C，加上衍生化硅试剂（TBDMS）',
                '   带着海量天然重硅/重氧，必须在送入拟合之前剥离衍生子天然本底！',
                '2. 胎牛血清外源未标记稀释：血清里混着未标记乳酸/丙酮酸不断汇入稀释信号；',
                '3. 死区不活跃库池（Inactive Pool / 液泡隔离）：部分代谢物呆在液泡毫不参与反应！'), CORAL)

    smart_card(s, 842, 538, 678, 258, SAND, '最终严谨统计过关裁判线：卡方拟合优度检验（χ² Goodness-of-Fit）',
               ('• 只有当加回合理的未标记稀释率与死区比例参数后，总残差加权平方和 SSR 严密',
                '  落入理论 χ²(df = 测量自由度 - 自由流参数) 的 95% 可信窗口内，方可放行！'), GOLD_INK)

    s.foot('Nöh et al. (INST-MFA); natural 1.1% 13C abundance correction & χ² goodness-of-fit threshold.')
    return s.save(dict(
        method='INST-MFA',
        natural_13c_pct=1.1,
        validation_test='chi-square goodness-of-fit',
    ))


FIGURES = [
    single_double_ko,
    optknock_bilevel,
    flux_sampling,
    isotopomer_13c_splitting,
    antoniewicz_emu,
    inst_mfa_pools,
]

if __name__ == '__main__':
    p = ArgumentParser()
    p.add_argument('--no-audit', action='store_true')
    args = p.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    for fn in FIGURES:
        path = fn()
        if not args.no_audit:
            audit(path)
        print('OK', path.name)
