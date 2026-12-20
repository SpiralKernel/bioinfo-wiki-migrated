#!/usr/bin/env python3
"""Build six editable teaching SVGs for Topic 18 Chapters 05–06."""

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


def tellurium_pipeline():
    s = SysBioSVG('18-05-tellurium-antimony-sbml-roadrunner.svg',
                  'Tellurium（Choi 等 2018）动力仿真全栈：Antimony → SBML → libRoadRunner JIT',
                  'Tellurium 使用极简人类可读语言 Antimony 编写反应方程自动导出标准 SBML，底层 libRoadRunner 经 LLVM 即时编译为机器码极速驱动 CVODE/SSA', 920)
    pair(s, 678,
         ('Antimony DSL：几行化学板书取代上千行冗杂 XML', '手写可读反应、速率律与参数初值并自动双向互转规范 SBML'),
         ('libRoadRunner LLVM JIT：百倍于纯 Python 求解加速', '直接编译至底层机器码调度刚性 CVODE 求解器或 Gillespie 随机机'))

    smart_card(s, 78, 266, 678, 286, SKY, 'Tellurium（Choi et al., BioSystems 2018）工作架构链路', (), BLUE)
    for idx, (x0, w, fill, col, t1, t2) in enumerate([
        (104, 148, SAND, GOLD_INK, 'Antimony 文本', 'S1->S2; k*S1'),
        (280, 148, SKY, BLUE, '标准 SBML', '单位/方程规范'),
        (456, 152, MINT, TEAL, 'libRoadRunner', 'LLVM JIT 编译'),
        (634, 98, PALE, INK, '模拟输出', 'ODE / SSA'),
    ]):
        s.rect(x0, 354, w, 68, fill, r=8, stroke=col, stroke_width=2)
        center(s, x0 + w / 2, 384, t1, 13, col, 700)
        center(s, x0 + w / 2, 406, t2, 11, INK)
        if idx < 3:
            s.line(x0 + w + 2, 388, x0 + w + 24, 388, col, 2.2, arrow=True)
    s.text(104, 466, '• Antimony 核心语法如：model toggle(); J1: -> A; a/(1+B^n); end', 12, GOLD_INK, weight=700)
    s.text(104, 504, '• 底层内置 CVODE (BDF 专克快慢时间尺度跨越很大的刚性系统 Stiff ODEs)！', 13, BLUE)

    smart_card(s, 78, 572, 678, 224, PALE, '为什么手写纯 Python + SciPy solve_ivp 经常卡死算力？',
               ('• 一旦需要做十万次全局 MCMC 参数搜寻或高维时间点拟合，SciPy 每步反复经过',
                '  Python 解释层回调字典，开销极大；libRoadRunner LLVM JIT 将整个反应微分右端项',
                '  熔进内存机器码内环运行，速度提升数十至上千倍，且直接原生校验 SBML 规范！'), MUTED)

    smart_card(s, 842, 266, 678, 252, MINT, 'Antimony 编写动力模型的四大工程便捷优势',
               ('1. 人类完全直读可维护，便于 Git 逐行 Diff 审查反应增删或动力学参数变动；',
                '2. 自动导出国际全通行的 SBML Level 3 标准供 COPASI / VCell / BioModels 交换；',
                '3. 支持事件触发器（Event: at time > 50: drug = 10 精准模拟阶跃给药）；',
                '4. 内嵌时间尺度与稳态/代谢控制分析（MCA 弹性和通量控制系数 FCC）一键计算！'), TEAL)

    smart_card(s, 842, 538, 678, 258, SAND, '新手高频踩坑警告：Units 物理量纲混用事故',
               ('• 把“纳摩尔浓度 (nM)”直接拿去减“微摩尔每秒反应速率 (μM/s)”，会导致计算结果',
                '  直接差出 1,000 倍量级错误！在 Antimony 里显式声明 unit 并在保存后过一次',
                '  SBML 物理量纲一致性验证（libSBML Unit Check）是极佳工程护城河。'), GOLD_INK)

    s.foot('Choi et al., BioSystems 2018 (Tellurium, Antimony, libRoadRunner LLVM JIT & CVODE).')
    return s.save(dict(
        tellurium_ref='Choi et al., BioSystems 2018',
        pipeline=['Antimony', 'SBML', 'libRoadRunner'],
        solver='CVODE (BDF)',
    ))


def ode_vs_ssa():
    s = SysBioSVG('18-05-ode-deterministic-vs-ssa-stochastic.svg',
                  '确定性常微分 ODE vs 随机 Gillespie SSA 算法边界：低拷贝分子生死跳跃',
                  '分子拷贝 N >> 100–1,000 时确定性 ODE 极其精准；一旦降至 1–2 基因 DNA 拷贝配 5–20 mRNA，ODE 单一平滑均线完全掩盖双稳态自发跳变，必用离散 SSA', 920)
    pair(s, 678,
         ('连续确定性 ODE（r.simulate）：大分子均值平滑轨迹', '假设浓度连续无穷可微，仅适用于高拷贝（N >> 100–1,000）体系'),
         ('离散整数随机 SSA（Gillespie）：精准还原单细胞噪音开关', '追踪整数 0,1,2... 分子，捕获基因低拷贝双稳态随机翻越分水岭！'))

    smart_card(s, 78, 266, 678, 286, SKY, '同一基因开关模型对比：确定性均值死线 vs 随机跳跃分化双峰', (), BLUE)
    xp, yp = axes(s, 178, 350, 290, 116, [0, 50, 100], [0, 25, 50], 105, 56, '仿真时间轴 (min)', '细胞内蛋白分子数', xmin=0)
    ode_c = [(0, 22), (15, 22), (35, 22), (65, 22), (100, 22)]
    ssa1 = [(0, 22), (15, 18), (28, 34), (45, 44), (70, 42), (100, 46)]
    ssa2 = [(0, 22), (18, 24), (32, 9), (55, 4), (80, 5), (100, 4)]
    s.poly([(xp(x), yp(y)) for x, y in ode_c], MUTED, 2.5, stroke_dasharray='6 4')
    s.poly([(xp(x), yp(y)) for x, y in ssa1], TEAL, 2.5)
    s.poly([(xp(x), yp(y)) for x, y in ssa2], CORAL, 2.5)
    key(s, 498, 376, '确定性 ODE: 卡死 22 平线!', MUTED)
    key(s, 498, 406, 'SSA 轨迹 A: 跃迁高态 (~45)', TEAL)
    key(s, 498, 436, 'SSA 轨迹 B: 掉入低态 (~4)', CORAL)

    smart_card(s, 78, 572, 678, 224, ROSE, '什么时候 ODE 必然欺骗你？（低拷贝临界线警示）',
               ('• 细菌或真核细胞内某转录因子对应的 DNA 启动子本身永远只有 1–2 份拷贝！',
                '• 产生出来的 mRNA 常徘徊于 5–20 条分子之间——单一次偶然降解即可让局部',
                '  蛋白跌空引发正反馈开关永久性倒向 OFF 状态（或反之跃入耐药高态持留菌）！'), CORAL)

    smart_card(s, 842, 266, 678, 252, MINT, 'Gillespie 随机模拟算法（SSA）数学核心与算力边界',
               ('• 将每个反应速率转换成微观“随机倾向函数（Propensity）” a_j(X)；',
                '• 每步精确生成两个随机数：① 下一次单分子反应何时刻发生 Δt（指数分布）、',
                '  ② 究竟是哪一条反应中奖发生（按倾向比例轮盘抽签），严格递增/减 1 整数个分子；',
                '• 算力注意：百万拷贝高丰度反应不能硬跑精确 SSA（会慢到冻结），可改用 τ-leaping。'), TEAL)

    smart_card(s, 842, 538, 678, 258, SAND, '转换率常数陷阱：切勿用“微摩尔 μM 常数”直接喂给 SSA！',
               ('• 二级双分子结合反应 k_det [A][B] 中的宏观浓度的量纲（μM⁻¹ s⁻¹）与微观单分子',
                '  碰撞体积里的倾向率 k_stoch = k_det / (N_A · V)（单位 molecules⁻¹ s⁻¹）直接挂钩于',
                '  细胞有效容积 V！忘记除以 (阿伏伽德罗常数 × 细胞体积) 会让随机结果满盘皆错！'), GOLD_INK)

    s.foot('Gillespie 1977 (SSA exact stochastic simulation) vs continuous deterministic ODE (valid for N >> 100-1000).')
    return s.save(dict(
        ode_valid_copies_gt=[100, 1000],
        low_copy_mrna=[5, 20],
        dna_copies=[1, 2],
        ssa_algorithm='Gillespie SSA',
    ))


def combine_omex():
    s = SysBioSVG('18-05-sedml-combine-omex-reproducibility.svg',
                  '系统生物学可复现铁契约：SBML + SED-ML → COMBINE Archive (.omex)',
                  '单发 SBML 只包含模型自身结构而无法确定他人能画出同条仿真图；须配合 SED-ML（KiSAO 算法/步长/绘图流）一并打包为 COMBINE (.omex) 容器归档', 920)
    pair(s, 678,
         ('过去“仅给方程附表或散乱代码”的复现灾难', '未写定是固定步长还是刚性自适应算法，别人换台电脑直接算散架'),
         ('COMBINE Archive (.omex) 标准化一站式无损交付容器', 'SBML 实体 + SED-ML 协议 + 实验数据打包，一条指令重现原图！'))

    smart_card(s, 78, 266, 678, 286, SKY, 'COMBINE Archive (.omex) 内部标准档案包三大构件', (), BLUE)
    for y0, fill, col, title, desc in [
        (332, SKY, BLUE, '1. model.xml (SBML)', '物质化学计量、动力学方程式、初始浓度及严密物理量纲单位'),
        (404, MINT, TEAL, '2. sim.sedml (SED-ML)', '仿真步长 [0,100]、KiSAO 指定求解器 (如 CVODE)、扫描与作图定义'),
        (476, SAND, GOLD_INK, '3. data.csv + manifest', '对照组校准时间序列观测值与全部文件依赖完整性元清单'),
    ]:
        s.rect(108, y0, 618, 52, fill, r=8, stroke=col, stroke_width=2)
        s.text(126, y0 + 23, title, 13, col, weight=700)
        s.text(126, y0 + 44, desc, 12, INK)

    smart_card(s, 78, 572, 678, 224, MINT, '极简一键零折腾重现：Tellurium / BioModels 互操作接口',
               ('• te.executeCombineArchive("paper_fig3.omex") 在任意平台自动解压校对模型、',
                '  解析 SED-ML 指定完全同一求解器算法、跑出完全一模一样的坐标图！'), TEAL)

    smart_card(s, 842, 266, 678, 252, ROSE, '为什么只有 SBML 模型还是复现不出文章那张曲线图？',
               ('• 同样一个模型文件，你没有告诉别人：① 你到底把时间模拟了 10 秒还是 10,000 秒？',
                '  ② 是不是在第 200 秒按下了外界营养剥夺按钮？③ 跑刚性 ODE 用了 Euler 还是 CVODE',
                '  并设置了多严格的相对/绝对容差 (rtol=1e-8, atol=1e-12)？④ 曲线纵轴是不是对数比值？',
                '• SED-ML（联合 KiSAO 算法本体库）正是专门用来机器精确记录这整套实验操作动作的语言！'), CORAL)

    smart_card(s, 842, 538, 678, 258, PALE, '投稿 BioModels / Nature / PLoS 标准审计建议',
               ('• 如今绝大多数权威系统生物期刊（如 Molecular Systems Biology, PLoS Comput Biol）',
                '  高度鼓励随文章上传通过验证且不依赖私有路径的 COMBINE .omex 容器并录入 BioModels ID。'), MUTED)

    s.foot('Bergmann et al., BMC Bioinformatics 2014 (COMBINE archive .omex); SBML + SED-ML + KiSAO reproducibility.')
    return s.save(dict(
        archive_extension='.omex',
        components=['SBML', 'SED-ML', 'Data/Manifest'],
        algorithm_ontology='KiSAO',
    ))


def sloppy_fim_spectrum():
    s = SysBioSVG('18-06-sloppy-fim-eigenvalue-spectrum.svg',
                  'Sloppy 参数敏感谱（Gutenkunst 2007）：FIM 特征值均匀横跨 10⁶–10¹²+ 数量级',
                  '几乎全部系统生物学模型具有普适 Sloppy 性：FIM 特征值横跨 6–12+ 个数量级；仅少数 Stiff 刚性组合精准定死即可令对外预测极为精确稳健', 920)
    pair(s, 678,
         ('为何逐一精测全部单速率常数常徒劳无功？', 'FIM 特征值跨数十数量级散落，多数单参数处于几乎无限松弛方向'),
         ('少即是多：只要锁死极少数“刚性 Stiff 组合轴”', '即使单个参数误差高达万倍，集体拟合外推系统动态仍无比准确！'))

    smart_card(s, 78, 266, 678, 286, SKY, '费雪信息矩阵（FIM）特征值典型对数分布（跨十余数量级！）', (), BLUE)
    xp, yp = axes(s, 188, 350, 440, 116, [1, 3, 5, 7], [-12, -6, 0], 8, 1.5, 'FIM 特征向量编号排序 (由刚到柔)', '特征值 log10(λ)', xmin=0, ymin=-12)
    for k, lval in enumerate([-0.2, -1.6, -3.4, -5.2, -7.1, -9.0, -10.8], 1):
        fill = CORAL if k <= 2 else (TEAL if k <= 4 else MUTED)
        s.line(xp(k) - 18, yp(lval), xp(k) + 18, yp(lval), fill, 5)
    center(s, xp(1.8), yp(0.5), '少数 Stiff 刚性方向 (数据锁死!)', 11, CORAL, 700)
    center(s, xp(5.6), yp(-4.2), '大片 Sloppy 松弛方向 (差千倍无关大局)', 11, MUTED, 700)

    smart_card(s, 78, 572, 678, 224, MINT, '算术实例直觉：为什么快反应组合 k_on / k_off 往往极度 Sloppy？',
               ('• 当酶与底物结合快得多于后续催化，观测数据实际真正敏感的只是解离平衡常数',
                '  K_d = k_off / k_on 这一个刚性比值组合；只要保持比值恒定，哪怕把单独的',
                '  k_on 与 k_off 同时扩大 10,000 倍，观测浓度轨迹几乎连像素级的波动都没有！'), TEAL)

    smart_card(s, 842, 266, 678, 252, SAND, 'Gutenkunst et al. (PLoS Comput Biol 2007) 核心革命性结论',
               ('• 作者对近 20 个涵括细胞周期、昼夜节律及 EGF 信号网的著名动力学模型做全盘审计，',
                '  发现 100% 全表现出上述“没有清晰分界线的连续均匀对数跨度谱（Sloppiness）”；',
                '• 这并非研究者代码写得差，而是复杂高维参数生物网络不可回避的普适几何性质！'), GOLD_INK)

    smart_card(s, 842, 538, 678, 258, ROSE, '科研重点迁移戒律：盯紧“预测收敛”，别钻死牛角尖！',
               ('• 错误目标：要求模型所有 30 个动力学常数的单点置信区间都精确卡在 ±5%；',
                '• 正确科学策略：把高维拟合收集的多组 Sloppy 解同时送去跑未知药理模拟预测——',
                '  关注的是预测出来的表型输出曲线是否聚拢紧凑，而非强求单参数微值完全定死！'), CORAL)

    s.foot('Gutenkunst et al., PLoS Comput Biol 2007 (Universally sloppy parameter sensitivities & FIM eigenvalues).')
    return s.save(dict(
        sloppy_ref='Gutenkunst et al., PLoS Comput Biol 2007',
        matrix='Fisher Information Matrix (FIM)',
        eigenvalue_decades_span=[6, 12],
    ))


def structural_vs_practical():
    s = SysBioSVG('18-06-structural-vs-practical-identifiability.svg',
                  '结构不可辨识（Structural）vs 实际不可辨识（Practical）：剖面似然定界',
                  'Raue 等（2009）剖面似然一眼判别：结构冗余呈水平平线（测再多数据也无解须重参数化）；实际不可辨识单边未越过 95% 阈值线需加密采样', 920)
    pair(s, 678,
         ('结构不可辨识：数学结构天然冗余（完全平坦剖面线）', '无论把仪器测序频率提高一百万倍，乘积 s·k_prod 照样永远拆不开'),
         ('实际不可辨识：数据采样太稀或信噪太差（单侧开口）', '理论方程其实可解，加测高密度瞬态脉冲或降噪即可把碗壁闭合'))

    smart_card(s, 78, 266, 678, 286, SKY, '剖面似然（Profile Likelihood, Raue 2009）三态诊断几何图', (), BLUE)
    xp, yp = axes(s, 165, 350, 265, 116, [-2, 0, 2], [0, 4, 8], 2.5, 9.2, '参数偏离 Δlog(θᵢ)', '剖面 χ²(θᵢ)', xmin=-2.5)
    s.line(xp(-2.5), yp(3.84), xp(2.5), yp(3.84), GOLD_INK, 1.8, dash='5 4')
    ident = [(-2.0, 8.2), (-1.2, 4.4), (-0.5, 1.0), (0, 0.2), (0.5, 1.1), (1.2, 4.6), (2.0, 8.4)]
    pract = [(-2.0, 7.6), (-1.1, 4.2), (0, 0.2), (1.0, 1.2), (2.2, 1.9)]
    struct = [(-2.2, 0.25), (0, 0.25), (2.2, 0.25)]
    s.poly([(xp(x), yp(y)) for x, y in ident], TEAL, 3)
    s.poly([(xp(x), yp(y)) for x, y in pract], BLUE, 2.5, stroke_dasharray='6 3')
    s.poly([(xp(x), yp(y)) for x, y in struct], CORAL, 2.8)
    key(s, 462, 372, '可辨识: U形封口越 95% 线', TEAL)
    key(s, 462, 402, '实际不可辨: 右端敞口未封', BLUE)
    key(s, 462, 432, '结构不可辨: 平躺死直线!', CORAL)

    smart_card(s, 78, 572, 678, 224, SAND, '95% 置信界限横虚线（Δχ² = 3.84）含义',
               ('• 计算方法：逐步强行固定目标参数 θᵢ 在一系列网格值上，让其余全部参数自由优化',
                '  最小化残差 χ²(θᵢ)；只有在双侧都清晰冲出 95% 卡方线 χ² > min + 3.84 时，',
                '  该单参数才真正获得一个有限且封口的严格置信区间！'), GOLD_INK)

    smart_card(s, 842, 266, 678, 252, ROSE, '破局结构不可辨识（平线）：重参数化与绝对定标测量',
               ('• 经典例子：荧光免疫或相对质谱只读出 Y(t) = s · [P*(t)]，放大比例因子 s 未知，',
                '  导致合成速度 k_syn 与放大因子 s 仅以乘积出现，剖面永远水平平躺；',
                '• 处方：用代码或符号分析消元重合并成无量纲复合新参数，或去实验室做一次已知',
                '  浓度纯重组蛋白绝对标准曲线定出确定放大比例 s！'), CORAL)

    smart_card(s, 842, 538, 678, 258, MINT, '破局实际不可辨识（单边不封口）：加密抢拍瞬态窗口',
               ('• 常见是因为初始加入生长因子前 5 分钟上升波谷完全漏测只采了 1h, 2h, 4h，使',
                '  任何高于某阈值的高速率都看起来一样瞬间冲顶导致右端敞口；',
                '• 精准对策：定向在上升陡坡区补采 30s, 1m, 2m, 5m 高密时间点立刻将右碗壁封死！'), TEAL)

    s.foot('Raue et al., Bioinformatics 2009 (Profile likelihood identifiability & Δχ² = 3.84 for 95% pointwise CI).')
    return s.save(dict(
        profile_ref='Raue et al., Bioinformatics 2009',
        chi2_95_cutoff=3.84,
        types=['Identifiable', 'Practical Non-identifiable', 'Structural Non-identifiable'],
    ))


def ensemble_oed():
    s = SysBioSVG('18-06-profile-likelihood-vs-bayesian-ensemble.svg',
                  '对抗不确定性终极闭环：集成系综建模（Ensemble）与 FIM 最优实验设计',
                  '拒绝仅靠单组最优拟合点外推未来行为；收集满足 95% 拟合约束的多组参数系综传导 95% 预测包络带，并借 FIM 选出最高信息增益新实验', 920)
    pair(s, 678,
         ('集成系综预测（Ensemble / Bayesian MCMC 后验包络）', '哪怕个别参数处于松弛状态，全部合格系综共赴外推依然收拢稳健'),
         ('模型驱动实验设计（Optimal Experimental Design, OED）', '从“闭门死调几十参数”升级成“找最撕裂预测分歧的下一组关键实验”'))

    smart_card(s, 78, 266, 678, 286, MINT, '集成系综预测实战图：所有拟合等价系综预测未知新药物剂量响应带', (), TEAL)
    xp, yp = axes(s, 178, 350, 290, 116, [0, 30, 60, 90], [0, 50, 100], 95, 115, '未知强抑药物干预后时间 (min)', '下游效应物活性 %', xmin=0)
    hi = [(0, 92), (20, 74), (40, 48), (65, 28), (90, 18)]
    mid = [(0, 92), (20, 62), (40, 34), (65, 16), (90, 10)]
    lo = [(0, 92), (20, 50), (40, 22), (65, 8), (90, 4)]
    s.poly([(xp(x), yp(y)) for x, y in hi], BLUE, 1.5, stroke_dasharray='5 4')
    s.poly([(xp(x), yp(y)) for x, y in mid], TEAL, 3)
    s.poly([(xp(x), yp(y)) for x, y in lo], BLUE, 1.5, stroke_dasharray='5 4')
    key(s, 498, 382, '系综预测中位走向', TEAL)
    key(s, 498, 414, '95% 参数系综置信带', BLUE)

    smart_card(s, 78, 572, 678, 224, SKY, '为什么“单点最优 θ* 外推新药物”绝对不可靠？',
               ('• 当 θ* 恰好停在某个未被既往数据约束的松弛斜谷最左端时，一旦更换全新条件',
                '  （例如双药联合或完全敲掉某个反馈），它很可能会飞向一条荒诞轨迹；',
                '• 用 K = 500–1,000 组等价后验参数跑集体模拟，若整团带子一致塌缩即真稳！'), BLUE)

    smart_card(s, 842, 266, 678, 252, SAND, '当新场景下的 Ensemble 预测带“剧烈张口劈叉成两半”怎么办？',
               ('• 恭喜！这绝非坏事——它正好把隐藏模型暗处的分歧点暴露出来！',
                '• 通过计算候选未来实验室扰动方案对分歧方向参数组合的敏感度（最大化 FIM',
                '  行列式 D-optimal / 互信息增益），程序会自动帮你挑出最致命那组验证试验：',
                '  例如“于第 15 分钟联合瞬时加药 X 并测指标 Y”，一击劈开真伪假设分庭抗礼！'), GOLD_INK)

    smart_card(s, 842, 538, 678, 258, PALE, '系统生物学“设计–建模–验证–迭代（DBTL）”终极闭环',
               ('• 整合前面 MEMOTE + COBRApy/13C-MFA + Tellurium SBML/COMBINE + Ensemble，',
                '  构成现代定量系统生物学与合成生物学智能迭代的核心计算机引擎！'), MUTED)

    s.foot('Ensemble modeling & Bayesian OED (Optimal Experimental Design) close the quantitative DBTL modeling loop.')
    return s.save(dict(
        ensemble_samples_k=[500, 1000],
        oed_criterion='FIM D-optimal / Mutual Information',
        loop_framework='DBTL',
    ))


FIGURES = [
    tellurium_pipeline,
    ode_vs_ssa,
    combine_omex,
    sloppy_fim_spectrum,
    structural_vs_practical,
    ensemble_oed,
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
