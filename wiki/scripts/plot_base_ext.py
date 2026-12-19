#!/usr/bin/env python3
"""Build six additional teaching SVGs for the expanded Topic 00 (Public Foundation)."""

from argparse import ArgumentParser
import math
from pathlib import Path
import sys
import xml.etree.ElementTree as ET

sys.dont_write_bytecode = True

from plot_meta_g12 import normalize_description
from plot_spatial_g12 import audit, badge, smart_card, smart_table
from plot_struct_g34 import (
    BLUE, CORAL, GOLD, GOLD_INK, INK, MINT, MUTED, PALE, ROOT, ROSE,
    SAND, SKY, TEAL, SVG as StructSVG, axes, center, pair,
)

OUT = ROOT / '00-公共基座/assets'
WHITE = '#FFFFFF'


class BaseSVG(StructSVG):
    def save(self, model):
        self.model(model)
        normalize_description(self.root)
        ET.indent(self.root, space='  ')
        path = OUT / self.name
        ET.ElementTree(self.root).write(path, encoding='utf-8', xml_declaration=True)
        return path


def bedtools_and_sort():
    s = BaseSVG('00-bedtools-intersect-and-sort-trap.svg',
                '命令行流式边界：bedtools 重叠率参数 f/F/r 与排序序一致性',
                'A=[0,1000) 与 B=[800,1200) 重叠 200 bp；-sorted 须三文件染色体序完全一致方可常数内存跑流', 920)
    pair(s, 678,
         ('区间重叠判定算例（A=1,000 bp, B=400 bp, 交集=200 bp）', '-f 按 A 占比（20%）；-F 按 B 占比（50%）；-f -r 要求双向同步达标'),
         ('LC_ALL=C 字符序 vs 核型序与 samtools 流管道', '三份文件染色体顺序微差即破坏 -sorted -g 流式合并'))

    smart_card(s, 78, 266, 678, 198, SKY, '几何交集拆解：[0, 1000) ∩ [800, 1200) = [800, 1000)', (), BLUE)
    # Schematic aligned interval bars cleanly separated from text
    s.rect(140, 342, 340, 26, BLUE, r=4)
    center(s, 140 + 170, 360, 'A = [0, 1000)  ·  1,000 bp', 15, WHITE, 700)
    s.rect(412, 384, 150, 26, TEAL, r=4)
    center(s, 412 + 75, 402, 'B = [800, 1200)', 14, WHITE, 700)
    s.rect(412, 420, 68, 24, CORAL, r=4)
    s.text(494, 437, '交集 = 200 bp（占 A 0.20；占 B 0.50）', 15, CORAL, weight=700)

    smart_table(s, (78, 212, 432, 560, 756), 482, 54,
                ('参数组合', '检验不等式', '算例结论', '适用生物学情景'),
                [('-f 0.5', '200/1000 = 0.20 ≥ 0.5?', '剔除 ❌', '查询大部分落在靶区'),
                 ('-F 0.5', '200/400 = 0.50 ≥ 0.5?', '保留 ✓', '查询须覆盖一半以上特征'),
                 ('-f 0.5 -r', 'A 与 B 双向同时 ≥ 0.5?', '剔除 ❌', 'CNV / SV 对等匹配')],
                highlights=(1,), font_size=15)

    smart_card(s, 78, 708, 678, 106, MINT, '-sorted -g genome.txt：峰值内存从 10–40 GB 降至 O(1)',
               ('不加 -sorted 时整个 -b 文件载入内存树；开启后双指针同步扫描仅占几十 MB！',), TEAL)

    smart_card(s, 842, 266, 678, 184, ROSE, '致命排序陷阱：字典序（LC_ALL=C）vs 物理核型序（sort -V）',
               ('• LC_ALL=C sort -k1,1：排为 chr1 → chr10 → chr11 → chr2（先 1 后 2）；',
                '• BAM/genome.txt 常见核型序：chr1 → chr2 → ... → chr10；',
                '若 a.bed、b.bed 与 -g genome.txt 三者序不一致，-sorted 立刻报错或漏交集！'), CORAL)
    smart_card(s, 842, 468, 678, 166, SAND, 'awk 与 grep 两大日常翻车保护',
               ('• awk -F"\\t" -v OFS="\\t"：防 GTF 第 9 列带空格属性列被默认空白炸碎；',
                '• 匹配染色体严禁写 grep "^chr1"，它会把 chr10..19 一并误捞出！'), GOLD_INK)
    smart_card(s, 842, 652, 678, 162, PALE, 'samtools / bcftools 管道中间层必须加 -u / -Ou',
               ('bcftools view -u ... | bcftools norm -Ou ... | bcftools view -Oz -o out.vcf.gz',
                '中间传递未压缩二进制流，避免无意义“压缩→立刻解压”消耗 60% 以上 CPU。'), INK)

    s.foot('全部算例以 0-based 半开 BED 区间精确核验；管道内部请始终锁定 LC_ALL=C 保持环境无关性。')
    return s.save(dict(
        interval_a=[0, 1000], interval_b=[800, 1200], overlap=[800, 1000],
        len_a=1000, len_b=400, overlap_bp=200,
        frac_a=0.20, frac_b=0.50,
        decisions=dict(f_05=False, F_05=True, f_05_reciprocal=False),
        streaming_complexity=dict(unsorted='O(|B|)', sorted='O(1)'),
    ))


def sparse_and_parquet():
    s = BaseSVG('00-sparse-matrix-csr-csc-and-chunking.svg',
                '高通量存储架构：稀疏矩阵 CSR/CSC 不对称与 HDF5/Zarr 分块陷阱',
                '十万细胞 × 两万基因在 5% 非零率下省 20× 内存；极长条分块会在取单基因时迫使全盘重读', 920)
    pair(s, 678,
         ('CSR 行压缩 vs CSC 列压缩与分块（Chunking）放大', '100,000 × 20,000 矩阵（5% 非零）：稠密 16 GB → 稀疏 800 MB'),
         ('行式文本 CSV/gzip vs 列式二进制 Parquet + DuckDB', 'Projection 与 Predicate 双下推告别爆内存 read_csv'))

    smart_table(s, (78, 186, 376, 566, 756), 270, 56,
                ('矩阵存储形态', '按细胞切片（行）', '按基因切片（列）', '常用归属 / 内存'),
                [('Dense float64', '直接偏移 O(1)', '直接偏移 O(1)', '占满 16 GB RAM'),
                 ('CSR 行压缩', 'O(nnz_row) 极快', 'O(nnz) 全扫极慢！', 'AnnData (~800 MB)'),
                 ('CSC 列压缩', 'O(nnz) 跨列慢', 'O(nnz_col) 极快', 'Seurat / 转基因图')],
                highlights=(1, 2), font_size=15)

    smart_card(s, 78, 514, 678, 154, ROSE, 'HDF5 / Zarr 灾难级长条分块：(1, 20000) I/O 放大',
               ('若每块存 1 颗细胞 × 20,000 基因，在读取仅 1 个基因时硬盘被迫遍历解压全部 100,000 个块——',
                '仅取 0.005% 的信息却生生读完 100% 磁盘总数据量！均衡正方分块 (1024, 1024) 兼顾双轴。'), CORAL)
    smart_card(s, 78, 684, 678, 130, MINT, '多进程并发写入首选 Zarr（OME-NGFF / TileDB）',
               ('HDF5 原生单文件互斥写锁易损坏文件头；Zarr 每块独立文件可高并发无锁安全落盘。',), TEAL)

    smart_card(s, 842, 266, 678, 182, SKY, 'Parquet 列投影下推（Projection Pushdown）原理',
               ('200 列宽表里各列在磁盘上独立连续压缩；查询仅选 ["snp_id", "beta", "p_value"] 时，',
                'DuckDB 与 Polars 直接跳过其余 197 列字节流不解码，速度与内存收益跨量级！'), BLUE)
    smart_card(s, 842, 466, 678, 174, MINT, '谓词下推（Predicate Pushdown）与静态 Schema 防错',
               ('• 行组页脚记录各列 min/max 极值，filter(pval < 5e-8) 整页跳过无关块；',
                '• 静态类型页脚永久保护 Sample_ID 前导零 "0012" 与 "MARCH1" 不被篡改。'), TEAL)
    smart_card(s, 842, 658, 678, 156, PALE, '常见工程选型速查法则',
               ('• 100+ MB 中间大矩阵与空间坐标层 → AnnData/Zarr（均衡 2D Chunk）；',
                '• 百万至亿行 GWAS/元数据表 → Parquet + Polars scan_parquet / DuckDB SQL。'), INK)

    s.foot('示例矩阵按 100,000 × 20,000、float64 (8B) 稠密 vs 5% 非零 CSR (float32+int32) ≈ 800 MB 计算。')
    return s.save(dict(
        matrix_dims=[100_000, 20_000], total_entries=2_000_000_000,
        dense_float64_gb=16.0, sparsity_nonzero_frac=0.05,
        sparse_csr_approx_mb=800.0, compression_ratio_fold=20.0,
        balanced_chunk_shape=[1024, 1024],
    ))


def survival_and_deff():
    s = BaseSVG('00-survival-censoring-and-mixed-deff.svg',
                '高阶统计防线：CLR 比例不变、不朽时间偏倚与混合效应设计效应',
                'CLR 保持 1:2 菌比值 ln(2)=0.6931 恒定；忽视 6 患者×100 细胞相关性会令自由度虚高超 20 倍', 920)
    pair(s, 678,
         ('单纯形 CLR 比例不变性与不朽时间偏倚（Immortal Time）', '静态分组把随访确诊前无死窗赠给治疗组制造 HR 假象'),
         ('嵌套层级与 Kish 设计效应：DEFF = 1 + (m − 1) · ICC', '6 名患者 × 100 颗细胞 (ICC=0.20) → 实际有效 N_eff ≈ 28.8'))

    smart_card(s, 78, 266, 678, 168, SKY, 'CLR 尺度不变算例：A:B 比例从 (20%:40%) 变 (10%:20%)',
               ('菌 C 暴涨导致菌 A、B 表面百分比同时腰斩，但在 CLR 对数中心空间：',
                'CLR(B) − CLR(A) = ln(0.40/0.20) = ln(0.20/0.10) = ln(2) ≈ 0.6931 严格不变！'), BLUE)
    smart_card(s, 78, 452, 678, 204, ROSE, '生存分析陷阱：90 天“不朽时间偏倚”与曲线交叉违例',
               ('• 若入组“靶向/二线治疗组”必须先活过 t₀ = 90 天检测期，拿静态分组从 t=0 起算等于',
                '  白送治疗组 90 天零死亡窗，可伪造出假 HR = 0.4！须改 Landmark (t₀ 起) 或时变 Cox；',
                '• 拟合 Cox 必运行 cox.zph() 核验 Schoenfeld 残差；KM 曲线交叉禁用单一 HR！'), CORAL)
    smart_card(s, 78, 674, 678, 140, MINT, '右删失（status=0）黄金规则',
               ('绝不可直接删掉失访样本或当作在末次随访日死亡，只能纳入对应时刻风险集估算概率。',), TEAL)

    smart_card(s, 842, 266, 678, 286, SAND, 'Kish DEFF = 1 + 99×0.20 = 20.8 ⇒ N_eff ≈ 28.8', (), GOLD_INK)
    xp, yp = axes(s, 956, 366, 440, 124, (), [0, 300, 600], 3, 660, '', '样本统计自由度', xmin=0)
    s.rect(xp(0.8) - 44, yp(600), 88, yp(0) - yp(600), CORAL, r=5)
    center(s, xp(0.8), yp(600) - 9, '600 (伪重复幻觉)', 15, CORAL, 700)
    center(s, xp(0.8), yp(0) + 23, '直接逐细胞检验', 15, INK, 700)
    s.rect(xp(2.2) - 44, yp(28.8), 88, yp(0) - yp(28.8), TEAL, r=5)
    center(s, xp(2.2), yp(28.8) - 9, 'N_eff ≈ 28.8', 16, TEAL, 700)
    center(s, xp(2.2), yp(0) + 23, 'ICC=0.20 实际自由度', 15, INK, 700)

    smart_card(s, 842, 570, 678, 124, SKY, '线性混合效应模型 LMM 规范写法（lme4）',
               ('lmer(expr ~ group + age + (1 | patient_id))：群体均值作固定效应，患者基线偏倚作随机截距。',), BLUE)
    smart_card(s, 842, 710, 678, 104, PALE, '患者数极少时（每组仅 2–4 人）优先 Pseudobulk',
               ('随机截距自由度渐近仍可能乐观，稳健做法仍是先聚合成患者均值或患者总计数再检验。',), MUTED)

    s.foot('CLR 算例与 DEFF 公式经 Python 精确核验；不朽时间偏倚需在队列设计阶段即对齐随访时间零点。')
    return s.save(dict(
        clr_example=dict(s1=[0.2, 0.4, 0.4], s2=[0.1, 0.2, 0.7], log_ratio_b_to_a=round(math.log(2), 4)),
        immortal_time_window_days=90,
        deff_example=dict(clusters=6, m_per_cluster=100, nominal_n=600, icc=0.20,
                          deff=20.8, effective_n=round(600 / 20.8, 1)),
    ))


def pca_umap_geometry():
    s = BaseSVG('00-pca-vs-umap-tsne-geometry-trap.svg',
                '高维降维几何：PCA 尺度霸权 vs UMAP / t-SNE 局部几何失真',
                '未标准化 PCA 易被高方差维度垄断 99.99%；严格践行“高维算邻居、二维只画图”铁律', 920)
    pair(s, 678,
         ('PCA 尺度不均吞噬算例（100.0 vs 0.01 方差）', '必须按 Z-score 均衡标准化并排查前 5 PC 是否与 QC/深度共线'),
         ('UMAP / t-SNE 几何失真与四大距离公式适用域', '禁止从二维投影间距、簇面积下定量结论或重跑 K-means'))

    smart_card(s, 78, 266, 678, 272, ROSE, '未缩放 PCA：PC1 被高方差特征(100.0 vs 0.01)吞噬 99.99%', (), CORAL)
    xp, yp = axes(s, 196, 366, 440, 120, (), [0, 50, 100], 3, 112, '', 'PC1 方差贡献 (%)', xmin=0)
    s.rect(xp(0.8) - 44, yp(99.99), 88, yp(0) - yp(99.99), CORAL, r=5)
    center(s, xp(0.8), yp(72), '99.99%', 16, WHITE, 700)
    center(s, xp(0.8), yp(0) + 22, '未缩放原始 PCA', 15, INK, 700)
    s.rect(xp(2.2) - 44, yp(50.0), 88, yp(0) - yp(50.0), TEAL, r=5)
    center(s, xp(2.2), yp(50) - 9, '50.0% 均衡占比', 15, TEAL, 700)
    center(s, xp(2.2), yp(0) + 22, 'Z-score 缩放后', 15, INK, 700)

    smart_card(s, 78, 556, 678, 124, SAND, 'PCA 第一件事：用 QC 指标关联排查技术主轴',
               ('计算 cor(PC1..5, total_UMI / mito% / missing_rate)，防把测序深度漂移误作生物亚型！',), GOLD_INK)
    smart_card(s, 78, 696, 678, 118, MINT, '正确工程顺序：高维算邻居（PC1..30），二维只作画布',
               ('聚类 Leiden、轨迹推断与 PERMANOVA 检验均须立足高维线性表示而非二维投影。',), TEAL)

    smart_table(s, (842, 1018, 1258, 1520), 270, 56,
                ('几何 / 距离', '真实数学本质与保真特性', '违禁越界推论行为'),
                [('t-SNE / UMAP', '局部邻域图保序压缩，全局崩塌', '拿簇间空白宽窄、团块面积下定量'),
                 ('Euclidean L₂', '对齐均值方差下直线距离', '直接输入未标准化高量纲差矩阵'),
                 ('Cosine', '仅测方向夹角，免疫尺度倍增', '误认为零表达差异等同生物学一致'),
                 ('Aitchison (CLR)', '唯一满足单纯形公理真实度量', '在含大比例真零值矩阵忘记稳健替代')],
                color=BLUE, highlights=(0, 3), font_size=15)

    smart_card(s, 842, 566, 678, 122, ROSE, '调参 Cherry-picking 与二维聚类红线',
               ('调变 perplexity (5→50) / n_neighbors 可任意拼拆簇；严禁在 2D UMAP 上再跑 K-means。',), CORAL)
    smart_card(s, 842, 704, 678, 110, PALE, '聚类稳健性必需：多分辨率扫描 + 子采样 ARI > 0.85',
               ('任意单一 Leiden 分辨率不足为凭，须展示跨分辨率谱系连贯图谱与抽样重复一致度。',), MUTED)

    s.foot('定量示例：100.0 / (100.0 + 0.01) = 99.990%；UMAP 见 McInnes et al. 2018，t-SNE 见 Maaten & Hinton 2008。')
    return s.save(dict(
        pca_scale_dominance=dict(var_f1=100.0, var_f2=0.01, unscaled_pc1_pct=round(100.0 / 100.01 * 100, 2),
                                 zscore_pc_pct_uncorrelated=50.0),
        clustering_stability_ari_threshold=0.85,
        forbidden_2d_practices=['cluster distance comparison on UMAP', 'clustering on 2D UMAP coordinates'],
    ))


def hpc_slurm_containers():
    s = BaseSVG('00-hpc-slurm-memory-io-and-containers.svg',
                '超算集群工程：Apptainer 容器隔离与 SLURM 线程超订 / Exit 137 诊病',
                'Docker 守护进程有 root 安全风险故超算首选 .sif；未锁 OMP 线程引发 16×16=256 核抢占雪崩', 920)
    pair(s, 678,
         ('Apptainer/Singularity（Rootless .sif）vs Docker', '为什么需 --containall 与将缓存移出 $HOME 至 /scratch'),
         ('SLURM -c vs -n、乘法线程超订（256 核雪崩）与退出码', '读懂 Exit 137 (OOM SIGKILL) 与保护 Lustre 元数据'))

    smart_table(s, (78, 224, 488, 756), 270, 58,
                ('核心属性', 'Docker（开发机/云原生）', 'Apptainer（HPC 超算标准）'),
                [('安全权限', '需 root 守护进程（集群禁用）', 'Rootless 延续普通 UID/GID 安全'),
                 ('镜像形态', '多层分层本地引擎缓存', '单个只读不可变 .sif 文件方便分发'),
                 ('隐形隐患', '忘挂卷致输出随容器退出销毁', '不加 --containall 会渗入 $HOME dirty 包')],
                highlights=(2,), font_size=15)

    smart_card(s, 78, 514, 678, 146, MINT, '黄金容器执行命令模板（隔离渗漏 + 挂载外部高速盘）',
               ('export APPTAINER_CACHEDIR=/scratch/$USER/.apptainer_cache',
                'apptainer exec --containall --bind /scratch/proj:/data img.sif tool ...'), TEAL)
    smart_card(s, 78, 676, 678, 138, ROSE, 'Lustre / GPFS 并行存储死穴：十万碎小文件雪崩',
               ('避免在 $HOME 跑 Conda 安装或解压千万零碎暂存文件；应把中间临时池迁至每节点本地盘 $TMPDIR。',), CORAL)

    smart_card(s, 842, 266, 678, 206, ROSE, '线程乘法超订灾变：16 进程 × 默认 16 BLAS = 256 线程拥堵！',
               ('申请 --cpus-per-task=16 (-c 16) 起 16 个 Python 子进程时，若不设线程上限：',
                '• NumPy / OpenBLAS 各自自动再拉 16 核 → 16 × 16 = 256 线程抢 16 颗物理核，算力暴跌；',
                '• 脚本开头锁死：export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1'), CORAL)
    smart_card(s, 842, 488, 678, 114, SAND, '--cpus-per-task (-c) vs --ntasks (-n) 致命混用',
               ('单节点多线程工具用 -c 8；误写 -n 8 并套 srun 会同启动 8 份一样脚本相互踩坏输出！',), GOLD_INK)

    smart_table(s, (842, 1020, 1218, 1520), 616, 48,
                ('sacct 状态 / 码', '系统物理根因', '排雷调优标准化操作'),
                [('Exit 137 (128+9)', 'OOM SIGKILL 强杀', '查 MaxRSS 并按峰值 +25% 扩 --mem'),
                 ('Exit 140 / TIME', '超越 --time 时限', '放宽壁钟或按染色体分拆任务并行'),
                 ('BrokenPipe', '上游流异常断流', '核查上游首条 stderr 与 $TMPDIR 空间')],
                color=BLUE, highlights=(0,), font_size=15)

    s.foot('通过 sacct -j <JOBID> --format=JobID,State,ExitCode,ReqMem,MaxRSS 客观核算硬件资源需求。')
    return s.save(dict(
        oversubscription_example=dict(workers=16, blas_threads=16, total_threads=256, physical_cores=16),
        exit_codes=dict(oom=137, signal=9, oom_formula='128 + 9', timeout=140),
        required_apptainer_flags=['--containall', '--bind'],
    ))


def git_nextflow_testing():
    s = BaseSVG('00-git-nextflow-and-pipeline-testing.svg',
                '生信工程化闭环：Git 代码边界、Nextflow 哈希缓存与黄金回归测试',
                '.gitignore 拦住测序大数据；Nextflow publishDir 默认软链清缓存必变死链；秒级断言守底线', 920)
    pair(s, 678,
         ('Git 代码/配置边界与微型测试固件', '彻底阻断 500 MB FASTQ/BAM 污染提交树历史'),
         ('Nextflow DSL2 通道缓存 -resume 与 publishDir 陷阱', '记住默认 mode: "symlink" 在删除 work/ 后全目录失效！'))

    smart_card(s, 78, 266, 678, 156, MINT, '✅ 必须入库追踪（纯文本代码、流程与环境锁表）',
               ('• .py / .R / .sh 脚本、main.nf / Snakefile、nextflow.config / config.yaml；',
                '• environment.yml / renv.lock 与 KB 级合成微型黄金测试数据（tests/fixtures/）。'), TEAL)
    smart_card(s, 78, 438, 678, 168, ROSE, '❌ .gitignore 严防死守禁止入库对象',
               ('*.fastq.gz / *.bam / *.vcf.gz / *.h5ad / *.rds / *.sif / work/ / .snakemake/ / .env；',
                '一旦提交大型二进制入 .git 历史，即使后来 git rm 也无法减负仓库克隆体积。'), CORAL)
    smart_card(s, 78, 622, 678, 192, SKY, '黄金固件回归测试（Golden Fixture Unit Tests）',
               ('每次调配或升级工具后花 < 1 秒运行确定性微算例 pytest / testthat：',
                '• 校验 0-based [9, 10) → 1-based [10, 10] 精确守恒；',
                '• 校验 CLR 对数比 ln(2) 不变性及端到端 -profile test 小跑通。'), BLUE)

    smart_card(s, 842, 266, 678, 174, SKY, 'Nextflow DSL2 通道驱动与 32 位任务哈希缓存',
               ('每个 Process 基于“输入指纹 + 执行脚本 + 参数”生成独立 work/xx/yyyyyy 沙盒；',
                '长流程崩溃修复后凭 -resume 瞬间毫秒跳过全部未变动已完成节点。'), BLUE)
    smart_card(s, 842, 456, 678, 196, ROSE, '高危陷阱：publishDir 默认 symlink 制造“死链空目录”',
               ('如果不写 mode: "copy"，结果文件夹中仅仅创建指向 work/ 缓存池的软链接；',
                '当超算 30 天临时盘清理策略清除 work/ 或手动瘦身删缓存时，成果文件全数作废变死链！',
                '长期归档输出务必明确配置：publishDir "${params.outdir}", mode: "copy"。'), CORAL)
    smart_card(s, 842, 668, 678, 146, PALE, '临床流水线自带审计参数',
               ('附带 -with-report、-with-trace 与 -with-timeline 一并归档逐样本 CPU/内存日志。',), INK)

    s.foot('工程规范适用所有专题脚本开发与大型人群多中心队列生产流水线。')
    return s.save(dict(
        gitignore_patterns=['*.fastq.gz', '*.bam', '*.vcf.gz', '*.h5ad', '*.sif', 'work/', '.env'],
        nextflow_publish_default='symlink',
        nextflow_safe_mode='copy',
        golden_unit_tests=dict(bed0=[9, 10], gff1=[10, 10]),
    ))


def orthology_and_graph_formats():
    s = BaseSVG('00-orthology-and-graph-formats.svg',
                '跨物种直系同源映射（1-to-many 稀释防线）与 GFA/rGFA/GAF 图格式规范',
                '非模式物种 1 对多映射直接展开会人为膨胀富集显著性；非线性变异图依靠 GFA (S/L/W) 与 rGFA (SR=0) 兼容参考定位', 920)
    pair(s, 678,
         ('直系同源 Ortholog vs 1-to-many 富集分母污染', '1 个差异基因展开成 4 个人类旁系会把命中计数翻 4 倍导致假阳性'),
         ('非线性图泛基因组规范：GFA / rGFA / GAF 容器族', 'S 节点、L 反向边与 W 单倍型路网；rGFA 用 SN/SO/SR=0 回溯参考'))

    smart_card(s, 78, 266, 678, 184, ROSE, '致命常见误操作：把 1-to-many 旁系全部摊平送入人类 GO/KEGG 检验',
               ('非模式/畜禽基因 X 往往对应人类基因库中 4 个同源符号 {X1, X2, X3, X4}；',
                '直接展开送检会让单一差异信号被重复计作 4 次命中！并误用 20,000 人类全集当作检验分母！'), CORAL)
    smart_card(s, 78, 468, 678, 174, MINT, '跨物种注释双保险纠偏操作规范',
               ('1. 借助 OrthoFinder / BioMart 仅保留 1-to-1 高置信同源或统计前按“原基因唯一保留 1 份”归并；',
                '2. 用 eggNOG-mapper 直接注释原生物种序列做原生 GO/Pfam 富集，避免转 ID 掉信号。'), TEAL)
    smart_card(s, 78, 660, 678, 154, PALE, '农业动物与跨版本库铁律',
               ('使用 Animal QTLdb / OMIA / FarmGTEx 前必锁具体参考版本，历史坐标查重必经 liftOver 统一。',), MUTED)

    smart_table(s, (842, 994, 1244, 1520), 270, 60,
                ('图泛格式标签', '语法载体内容', '全生态关键兼容性规则'),
                [('GFA S / L', 'S 存片段碱基；L 存 + / - 边', '反向连接天然表示大型染色体倒位重排'),
                 ('GFA W / P', '记录样本完整单倍型行走路径', '缺少 W/P 的纯拓扑图会引起比对路径指数爆炸'),
                 ('rGFA SN/SO/SR', '附着主参考源名、偏移与秩', 'SR=0 标定主参考主干，无缝互转坐标'),
                 ('GAF 图比对', '记录读段遍历 >n1<n2>n3 序列轨迹', '类比线性 PAF；vg giraffe 与 GraphAligner 原生输出')],
                color=BLUE, highlights=(1, 2), font_size=15)

    smart_card(s, 842, 594, 678, 220, SKY, 'Ensembl VEP 离线锁版交付规范',
               ('批量注释变异 HIGH / MODERATE 影响时严禁临时联网拉取不稳定远端库，',
                '必须在工作流内冻结与参考基因组完全匹配的离线 cache 发布号（如 Ensembl release 112）。',), BLUE)

    s.foot('跨物种映射须防 1-to-many 富集稀释；图泛格式 GFA/rGFA/GAF 是非线性组装与群体分型通用数据总线。')
    return s.save(dict(
        example_1to4_inflation=4,
        gfa_tags=['S', 'L', 'W/P', 'rGFA_SN_SO_SR'],
    ))


def longitudinal_rrm_and_skew():
    s = BaseSVG('00-longitudinal-rrm-and-skew-norm.svg',
                '纵向随机回归（Legendre RRM）与极高分泌蛋白引起的组分偏斜假下调',
                '正交 Legendre 基消除高次时间共线性并必加永久环境 pe；分泌蛋白暴涨占 60% 深度会令普通标准化制造 0.444× 假下调', 920)
    pair(s, 678,
         ('正交 Legendre 多项式 RRM 与环境反应规范建模', '映射 t* ∈ [−1, 1]，分离基准 φ₀ 与衰减/耐逆斜率 φ₁'),
         ('固定总深 40M 下“分泌基因暴涨压榨看家基因”假下调算例', '其余基因真实表达 1.0×，仅因占比 90%→40% 看似暴跌 0.444×'))

    smart_card(s, 78, 266, 678, 184, SKY, 'Legendre 多项式纵向随机回归核心公式（2–3 阶最稳）',
               ('先归一至 t* ∈ [−1, 1] 消除 t 与 t² 强共线矩阵病态；再拟合：',
                '• φ₀ 截距项：评估全周期均值；  • φ₁ 斜率项：量化老化持久力或随环境恶化（如 THI）变化斜率；',
                '• 警示：5 阶以上边缘端（Runge 振荡）方差暴走，死淘未来时间严禁填 0 必须留空 NA！'), BLUE)
    smart_card(s, 78, 468, 678, 174, ROSE, '致命常见漏项：纵向模型忘记加“永久环境随机回归 pe”！',
               ('同一个体跨时间重复记录共享固有的非遗传体制，若漏掉永久环境项 pe，',
                '这部分个体间持久方差会被迫全数坍进遗传组分，令估计出的遗传力 h² 严重虚高！'), CORAL)
    smart_card(s, 78, 660, 678, 154, PALE, '跨领域通用场景',
               ('适用全生命周期生长/产蛋曲线、微生物纵向跟踪与多温度梯度环境反应规范分析。',), MUTED)

    smart_card(s, 842, 266, 678, 286, ROSE, '文库总深固定 40M 下“非分泌背景基因”被挤压假象', (), CORAL)
    xp, yp = axes(s, 960, 342, 440, 124, (), [0, 20, 120], 3, 132, '', '非分泌背景占文库比例 (%)', xmin=0)
    s.rect(xp(0.8) - 44, yp(90), 88, yp(0) - yp(90), TEAL, r=4)
    center(s, xp(0.8), yp(90) - 9, '90% 占比 (基准 1.0×)', 15, TEAL, 700)
    center(s, xp(0.8), yp(0) + 22, '对照稳态组', 15, INK, 700)
    s.rect(xp(2.2) - 44, yp(40), 88, yp(0) - yp(40), CORAL, r=5)
    center(s, xp(2.2), yp(40) - 9, '40% ⇒ 0.444× (log₂FC −1.17)', 15, CORAL, 700)
    center(s, xp(2.2), yp(0) + 22, '分泌暴发组 (60%被占)', 15, INK, 700)

    smart_card(s, 842, 568, 678, 246, MINT, '极偏斜转录组标准化双路纠偏准则',
               ('当极少数高表达基因（如肝卵黄 VTG、乳腺酪蛋白、血红蛋白）吞掉 >40–60% 总测序深度时：',
                '1. 湿实验配等细胞外源 ERCC Spike-in 追踪绝对倍数扩增；',
                '2. 纯生信剔除 Top 高表达巨头后用剩余稳态背景基因集重算 DESeq2 controlGenes 校正因子！'), TEAL)

    s.foot('定量算例：其余基因实则保持 1.0x 未跌，但比例由 90% 缩至 40% ⇒ 40/90 = 0.444x（log2FC ≈ -1.17）假显著下调。')
    return s.save(dict(
        legendre_interval=[-1, 1],
        skew_example=dict(ctrl_other_pct=90, active_other_pct=40, fake_fc=0.444, fake_log2fc=-1.17),
    ))


def gpu_pipeline_and_leakage():
    s = BaseSVG('00-gpu-pipeline-and-leakage-audit.svg',
                'GPU 混合精度显存、零拷贝 I/O 喂数与生物机器学习防泄漏切分基准',
                '全参训练静态显存约达推理的 8–9 倍；GPU-Util 抖动源自碎文件随机读；序列模型须执行 MMseqs2 ≤30% 或整染色体防泄漏', 920)
    pair(s, 678,
         ('GPU 显存估算（BF16 vs 激活爆炸）与防饿死 I/O 管线', '训练静态占 ~8–9× 推理；长序列 O(L²) 必靠 FlashAttention 降维'),
         ('生物信息防作弊：拒绝行随机切分，严守聚类/染色体留出', '蛋白按 MMseqs2 ≤30% 聚类；DNA 按整染色体留出；群按供体整块'))

    smart_card(s, 78, 266, 678, 174, SKY, '显存构成真账：全参数训练占用 ≈ 8–9 倍于仅前向推理',
               ('• 7B 参数 BF16 推理权重仅约 14 GB；开启 AdamW 训练需保存权重、梯度及 FP32 优化器副本约 16–18 GB / 1B！',
                '• 强烈首选 BF16（保持 8 位指数域）取代易梯度溢出的 FP16；结合 LoRA（仅训 <1%）与梯度检查点可极大瘦身。'), BLUE)
    smart_card(s, 78, 458, 678, 174, ROSE, '为什么 16,384 bp 长序列会炸出 CUDA OOM 显存溢出？',
               ('标准自注意力矩阵规模呈 O(L²) 膨胀（长度翻 16 倍 ⇒ 256× 显存！）；',
                '长序列生信建模务必启用 FlashAttention-2 / torch.sdpa 将显存物化复杂度削回 O(L) 线性边界！'), CORAL)
    smart_card(s, 78, 650, 678, 164, SAND, '拒绝百万碎文件把显卡饿死：GPU-Util 锯齿归零诊断',
               ('把零碎 FASTA/CSV 提前打包为顺序 WebDataset (.tar) / 分块 Zarr / Parquet + $TMPDIR 预缓存并设 pin_memory=True！',), GOLD_INK)

    smart_table(s, (842, 996, 1236, 1520), 270, 74,
                ('模型输入对象', '随机切分为什么假高分作弊', '合规无泄漏黄金留出规范'),
                [('蛋白质序列', '同源家族 85% 相似等于背题', 'MMseqs2 / CD-HIT ≤ 30% 聚簇严格分离'),
                 ('基因组 DNA', '邻近滑窗片段互相重合并保守', '按整条染色体（如留出 chr8/chr9）留出测试'),
                 ('单细胞 / 群体', '同一病人细胞或姐妹被拆两侧', '按独立病人/供体 GroupKFold 或世代前瞻切分')],
                color=TEAL, highlights=(0, 1), font_size=15)

    smart_card(s, 842, 588, 678, 226, MINT, '复现性锁闭与计算审计四要素',
               ('模型训练脚本与下游验证分离：固定随机种子并核查多卡规约同步，',
                '绝不允许拿预训练语料已见过的验证蛋白结构或未去重家族去刷 SOTA 榜单误导湿实验立项！',), TEAL)

    s.foot('L 增 16× 致注意力条目 256×；训练静态开销约为推理 8–9x；蛋白防泄漏通用基准门槛 MMseqs2 ≤30%。')
    return s.save(dict(
        gpu_multiplier=[8, 9],
        attention_blowup=256,
        mmseqs_cutoff_pct=30,
    ))


FIGURES = (
    bedtools_and_sort,
    sparse_and_parquet,
    survival_and_deff,
    pca_umap_geometry,
    hpc_slurm_containers,
    git_nextflow_testing,
    orthology_and_graph_formats,
    longitudinal_rrm_and_skew,
    gpu_pipeline_and_leakage,
)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--audit', type=Path, help='render PNG previews and write a geometry audit report')
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    paths = [figure() for figure in FIGURES]
    if args.audit:
        return 0 if audit(paths, args.audit, prefix='base-ext-preview-') else 1
    for path in paths:
        print(path.name)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
