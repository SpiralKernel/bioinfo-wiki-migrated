# 05｜空间细胞通讯、配受体推断与细胞微生态（Niche）建模

> **核心定位**：传统单细胞细胞通讯分析（如早期 `CellPhoneDB` 或非空间版 `CellChat`）把整块组织打碎后仅按“簇均值表达量”匹配配受体对，常常把物理上相隔数毫米甚至分处肿瘤坏死区与外周淋巴区的细胞“凭空连线”。本章系统解析引入空间物理距离与资源竞争制约的 `COMMOT` 与 `CellChat v2`、基于多视野岭回归分离局域与远距调控的 `MISTy`，以及从细胞空间邻域图谱中识别结构域微生态（Tissue Niche / 三级淋巴结构 TLS）的图神经网络与基因程序建模。
>
> **前置联系**：细胞空间坐标提取与细胞分割溢漏防线见[原位成像空间组学细胞分割误差与邻域微环境分析](02-原位成像空间组学细胞分割误差与邻域微环境分析.md)；宏观组织结构域识别与切片跨批配准见[空间可变基因 SVG 与组织结构域空间聚类识别](03-空间可变基因SVG与组织结构域空间聚类识别.md)。

---

## 一、为什么非空间单细胞通讯分析会制造大量“隔空伪连线”？

经典的非空间单细胞配受体推断框架（如早期 `CellPhoneDB` v2/v3，Efremova 等, *Nat Protoc*, 2020）只输入单细胞表达矩阵与细胞类型标签。其隐含假设极其危险：**任何高表达配体 $L$ 的发送细胞簇 $A$，都可以与高表达受体 $R$ 的接收细胞簇 $B$ 自由发生通讯，完全无视两者在实体组织内是否真实接触或处在旁分泌有效扩散半径内**。

在实体瘤、淋巴结或脑皮层切片中，这直接引发两类经典假阳性：
1. **跨解剖屏障伪通讯**：例如肿瘤核心乏氧区的巨噬细胞与纤维包膜外侧未浸润的成纤维细胞，之间隔着致密基质屏障与数千微米距离，传统置换检验仍因双方高表达而报错为极显著互作；
2. **忽视竞争性耗竭与多聚体短板效应**：多条分泌通路共争有限的游离配体分子时，常规打分仅按每对簇独立平均，既不守恒配体供给总量，也忽略异源多聚体受体（Heteromeric Receptor）受制于最低亚基（木桶短板）的限制。

> [!TIP]
> 即便被迫使用非空间 `CellPhoneDB`，在具备明确解剖分区标签时也必须通过 `microenvs_file_path` 将互作限制在同一微环境隔室内（`cpdb_statistical_analysis_method.call(..., microenvs_file_path=...)`），避免跨隔室配对。

---

## 二、引入空间物理边界的通讯推断：`COMMOT` 与 `CellChat v2`

在空间转录组与原位单细胞成像数据上，细胞通讯推断需要同时尊重**空间截断尺度**与**分子竞争机制**（图 10-05-1）。

![COMMOT 集体制约最优传输与 CellChat v2 距离衰减对比](assets/10-05-spatial-ccc-commot-and-cellchatv2.svg)

### 1. `COMMOT`：集体制约非平衡最优传输（Collective Unbalanced OT）

`COMMOT`（Cang 等, *Nat Methods*, 2023）的核心突破在于把多对多配受体通讯重构为**带空间截断惩罚的非平衡最优传输（Unbalanced Optimal Transport）问题**：
- **供给与需求守恒（竞争性分配）**：对于每条信号通路中的多组配受体，单个细胞分泌出的某配体总量有上限；如果周围多个竞争性受体细胞同时争夺有限配体，最优传输矩阵必须协调分配，不能无中生有；
- **硬距离截断 `dis_thr`**：在代价矩阵 $C_{ij}$ 中超过物理扩散阈值（如 `dis_thr = 50 µm`）的细胞对被赋予无穷大代价并被硬性阻断。因此相距 $20\text{ µm}$ 的一对旁分泌细胞通道畅通，而相距 $120\text{ µm}$ 的一对远隔细胞运输通量严格为零；
- **异源多聚体极小值规则**：当受体由多个亚基组成（如 `heteromeric=True, heteromeric_rule="min"`），以最稀缺亚基的表达量决定接收能力。

```python
import commot as ct

# 务必确保 adata.obsm["spatial"] 与 dis_thr 的物理单位统一（如微米 µm）
ct.tl.spatial_communication(
    adata,
    database_name="cellchat",
    df_ligrec=df_lr,
    dis_thr=50,            # 例如旁分泌严格限制在 50 µm 内
    heteromeric=True,
    heteromeric_rule="min",
    cost_type="euc",
    cot_eps_p=0.1,
    cot_rho=10.0,
)
```

### 2. `CellChat v2`：基于空间坐标的距离缩放与接触依赖切换

`CellChat v2`（Jin 等, *Nat Protoc*, 2025）通过 `createCellChat(..., datatype="spatial", coordinates=xy, spatial.factors=...)` 显式接入切片物理尺度因子（`ratio` 将像素/ spot 坐标换算为微米，并给定中心距容差 `tol`），在核心函数 `computeCommunProb()` 中引入显式距离衰减权重：
- **源码级默认参数辨析**：默认 `interaction.range = 250`（µm）、`scale.distance = 0.01`、`k.min = 10`（互作最小连通细胞/点对数量下限），以及 `contact.range = NULL`。
- **接触依赖信号（Contact-dependent / Juxtacrine）的尺度适配**：当设定 `contact.dependent = TRUE` 分析 Notch、Eph/Ephrin 等膜接触信号时，**绝不能沿用 $250\text{ µm}$ 扩散范围**——高分辨率单细胞原位平台通常设置 `contact.range ~ 10 µm`（相邻细胞接触物理尺度），而在传统 Visium（spot 中心距 $100\text{ µm}$）上则被迫设为 `~ 100 µm` 的相邻 spot 容差；因此发表结果时必须注明所依赖坐标尺度究竟反映“真正膜接触”还是“spot 邻接”。

---

## 三、多视野空间方差分解：`MISTy` 的局域与远距效应归因

很多时候我们并不想先入为主锁定文献数据库里的“某对特定配受体”，而是想回答一个更基础的定量问题：**“肿瘤微环境中某个细胞（或 spot）的某标志基因表达方差，究竟有多大比例来自它自身内部转录状态，又有多少是由紧邻接触微环境，以及百微米级远距旁分泌信号额外解释的？”**

`MISTy`（Multiview Intercellular Spatial Modeling Framework, Tanevski 等, *Genome Biol*, 2022）采用透明、可验证的三层空间视野（Views）随机森林与岭回归元模型（Meta-model）体系来拆解该问题（图 10-05-2）：

![MISTy 多视野空间特征拆分与 R 方解释度归因解析](assets/10-05-misty-multiview-spatial-attribution.svg)

1. **三类显式空间视野构造**：
   - **`intraview`（胞内视野）**：仅利用同一位置自身其他标志物去预测目标基因表达（基线模型）；
   - **`juxtaview`（近邻接触视野）**：聚合半径阈值 `neighbor.thr`（如物理相邻细胞层）内的邻居均值表达；
   - **`paraview`（远距旁分泌视野）**：以高斯核函数权重 $\exp(-d_{ij}^2 / l^2)$（参数为特征扩散长度尺度 `l`）对中远距离的整个组织周边做加权求和。
2. **岭回归元模型与方差解释增量（`gain.R2`）**：
   先分别用各视野的独立基预测器（如随机森林）交叉验证拟合目标表达，再用非线性非负约束或岭回归元模型组合预测结果，对比“仅 `intraview`”与“联合 `intra + juxta + para`”的决定系数增益：
   - 例如当 `intraview` 独自解释 `R² = 0.30`，加入微环境视野后提升到 `R² = 0.45`，则微环境带来了 **`+15` 个百分点（+0.15）的空间解释度增益**。

> [!WARNING]
> **MISTy 结果解释的三大科学边界**：
> 1. **共线性下的归属可互换性**：如果近邻细胞和远距离细胞恰好呈现一致的空间梯度（共线性极高），岭回归模型会把解释权在 `juxta` 与 `para` 之间摊分或倾斜，单凭单一阈值不能截然切割“纯接触 vs 纯旁分泌”；
> 2. **解释力增量 $\neq$ 配受体因果**：即便 `paraview` 贡献显著且某个配体权重名列前茅，它揭示的依然是**空间协变预测关系**，既可能是共用缺氧区域上游因子造成的混杂，也可能是细胞迁移聚类而非配体诱导转录；
> 3. **视野重叠度与过拟合排查**：需在交叉验证下检查 `gain.R2` 的跨样本稳定性，并警惕在极小视野半径下近邻污染导致 `juxtaview` 虚高（见第二章分割溢漏）。

```r
library(mistyR)

views <- create_initial_view(expr) %>%
  add_juxtaview(pos, neighbor.thr = 15) %>%
  add_paraview(pos, l = 120, family = "gaussian")

misty_res <- run_misty(views)
collect_results(misty_res)
```

---

## 四、组织微生态（Tissue Niche）与功能区界定：`NicheCompass` 与跨队列结构验证

当研究目标超越单对互作，转向定义贯穿患者切片的“功能微生态单元（Tissue Niches）”——例如富含 `CXCL13+` Tfh 细胞、滤泡树突状细胞与 B 细胞的**三级淋巴结构（Tertiary Lymphoid Structure, TLS）**，或是巨噬细胞包裹缺氧肿瘤细胞形成的免疫抑制壁垒时，仅靠单细胞聚类已经力有不逮。

### 1. 图神经网络与先验基因程序建模：`NicheCompass`

`NicheCompass`（Birk 等, *Nat Genet*, 2025）建立在空间邻接图自编码器之上（图 10-05-3），兼顾无监督发现与可解释机制：
- **先验基因程序（Gene Programs, GPs）对齐**：利用已知细胞通讯、代谢通路或配受体交互字典（`add_gps_from_gp_dict_to_adata`），赋予隐空间中的部分维度明确的发送端/接收端基因程序含义，其余未约束维度保留作为新发现程序（*de novo* GPs）；
- **空间自监督重建**：编码器沿空间邻接图聚合中心细胞及邻域表达信息，同时解码重建中心基因表达与局部邻域配受体边（Edges）特征；
- 模型训练完成后，按低维微生态程序得分即可跨多张切片、跨患者直接划定功能一致的 Niche 结构域，而非把每张切片聚成互不相认的孤立岛屿。

```python
import nichecompass as nc

nc.utils.add_gps_from_gp_dict_to_adata(adata, gp_dict=gp_dict)
model = nc.models.NicheCompass(adata, counts_key="counts", adj_key="spatial_connectivities")
model.train(n_epochs=400, edge_batch_size=1024)
```

![细胞微生态 NicheCompass 基因程序对齐与三级淋巴结构界定图](assets/10-05-tissue-niches-nichecompass-and-tls.svg)

### 2. Niche 界定的最低可信度防线（与“空间域平滑”区分）

| 评估维度 | 合格的微生态（Tissue Niche）证据 | 不可接受的分析伪影 |
|---|---|---|
| **跨切片/跨患者重现性** | 相同细胞组成与微生态程序在多例独立患者的留出切片中可重复检出 | 仅在单一患者的单个视野内成立（批次/组织边缘伪影） |
| **多尺度（Multi-scale）敏感性** | 在不同邻居半径 $k=10 \sim 30$ 或微米尺度下结构域核心区与标志基因保持稳定 | 稍微修改邻域半径，核心微生态结构域瞬间瓦解或大面积分裂 |
| **组成 vs 空间关联分离** | 同时检验了细胞比例差异以及共现细胞的表达状态重编程（例如进入该 Niche 后高表达 `ISG / TGFB` 程序） | 仅因某几个细胞聚集在一起取了个新名字，未能证明微环境诱导的功能分化 |

---

## 五、实战排查清单（Spatial CCC & Niche Checklist）

- [ ] **物理单位与坐标一致性**：在运行 `COMMOT`、`CellChat v2` 或 `MISTy` 前，显式验证 `obsm["spatial"]` 的数值单位（像素 vs 微米），确保 `dis_thr`、`interaction.range`、`contact.range` 与 `paraview l` 处于同一物理尺度。
- [ ] **跨细胞分割溢漏联动复核**：当报告两个紧邻异型细胞之间存在强烈的膜接触互作（如 `CD8+ T 细胞 ↔ 肿瘤细胞` 配受体高分）时，回查核实是否因分割边界向膜外膨胀把对方细胞质内的配受体强行合并在同一个细胞里（伪自泌/假旁分泌）。
- [ ] **`MISTy` 多视野共线性检查**：明确标注各视野特征间的相关度，将 `gain.R2` 表述为“空间背景表达带来的条件预测力增益”，严禁偷换为单向因果调控证据。
- [ ] **跨患者微生态复用校验**：定义任何新 Niche 或临床预测标签（如 TLS 成熟度评分）时，保留未参与模型训练的独立患者切片进行盲测投射（Cross-patient Validation），避免将个体样本固有结构过度拟合为普遍肿瘤微生态。

---

## 延伸阅读（本专题关键词卡）

- [空间通讯 COMMOT 最优传输与 CellChat v2 距离截断](../关键词库/空间与多模态/空间通讯COMMOT最优传输与CellChat_v2距离截断.md)
- [多视野空间归因 MISTy 局域与远距效应](../关键词库/空间与多模态/多视野空间归因MISTy局域与远距效应.md)
- [细胞微生态 NicheCompass 基因程序与结构域界定](../关键词库/空间与多模态/细胞微生态NicheCompass基因程序与结构域界定.md)
- 回顾前章：[空间可变基因 SVG 与组织结构域空间聚类识别](03-空间可变基因SVG与组织结构域空间聚类识别.md)
