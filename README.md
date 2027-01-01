# BioWiki · 中文生物信息学

[从六个样本读懂一张结果表](https://spiralkernel.github.io/bioinfo-wiki-migrated/#read/17856bdc829d26)　·　[互动例题](https://spiralkernel.github.io/bioinfo-wiki-migrated/#examples)

[在线阅读](https://spiralkernel.github.io/bioinfo-wiki-migrated/)　·　[专题目录](wiki/README.md)　·　[关键词库](wiki/关键词库/README.md)　·　[离线阅读包](https://github.com/SpiralKernel/bioinfo-wiki-migrated/archive/refs/heads/main.zip)

从测序信号、遗传变异到多组学和生物基础模型，按专题读长文，也可以按术语查定义、公式和算例。

![BioWiki 首页](media/home.png)

## 阅读与检索

下载并解压仓库，打开 [docs/index.html](docs/index.html) 即可离线阅读。用 **Ctrl + K** 或 **/** 搜索文章、英文别名和插图。阅读时点击术语查看释义，点击图片放大。收藏与进度保存在当前浏览器。

## 专题

| 专题 | 文章 | 插图 |
| --- | ---: | ---: |
| [00 · 公共基座](wiki/00-公共基座/README.md) | 20 | 19 |
| [01 · 测序技术与基因组变异](wiki/01-测序技术与基因组变异/README.md) | 7 | 28 |
| [02 · 群体遗传与选择信号](wiki/02-群体遗传与选择信号/README.md) | 7 | 20 |
| [03 · GWAS与Post-GWAS](wiki/03-GWAS与Post-GWAS/README.md) | 7 | 19 |
| [04 · 转录组与多组学定量](wiki/04-转录组与多组学定量/README.md) | 7 | 19 |
| [05 · 基因组预测与数量遗传](wiki/05-基因组预测与数量遗传/README.md) | 7 | 19 |
| [06 · 序列比对组装与分子演化](wiki/06-序列比对组装与分子演化/README.md) | 6 | 18 |
| [07 · 转录调控网络剪接与因果推断](wiki/07-转录调控网络剪接与因果推断/README.md) | 6 | 18 |
| [08 · 蛋白质结构预测与功能设计](wiki/08-蛋白质结构预测与功能设计/README.md) | 7 | 19 |
| [09 · 宏基因组与微生物组全流程](wiki/09-宏基因组与微生物组全流程/README.md) | 7 | 19 |
| [10 · 空间组学与单细胞多模态整合](wiki/10-空间组学与单细胞多模态整合/README.md) | 6 | 18 |
| [11 · 生物基础模型与Transformer应用](wiki/11-生物基础模型与Transformer应用/README.md) | 7 | 19 |
| [12 · T2T基因组与图泛基因组](wiki/12-T2T基因组与图泛基因组/README.md) | 7 | 19 |
| [13 · 蛋鸡遗传育种与生信实战](wiki/13-蛋鸡遗传育种与生信实战/README.md) | 15 | 30 |
| [14 · 表观基因组与三维染色质架构](wiki/14-表观基因组与三维染色质架构/README.md) | 7 | 19 |
| [15 · 质谱蛋白组与非靶向代谢组全流程](wiki/15-质谱蛋白组与非靶向代谢组全流程/README.md) | 7 | 19 |
| [16 · 病毒基因组与流行病学实时追踪](wiki/16-病毒基因组与流行病学实时追踪/README.md) | 7 | 19 |
| [17 · 全长异构体与表观转录组](wiki/17-全长异构体与表观转录组/README.md) | 7 | 19 |
| [18 · 系统生物学与代谢通量建模](wiki/18-系统生物学与代谢通量建模/README.md) | 6 | 18 |
| [19 · 免疫信息学与适应性免疫组库](wiki/19-免疫信息学与适应性免疫组库/README.md) | 7 | 19 |
| [20 · CRISPR功能筛选与PerturbSeq](wiki/20-CRISPR功能筛选与PerturbSeq/README.md) | 6 | 18 |
| [21 · 肿瘤体细胞基因组与精准肿瘤](wiki/21-肿瘤体细胞基因组与精准肿瘤/README.md) | 8 | 20 |
| [22 · 古DNA降解样本与环境DNA生信](wiki/22-古DNA降解样本与环境DNA生信/README.md) | 6 | 12 |
| [23 · 基因功能注释与通路富集](wiki/23-基因功能注释与通路富集/README.md) | 6 | 6 |
| [24 · 纵向表型与缺失数据](wiki/24-纵向表型与缺失数据/README.md) | 6 | 6 |
| [25 · 多研究整合与Meta分析](wiki/25-多研究整合与Meta分析/README.md) | 6 | 6 |
| [26 · 预测模型验证与跨群体迁移](wiki/26-预测模型验证与跨群体迁移/README.md) | 6 | 6 |

## 维护

在 [wiki](wiki/) 编辑 Markdown。用 Node.js 22 和 npm 在仓库根目录运行以下命令。

```bash
bash wiki/.web/preview.sh
```

[本机预览](http://127.0.0.1:4173/) 会随笔记保存刷新。发布前运行 `bash wiki/.web/preview.sh --build`，将生成的 `wiki/.web/dist/` 同步到 `docs/`，并保留 `docs/.nojekyll`。详见[维护说明](wiki/.web/维护说明.md)。

[旧版知识库与配套算例](https://github.com/SpiralKernel/bioinfo-wiki-migrated/tree/f6c9c6fdce5c30ad2183f5aebc151a45c4916f10)
