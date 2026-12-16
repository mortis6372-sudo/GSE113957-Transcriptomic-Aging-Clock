# GSE113957 Transcriptomic Aging Clock & Progeria (HGPS) Validation

基于人类皮肤成纤维细胞全生命周期转录组数据（**GSE113957**, *Fleischer et al., Genome Biology, 2018*）构建弹性网络（Elastic Net）转录组衰老时钟，评估早衰症（HGPS）患者的生物学年龄加速特征，并结合全转录组 GSEA 与国家生物信息中心（CNCB）**Aging Atlas** 数据库进行功能与机制验证。

---

## 1. 分析流程与仓库结构

```text
GSE113957-Transcriptomic-Aging-Clock/
├── scripts/
│   ├── 01_download_and_check.R          # GEO 数据下载与双平台 (GPL16791/GPL18573) 元数据提取
│   ├── 02_clean_and_clock.R             # 表达矩阵清洗、防数据泄露 133 折 LOOCV 建模与 HGPS 验证
│   ├── 03_enrichment_and_validation.R   # 时钟核心基因 GO 富集与 CNCB Aging Atlas Fisher 精确检验
│   └── 04_gsea_and_final_plot.R         # 全转录组年龄相关性 GSEA 通路分析与高清组合图导出
└── results/
    ├── GSE113957_Aging_Clock_Summary.png    # 衰老时钟预测散点图、HGPS 对比箱线图与 Top 20 权重基因
    ├── GSE113957_GSEA_and_AgingAtlas.png    # 全转录组 GO-BP GSEA 通路与 Aging Atlas 命中基因权重图
    ├── aging_clock_predictions.csv          # 健康队列 LOOCV 与 HGPS 样本预测年龄明细
    ├── clock_genes_weights.csv              # 75 个非零权重时钟基因列表及系数
    ├── aging_atlas_overlap_genes.csv        # Aging Atlas 交叉验证命中的核心衰老基因
    └── whole_transcriptome_GSEA_GO_BP.csv   # 657 条显著富集的 GO-BP 通路结果 (BH q < 0.05)
