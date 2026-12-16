# 1. 设置工作目录
setwd("D:/GSE113957_Aging_Clock")

# 2. 自动检查并安装缺失的包（已安装的会自动跳过）
cran_pkgs <- c("data.table", "tidyverse", "glmnet", "ggpubr", "patchwork")
missing_cran <- cran_pkgs[!cran_pkgs %in% installed.packages()[, "Package"]]
if (length(missing_cran) > 0) install.packages(missing_cran)

if (!requireNamespace("GEOquery", quietly = TRUE)) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install("GEOquery")
}

library(data.table)
library(GEOquery)

# 3. 下载表达矩阵（约 7.2 MB）
options(timeout = 300)
fpkm_path <- "data/GSE113957_fpkm.txt.gz"
if (!file.exists(fpkm_path)) {
  download.file(
    url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE113nnn/GSE113957/suppl/GSE113957_fpkm.txt.gz",
    destfile = fpkm_path,
    mode = "wb"
  )
}

# 4. 读取并查看表达矩阵结构
fpkm_raw <- fread(fpkm_path)
cat("=== 表达矩阵维度 (行 x 列) ===\n")
print(dim(fpkm_raw))
cat("=== 前 15 列列名 ===\n")
print(colnames(fpkm_raw)[1:15])

# 5. 获取临床元数据并查看年龄与分组字段
gse <- getGEO("GSE113957", destdir = "data/", getGPL = FALSE)
pheno_raw <- Biobase::pData(gse[[1]])
cat("=== 元数据关键列预览 ===\n")
key_cols <- grep("title|characteristics", colnames(pheno_raw), value = TRUE)
print(head(pheno_raw[, key_cols], 5))