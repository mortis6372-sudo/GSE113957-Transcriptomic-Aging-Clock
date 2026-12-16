# ==========================================
# 0. 检查并加载依赖包
# ==========================================
options(timeout = 300)
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")

bioc_pkgs <- c("clusterProfiler", "org.Hs.eg.db")
missing_bioc <- bioc_pkgs[!bioc_pkgs %in% installed.packages()[, "Package"]]
if (length(missing_bioc) > 0) BiocManager::install(missing_bioc, ask = FALSE, update = FALSE)

library(clusterProfiler)
library(org.Hs.eg.db)
library(data.table)
library(tidyverse)
library(patchwork)

setwd("D:/GSE113957_Aging_Clock")

# 读取时钟基因权重表
clock_genes <- fread("results/clock_genes_weights.csv") %>% as_tibble()
cat(sprintf("已读取时钟基因数：%d\n", nrow(clock_genes)))

# 获取背景基因集（优先直接用内存中的 expr_log 或 X_healthy）
if (exists("expr_log")) {
  bg_syms_raw <- rownames(expr_log)
} else if (exists("X_healthy")) {
  bg_syms_raw <- colnames(X_healthy)
} else {
  stop("内存中未找到背景基因列表，请先运行 02 脚本前两步。")
}
cat(sprintf("背景高表达基因总数：%d\n", length(bg_syms_raw)))

# ==========================================
# 1. GO 生物学过程（BP）富集分析
# ==========================================
gene_map <- bitr(clock_genes$gene, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
bg_map   <- bitr(bg_syms_raw,      fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
cat(sprintf("成功映射 Entrez ID：%d / %d 个时钟基因\n", nrow(gene_map), nrow(clock_genes)))

ego_bp <- enrichGO(
  gene          = unique(gene_map$ENTREZID),
  universe      = unique(bg_map$ENTREZID),
  OrgDb         = org.Hs.eg.db,
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.20,
  readable      = TRUE
)

ego_df <- as.data.frame(ego_bp)
go_subtitle <- "BH-adjusted q < 0.20"

if (nrow(ego_df) == 0) {
  cat("严格校正阈值下显著通路为 0，切换为原始 p < 0.05 输出探索性 GO 富集趋势...\n")
  ego_bp <- enrichGO(
    gene          = unique(gene_map$ENTREZID),
    universe      = unique(bg_map$ENTREZID),
    OrgDb         = org.Hs.eg.db,
    ont           = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 1,
    readable      = TRUE
  )
  ego_df <- as.data.frame(ego_bp)
  go_subtitle <- "Exploratory enrichment (raw p < 0.05)"
}

write.csv(ego_df, "results/clock_genes_GO_BP_enrichment.csv", row.names = FALSE)
cat(sprintf("导出 GO-BP 通路数：%d\n", nrow(ego_df)))

p_go <- if (nrow(ego_df) > 0) {
  ego_df %>%
    slice_head(n = 12) %>%
    mutate(
      GeneRatio_num = sapply(strsplit(GeneRatio, "/"), function(x) as.numeric(x[1]) / as.numeric(x[2])),
      Description   = str_wrap(Description, width = 42),
      Description   = fct_reorder(Description, GeneRatio_num)
    ) %>%
    ggplot(aes(x = GeneRatio_num, y = Description, size = Count, color = pvalue)) +
    geom_point(alpha = 0.85) +
    scale_color_gradient(low = "#D7191C", high = "#2C7BB6", name = "P-value") +
    labs(title = "GO Biological Process Enrichment of Clock Genes",
         subtitle = go_subtitle, x = "Gene Ratio", y = NULL) +
    theme_bw(base_size = 11)
} else {
  ggplot() + annotate("text", x = 0.5, y = 0.5, label = "No enriched GO terms found") + theme_void()
}

# ==========================================
# 2. Aging Atlas 交集验证（锁定读取合并后的 503 行总表）
# ==========================================
atlas_raw <- fread("data/aging_atlas_human.csv")
cat(sprintf("成功读取 Aging Atlas 总表，共 %d 行\n", nrow(atlas_raw)))

sym_col <- grep("^symbol$|gene_symbol|^gene$", colnames(atlas_raw), ignore.case = TRUE, value = TRUE)[1]
if (is.na(sym_col)) sym_col <- colnames(atlas_raw)[1]

atlas_syms <- unique(toupper(trimws(as.character(atlas_raw[[sym_col]]))))
atlas_syms <- atlas_syms[atlas_syms != "" & !is.na(atlas_syms)]

clock_genes <- clock_genes %>% mutate(gene_upper = toupper(trimws(gene)))
bg_all      <- unique(toupper(trimws(bg_syms_raw)))
clock_in_bg <- intersect(unique(clock_genes$gene_upper), bg_all)
atlas_in_bg <- intersect(atlas_syms, bg_all)

a <- length(intersect(clock_in_bg, atlas_in_bg))
b <- length(setdiff(clock_in_bg, atlas_in_bg))
c <- length(setdiff(atlas_in_bg, clock_in_bg))
d <- length(setdiff(bg_all, union(clock_in_bg, atlas_in_bg)))

cont_mat <- matrix(c(a, b, c, d), nrow = 2, byrow = TRUE,
                   dimnames = list(Clock = c("Yes", "No"), AgingAtlas = c("Yes", "No")))
fisher_res <- fisher.test(cont_mat, alternative = "greater")

overlap_df <- clock_genes %>%
  filter(gene_upper %in% atlas_in_bg) %>%
  arrange(desc(abs(weight)))

write.csv(overlap_df, "results/aging_atlas_overlap_genes.csv", row.names = FALSE)

cat("\n=== 最终验证结果汇总 ===\n")
cat(sprintf("时钟基因总数：%d | Aging Atlas 命中：%d (%.1f%%)\n",
            length(clock_in_bg), a, 100 * a / length(clock_in_bg)))
cat(sprintf("Fisher 精确检验：OR = %.2f | P = %.3e\n", fisher_res$estimate, fisher_res$p.value))
cat("命中的 Aging Atlas 基因：", paste(overlap_df$gene, collapse = ", "), "\n")
if (nrow(ego_df) > 0) {
  cat("\nTop 5 GO-BP 通路：\n")
  print(head(ego_df[, c("Description", "Count", "pvalue", "p.adjust")], 5))
}

p_atlas <- if (nrow(overlap_df) > 0) {
  overlap_df %>%
    slice_head(n = 20) %>%
    mutate(direction = if_else(weight > 0, "Up with Age", "Down with Age"),
           gene = fct_reorder(gene, weight)) %>%
    ggplot(aes(x = weight, y = gene, color = direction)) +
    geom_segment(aes(x = 0, xend = weight, y = gene, yend = gene), linewidth = 0.8) +
    geom_point(size = 3) +
    scale_color_manual(values = c("Up with Age" = "#D7191C", "Down with Age" = "#2C7BB6")) +
    labs(
      title = "Clock Genes Validated in CNCB Aging Atlas",
      subtitle = sprintf("Overlap: %d/%d genes | Fisher OR = %.2f, P = %.2e",
                         a, length(clock_in_bg), fisher_res$estimate, fisher_res$p.value),
      x = "Elastic Net Model Weight", y = NULL
    ) +
    theme_classic(base_size = 11)
} else {
  ggplot() + annotate("text", x = 0.5, y = 0.5, label = "No overlap genes found") + theme_void()
}

# ==========================================
# 3. 拼图导出高清结果
# ==========================================
val_plot <- p_go / p_atlas + plot_annotation(tag_levels = "A")
ggsave("results/GSE113957_Functional_Validation.pdf", val_plot, width = 10, height = 11)
ggsave("results/GSE113957_Functional_Validation.png", val_plot, width = 10, height = 11, dpi = 300)
print(val_plot)
