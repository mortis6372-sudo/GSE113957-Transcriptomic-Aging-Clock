library(clusterProfiler)
library(org.Hs.eg.db)
library(tidyverse)
library(patchwork)

setwd("D:/GSE113957_Aging_Clock")

# 确认所需对象已在内存中
if (!exists("X_healthy") || !exists("y_healthy")) {
  stop("内存中缺少 X_healthy 或 y_healthy，请先运行 02_clean_and_clock.R 前两步。")
}
if (!exists("p_atlas")) {
  stop("内存中缺少 p_atlas，请先运行 03_enrichment_and_validation.R。")
}

# ==========================================
# 1. 计算全部 12,478 个基因与年龄的 Spearman 相关性
# ==========================================
cor_vec <- apply(X_healthy, 2, function(g) cor(g, y_healthy, method = "spearman"))
cor_df <- tibble(SYMBOL = names(cor_vec), rho = as.numeric(cor_vec)) %>%
  filter(!is.na(rho))

# 映射为 Entrez ID（若有重复映射，保留相关性绝对值最大的一条）
id_map <- bitr(cor_df$SYMBOL, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)

ranked_df <- cor_df %>%
  inner_join(id_map, by = "SYMBOL") %>%
  group_by(ENTREZID) %>%
  slice_max(order_by = abs(rho), n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  arrange(desc(rho))

gene_list <- ranked_df$rho
names(gene_list) <- ranked_df$ENTREZID
cat(sprintf("成功构建 GSEA 排序基因列表，共 %d 个基因\n", length(gene_list)))

# ==========================================
# 2. 运行全转录组 GO-BP GSEA 富集分析
# ==========================================
set.seed(2026)
gsea_bp <- gseGO(
  geneList      = gene_list,
  OrgDb         = org.Hs.eg.db,
  ont           = "BP",
  minGSSize     = 15,
  maxGSSize     = 500,
  pvalueCutoff  = 0.05,
  pAdjustMethod = "BH",
  verbose       = FALSE
)

gsea_df <- as.data.frame(gsea_bp) %>%
  arrange(p.adjust, desc(abs(NES)))

write.csv(gsea_df, "results/whole_transcriptome_GSEA_GO_BP.csv", row.names = FALSE)
cat(sprintf("显著富集的 GSEA GO-BP 通路总数（BH校正 p.adjust < 0.05）：%d\n", nrow(gsea_df)))

# 打印最显著的上下调各 5 条通路供核对
cat("\n=== Top 5 随年龄上调通路 (NES > 0) ===\n")
print(gsea_df %>% filter(NES > 0) %>% select(Description, NES, p.adjust) %>% head(5))
cat("\n=== Top 5 随年龄下调通路 (NES < 0) ===\n")
print(gsea_df %>% filter(NES < 0) %>% select(Description, NES, p.adjust) %>% head(5))

# ==========================================
# 3. 绘制图 A（Top 上下调通路 NES 双向柱状图）并重新拼图
# ==========================================
top_up   <- gsea_df %>% filter(NES > 0) %>% slice_head(n = 8)
top_down <- gsea_df %>% filter(NES < 0) %>% slice_head(n = 8)
plot_gsea_df <- bind_rows(top_up, top_down) %>%
  mutate(
    direction   = if_else(NES > 0, "Activated with Age", "Suppressed with Age"),
    Description = str_wrap(Description, width = 48),
    Description = fct_reorder(Description, NES)
  )

p_gsea <- ggplot(plot_gsea_df, aes(x = NES, y = Description, fill = direction)) +
  geom_col(width = 0.72, alpha = 0.9) +
  geom_vline(xintercept = 0, color = "grey30", linewidth = 0.6) +
  scale_fill_manual(values = c("Activated with Age" = "#D7191C",
                               "Suppressed with Age" = "#2C7BB6")) +
  labs(
    title    = "Whole-Transcriptome GSEA of Age-Correlated Genes (GO-BP)",
    subtitle = "Top enriched pathways ranked by Spearman correlation with chronological age (BH q < 0.05)",
    x        = "Normalized Enrichment Score (NES)",
    y        = NULL,
    fill     = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "top",
    axis.text.y     = element_text(size = 9.5)
  )

# 按 1.6 : 1 高度比例拼接新图 A（GSEA）与图 B（Aging Atlas 5 个核心基因）
final_val_plot <- (p_gsea / p_atlas) +
  plot_layout(heights = c(1.6, 1)) +
  plot_annotation(tag_levels = "A")

ggsave("results/GSE113957_GSEA_and_AgingAtlas.pdf", final_val_plot, width = 10.5, height = 10)
ggsave("results/GSE113957_GSEA_and_AgingAtlas.png", final_val_plot, width = 10.5, height = 10, dpi = 300)
print(final_val_plot)