library(data.table)
library(tidyverse)
library(glmnet)
library(ggpubr)
library(patchwork)

setwd("D:/GSE113957_Aging_Clock")

# ==========================================
# 1. 清洗表达矩阵（第 8 列基因名，第 9-151 列样本）
# ==========================================
sample_cols <- colnames(fpkm_raw)[9:ncol(fpkm_raw)]

expr_df <- fpkm_raw %>%
  as_tibble() %>%
  mutate(Gene = sub("\\|.*", "", `Annotation/Divergence`)) %>%
  filter(!is.na(Gene), Gene != "") %>%
  select(Gene, all_of(sample_cols))

# 同基因多转录本按基因求和
expr_mat <- expr_df %>%
  group_by(Gene) %>%
  summarise(across(everything(), sum), .groups = "drop") %>%
  column_to_rownames("Gene") %>%
  as.matrix()

# ==========================================
# 2. 对齐样本元数据（忽略 yr/YR 大小写，合并表型文本识别 HGPS）
# ==========================================
pheno_clean <- pheno_raw %>%
  mutate(
    title_lower = tolower(trimws(title)),
    all_info = apply(select(., matches("title|characteristics|source_name")), 1,
                     paste, collapse = " ")
  )

meta <- tibble(sample_id = colnames(expr_mat)) %>%
  mutate(title_lower = tolower(trimws(sample_id))) %>%
  left_join(pheno_clean %>% select(title_lower, geo_accession, all_info),
            by = "title_lower") %>%
  mutate(
    # 忽略大小写提取数字年龄（兼容 19yr / 30YR）
    age = as.numeric(str_extract(sample_id, regex("(?<=_)\\d+(?=yr|y)", ignore_case = TRUE))),
    # 若样本名未匹配到年龄，则从元数据文本兜底提取
    age = if_else(is.na(age),
                  as.numeric(str_extract(all_info, regex("(?<=age:\\s{0,3})\\d+", ignore_case = TRUE))),
                  age),
    group = if_else(str_detect(paste(sample_id, all_info),
                               regex("HGPS|progeria", ignore_case = TRUE)),
                    "HGPS", "Healthy")
  )

cat("=== 样本分组与年龄核对（正常应为 Healthy=133, HGPS=10）===\n")
print(table(meta$group, useNA = "ifany"))
print(meta %>% group_by(group) %>% summarise(n = n(), min_age = min(age, na.rm = TRUE), max_age = max(age, na.rm = TRUE)))

# 过滤掉缺失年龄的异常样本并对齐矩阵
meta <- meta %>% filter(!is.na(age))
expr_mat <- expr_mat[, meta$sample_id]

# 过滤低表达基因（至少 20% 样本 FPKM > 1）并做 log2 转换
keep_genes <- rowMeans(expr_mat > 1) >= 0.20
expr_log <- log2(expr_mat[keep_genes, ] + 1)
cat(sprintf("过滤后保留高表达基因数：%d\n", nrow(expr_log)))

# 拆分健康人训练集与 HGPS 验证集
healthy_idx <- which(meta$group == "Healthy")
hgps_idx    <- which(meta$group == "HGPS")

X_healthy <- t(expr_log[, healthy_idx])
y_healthy <- meta$age[healthy_idx]
X_hgps    <- t(expr_log[, hgps_idx])
y_hgps    <- meta$age[hgps_idx]

# ==========================================
# 3. 留一交叉验证（LOOCV）训练弹性网络衰老时钟
# ==========================================
set.seed(2026)
n_healthy <- nrow(X_healthy)
loo_pred  <- numeric(n_healthy)
alpha_val <- 0.5

cat("开始运行 133 折 LOOCV，请稍候...\n")
for (i in seq_len(n_healthy)) {
  X_tr <- X_healthy[-i, , drop = FALSE]
  y_tr <- y_healthy[-i]
  X_te <- X_healthy[i, , drop = FALSE]
  
  # 严格在训练集内标准化，防止数据泄露
  tr_mean <- colMeans(X_tr)
  tr_sd   <- apply(X_tr, 2, sd)
  valid_g <- tr_sd > 0
  
  X_tr_sc <- scale(X_tr[, valid_g], center = tr_mean[valid_g], scale = tr_sd[valid_g])
  X_te_sc <- scale(X_te[, valid_g, drop = FALSE], center = tr_mean[valid_g], scale = tr_sd[valid_g])
  
  cv_fit <- cv.glmnet(X_tr_sc, y_tr, alpha = alpha_val, nfolds = 5)
  loo_pred[i] <- as.numeric(predict(cv_fit, newx = X_te_sc, s = "lambda.min"))
  
  if (i %% 20 == 0 || i == n_healthy) {
    cat(sprintf("已完成 %d / %d\n", i, n_healthy))
  }
}

mae   <- mean(abs(loo_pred - y_healthy))
medae <- median(abs(loo_pred - y_healthy))
r_val <- cor(loo_pred, y_healthy, method = "pearson")
r2    <- 1 - sum((y_healthy - loo_pred)^2) / sum((y_healthy - mean(y_healthy))^2)

cat(sprintf("\n=== 健康人 LOOCV 性能 ===\nMAE: %.2f 岁 | MedAE: %.2f 岁 | Pearson r: %.3f | R2: %.3f\n",
            mae, medae, r_val, r2))

# ==========================================
# 4. 全量拟合模型并预测 HGPS 早衰症样本
# ==========================================
all_mean  <- colMeans(X_healthy)
all_sd    <- apply(X_healthy, 2, sd)
valid_all <- all_sd > 0

X_healthy_sc <- scale(X_healthy[, valid_all], center = all_mean[valid_all], scale = all_sd[valid_all])
X_hgps_sc    <- scale(X_hgps[, valid_all],    center = all_mean[valid_all], scale = all_sd[valid_all])

set.seed(2026)
final_cv  <- cv.glmnet(X_healthy_sc, y_healthy, alpha = alpha_val, nfolds = 10)
hgps_pred <- as.numeric(predict(final_cv, newx = X_hgps_sc, s = "lambda.min"))

res_df <- bind_rows(
  tibble(sample_id = rownames(X_healthy), group = "Healthy",
         true_age = y_healthy, pred_age = loo_pred),
  tibble(sample_id = rownames(X_hgps), group = "HGPS",
         true_age = y_hgps, pred_age = hgps_pred)
) %>%
  mutate(age_accel = pred_age - true_age)

write.csv(res_df, "results/aging_clock_predictions.csv", row.names = FALSE)

# 提取核心时钟基因权重
coef_mat <- coef(final_cv, s = "lambda.min")
clock_genes <- tibble(
  gene = rownames(coef_mat)[-1],
  weight = as.numeric(coef_mat)[-1]
) %>%
  filter(weight != 0) %>%
  arrange(desc(abs(weight)))

write.csv(clock_genes, "results/clock_genes_weights.csv", row.names = FALSE)
cat(sprintf("筛选出非零权重时钟基因数：%d\n", nrow(clock_genes)))

# ==========================================
# 5. 自动绘制并导出高清组合图
# ==========================================
matched_df <- res_df %>%
  filter(group == "HGPS" | (group == "Healthy" & true_age <= 10))

p1 <- ggplot(res_df, aes(x = true_age, y = pred_age, color = group)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
  geom_point(size = 2.5, alpha = 0.85) +
  geom_smooth(data = filter(res_df, group == "Healthy"),
              method = "lm", se = TRUE, color = "#2C7BB6", fill = "#ABD9E9") +
  scale_color_manual(values = c("Healthy" = "#2C7BB6", "HGPS" = "#D7191C")) +
  annotate("text", x = 5, y = 85, hjust = 0, size = 3.8,
           label = sprintf("Healthy LOOCV\nMAE = %.2f yrs\nMedAE = %.2f yrs\nr = %.3f", mae, medae, r_val)) +
  labs(title = "Transcriptomic Aging Clock (GSE113957)",
       x = "Chronological Age (years)", y = "Predicted Biological Age (years)") +
  theme_classic(base_size = 12)

p2 <- ggplot(matched_df, aes(x = group, y = age_accel, fill = group)) +
  geom_boxplot(width = 0.5, outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.12, size = 2.2) +
  stat_compare_means(method = "wilcox.test", label.x = 1.25) +
  scale_fill_manual(values = c("Healthy" = "#ABD9E9", "HGPS" = "#FDAE61")) +
  labs(title = "Age Acceleration: HGPS vs Matched Controls (<=10y)",
       x = NULL, y = "Age Acceleration (Predicted - True Age)") +
  theme_classic(base_size = 12) +
  theme(legend.position = "none")

p3 <- clock_genes %>%
  slice_head(n = 20) %>%
  mutate(direction = if_else(weight > 0, "Up with Age", "Down with Age"),
         gene = fct_reorder(gene, weight)) %>%
  ggplot(aes(x = weight, y = gene, color = direction)) +
  geom_segment(aes(x = 0, xend = weight, y = gene, yend = gene), linewidth = 0.8) +
  geom_point(size = 3) +
  scale_color_manual(values = c("Up with Age" = "#D7191C", "Down with Age" = "#2C7BB6")) +
  labs(title = "Top 20 Clock Genes by Elastic Net Weight",
       x = "Model Coefficient", y = NULL) +
  theme_classic(base_size = 11)

combined_plot <- (p1 | p2) / p3 + plot_annotation(tag_levels = "A")
ggsave("results/GSE113957_Aging_Clock_Summary.pdf", combined_plot, width = 12, height = 10)
ggsave("results/GSE113957_Aging_Clock_Summary.png", combined_plot, width = 12, height = 10, dpi = 300)
print(combined_plot)