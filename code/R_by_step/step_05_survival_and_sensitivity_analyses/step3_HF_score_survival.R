# ============================================================
# Step 3: HF Score (Hypoxia-Ferroptosis Combined Score) + Survival Analysis
# ICGC cohort only (118 samples)
# Method: z_HS + z_FS within-cohort standardization
# Output: CSV + KM plot + Cox regression table
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(survival)
  library(survminer)
})

set.seed(42)

base_dir <- "D:/CHOL_Acidosis_Study"
results_dir <- file.path(base_dir, "results/step3")
fig_dir <- file.path(results_dir, "figures")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

cat("========== Step 3: HF Score & Survival Analysis ==========\n\n")

# ========== 1. Load ICGC scores ==========
scores <- fread(file.path(base_dir, "results/step2/step2_icgc_ssgsea_scores.csv"))
setnames(scores, "sample", "sample_id")
cat("ICGC samples:", nrow(scores), "\n")

# ========== 2. Calculate HF score ==========
# z-score within cohort (only ICGC here)
scores[, z_HS := scale(hypoxia_score)[,1]]
scores[, z_FS := scale(ferroptosis_score)[,1]]
scores[, HF := z_HS + z_FS]

cat("HF score range:", round(min(scores$HF), 3), "to", round(max(scores$HF), 3), "\n")
cat("HF mean:", round(mean(scores$HF), 3), "| SD:", round(sd(scores$HF), 3), "\n")

# ========== 3. Tertile grouping ==========
tertile_breaks <- quantile(scores$HF, probs = c(1/3, 2/3), na.rm = TRUE)
cat("Tertile cutoffs:", round(tertile_breaks[1], 3), "/", round(tertile_breaks[2], 3), "\n")

scores[, HF_group := fcase(
  HF <= tertile_breaks[1], "HF-low",
  HF > tertile_breaks[1] & HF <= tertile_breaks[2], "HF-mid",
  HF > tertile_breaks[2], "HF-high"
)]

cat("Group sizes:\n")
print(table(scores$HF_group))

# ========== 4. Load clinical data ==========
clinical <- fread(file.path(base_dir, "data/GSE89749_matched_clinical.csv"))

# Clean column names
colnames(clinical) <- gsub(" ", "_", colnames(clinical))
colnames(clinical) <- gsub("\\(|\\)", "", colnames(clinical))
colnames(clinical) <- gsub("/", "_", colnames(clinical))

# Rename key columns for clarity
setnames(clinical, "Sample_ID", "sample_id")
setnames(clinical, "Vital_state_1=Dead", "status")
setnames(clinical, "Overall_survival_days", "OS_days")
setnames(clinical, "Age_at_surgery", "age")
setnames(clinical, "Sex", "sex")
setnames(clinical, "Anatomical_subtype", "anatomy")
setnames(clinical, "Stage", "stage")

cat("Clinical data loaded:", nrow(clinical), "samples\n")

# ========== 5. Merge scores + clinical ==========
merged <- merge(scores, clinical, by = "sample_id", all.x = TRUE)

# Create survival object - handle non-numeric values
merged[, OS_months := as.numeric(OS_days) / 30.44]  # Convert to months
merged[, OS_event := as.integer(as.numeric(status))]

# Check for missing survival data
missing_surv <- sum(is.na(merged$OS_months) | is.na(merged$OS_event))
cat("Missing survival data after conversion:", missing_surv, "\n")

# ========== 6. Save HF score + clinical + survival CSV ==========
out_cols <- c("sample_id", "hypoxia_score", "ferroptosis_score", 
              "z_HS", "z_FS", "HF", "HF_group",
              "sex", "age", "anatomy", "stage", 
              "OS_days", "OS_months", "OS_event")
out_df <- merged[, ..out_cols]
fwrite(out_df, file.path(results_dir, "step3_HF_score_ICGC.csv"))
cat("Saved: step3_HF_score_ICGC.csv\n")

# ========== 7. KM Survival Analysis (tertiles) ==========
cat("\n========== KM Survival Analysis ==========\n")

# All three groups
surv_obj <- Surv(time = merged$OS_months, event = merged$OS_event)
fit3 <- survfit(surv_obj ~ HF_group, data = merged)
logrank3 <- survdiff(surv_obj ~ HF_group, data = merged)
cat("3-group log-rank P:", format(logrank3$pvalue, digits = 3), "\n")

# HF-high vs HF-low (primary comparison)
merged_2g <- merged[HF_group %in% c("HF-low", "HF-high")]
surv_obj_2g <- Surv(time = merged_2g$OS_months, event = merged_2g$OS_event)
fit2 <- survfit(surv_obj_2g ~ HF_group, data = merged_2g)
logrank2 <- survdiff(surv_obj_2g ~ HF_group, data = merged_2g)
cat("HF-high vs HF-low log-rank P:", format(logrank2$pvalue, digits = 3), "\n")

# 3-group KM plot
p_km3 <- ggsurvplot(
  fit3,
  data = merged,
  pval = TRUE,
  pval.method = TRUE,
  conf.int = TRUE,
  risk.table = TRUE,
  risk.table.col = "strata",
  linetype = 1,
  surv.median.line = "hv",
  ggtheme = theme_bw(base_size = 12),
  palette = c("#3498DB", "#F39C12", "#E74C3C"),
  legend.title = "HF Group",
  legend.labs = c("HF-high", "HF-low", "HF-mid"),
  xlab = "Time (months)",
  ylab = "Overall Survival Probability",
  title = "ICGC Cohort: Overall Survival by HF Score Tertiles"
)

ggsave(file.path(fig_dir, "step3_KM_tertiles.png"), 
       p_km3$plot + theme(legend.position = "bottom"),
       width = 8, height = 6, dpi = 300)
ggsave(file.path(fig_dir, "step3_KM_tertiles.pdf"), 
       p_km3$plot + theme(legend.position = "bottom"),
       width = 8, height = 6)
cat("Saved: step3_KM_tertiles.png/pdf\n")

# 2-group KM plot (HF-high vs HF-low)
p_km2 <- ggsurvplot(
  fit2,
  data = merged_2g,
  pval = TRUE,
  pval.method = TRUE,
  conf.int = TRUE,
  risk.table = TRUE,
  risk.table.col = "strata",
  linetype = 1,
  surv.median.line = "hv",
  ggtheme = theme_bw(base_size = 12),
  palette = c("#E74C3C", "#3498DB"),
  legend.title = "HF Group",
  legend.labs = c("HF-high", "HF-low"),
  xlab = "Time (months)",
  ylab = "Overall Survival Probability",
  title = "ICGC Cohort: HF-high vs HF-low"
)

ggsave(file.path(fig_dir, "step3_KM_HFhigh_vs_HFlow.png"), 
       p_km2$plot + theme(legend.position = "bottom"),
       width = 8, height = 6, dpi = 300)
ggsave(file.path(fig_dir, "step3_KM_HFhigh_vs_HFlow.pdf"), 
       p_km2$plot + theme(legend.position = "bottom"),
       width = 8, height = 6)
cat("Saved: step3_KM_HFhigh_vs_HFlow.png/pdf\n")

# ========== 8. HF Distribution Histogram ==========
p_hist <- ggplot(merged, aes(x = HF, fill = HF_group)) +
  geom_histogram(bins = 30, alpha = 0.7, color = "white") +
  geom_vline(xintercept = tertile_breaks, linetype = "dashed", color = "red") +
  scale_fill_manual(values = c("HF-low" = "#3498DB", "HF-mid" = "#F39C12", "HF-high" = "#E74C3C")) +
  labs(title = "HF Score Distribution (ICGC Cohort)",
       subtitle = sprintf("Red dashed lines = tertile cutoffs (%.2f, %.2f)", 
                         tertile_breaks[1], tertile_breaks[2]),
       x = "HF Score (z_HS + z_FS)",
       y = "Count",
       fill = "Group") +
  theme_bw(base_size = 12)

ggsave(file.path(fig_dir, "step3_HF_distribution.png"), p_hist, width = 8, height = 5, dpi = 300)
ggsave(file.path(fig_dir, "step3_HF_distribution.pdf"), p_hist, width = 8, height = 5)
cat("Saved: step3_HF_distribution.png/pdf\n")

# ========== 9. Cox Regression ==========
cat("\n========== Cox Regression ==========\n")

# Prepare data for Cox (complete cases only)
cox_data <- merged[!is.na(OS_months) & !is.na(OS_event) & !is.na(HF) & 
                   !is.na(sex) & !is.na(age) & !is.na(anatomy), ]
cat("Complete cases for Cox:", nrow(cox_data), "\n")

# Convert to factors
cox_data[, HF_group_f := factor(HF_group, levels = c("HF-low", "HF-mid", "HF-high"))]
cox_data[, sex_f := factor(sex)]
cox_data[, anatomy_f := factor(anatomy)]

# --- 9a. Continuous Cox: HF per 1 SD ---
cox_continuous <- coxph(Surv(OS_months, OS_event) ~ HF, data = cox_data)
cox_cont_summary <- summary(cox_continuous)

cat("\n--- Continuous Cox (HF per 1 SD) ---\n")
cat(sprintf("HR = %.3f (95%% CI: %.3f–%.3f), P = %.4f\n",
            cox_cont_summary$conf.int[1, 1],
            cox_cont_summary$conf.int[1, 3],
            cox_cont_summary$conf.int[1, 4],
            cox_cont_summary$coefficients[1, 5]))

# --- 9b. Univariate Cox (HF groups) ---
cox_uni <- coxph(Surv(OS_months, OS_event) ~ HF_group_f, data = cox_data)
cox_uni_summary <- summary(cox_uni)

cat("\n--- Univariate Cox (HF groups, ref=HF-low) ---\n")
for (i in 1:nrow(cox_uni_summary$conf.int)) {
  cat(sprintf("%s: HR = %.3f (95%% CI: %.3f–%.3f), P = %.4f\n",
              rownames(cox_uni_summary$conf.int)[i],
              cox_uni_summary$conf.int[i, 1],
              cox_uni_summary$conf.int[i, 3],
              cox_uni_summary$conf.int[i, 4],
              cox_uni_summary$coefficients[i, 5]))
}

# --- 9c. Multivariate Cox (adjust Sex + Age + Anatomy) ---
cox_multi <- coxph(Surv(OS_months, OS_event) ~ HF_group_f + sex_f + age + anatomy_f, data = cox_data)
cox_multi_summary <- summary(cox_multi)

cat("\n--- Multivariate Cox (adjust Sex + Age + Anatomy, ref=HF-low) ---\n")
for (i in 1:2) {  # Only HF groups
  cat(sprintf("%s: HR = %.3f (95%% CI: %.3f–%.3f), P = %.4f\n",
              rownames(cox_multi_summary$conf.int)[i],
              cox_multi_summary$conf.int[i, 1],
              cox_multi_summary$conf.int[i, 3],
              cox_multi_summary$conf.int[i, 4],
              cox_multi_summary$coefficients[i, 5]))
}

# ========== 10. Save Cox Results Table ==========
cox_results <- data.frame(
  Model = c("Continuous (per 1 SD)", "Univariate HF-mid", "Univariate HF-high",
            "Multivariate HF-mid", "Multivariate HF-high"),
  HR = c(cox_cont_summary$conf.int[1, 1],
         cox_uni_summary$conf.int[1, 1], cox_uni_summary$conf.int[2, 1],
         cox_multi_summary$conf.int[1, 1], cox_multi_summary$conf.int[2, 1]),
  CI_lower = c(cox_cont_summary$conf.int[1, 3],
               cox_uni_summary$conf.int[1, 3], cox_uni_summary$conf.int[2, 3],
               cox_multi_summary$conf.int[1, 3], cox_multi_summary$conf.int[2, 3]),
  CI_upper = c(cox_cont_summary$conf.int[1, 4],
               cox_uni_summary$conf.int[1, 4], cox_uni_summary$conf.int[2, 4],
               cox_multi_summary$conf.int[1, 4], cox_multi_summary$conf.int[2, 4]),
  P_value = c(cox_cont_summary$coefficients[1, 5],
              cox_uni_summary$coefficients[1, 5], cox_uni_summary$coefficients[2, 5],
              cox_multi_summary$coefficients[1, 5], cox_multi_summary$coefficients[2, 5]),
  stringsAsFactors = FALSE
)

fwrite(as.data.table(cox_results), file.path(results_dir, "step3_Cox_regression_results.csv"))
cat("\nSaved: step3_Cox_regression_results.csv\n")

# Print summary table
cat("\n========================================\n")
cat("Cox Regression Summary\n")
cat("========================================\n")
print(cox_results, row.names = FALSE)

cat("\n========================================\n")
cat("Step 3 Complete!\n")
cat("========================================\n")
cat("Outputs:\n")
cat("  - step3_HF_score_ICGC.csv\n")
cat("  - step3_Cox_regression_results.csv\n")
cat("  - KM plots: step3_KM_tertiles.*, step3_KM_HFhigh_vs_HFlow.*\n")
cat("  - HF distribution: step3_HF_distribution.*\n")
cat("  - Figures directory:", fig_dir, "\n")
