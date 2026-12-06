# ============================================================================
# Step 6: pickSoftThreshold recompute (signed network, 25% variance genes)
# Purpose: obtain the true scale-free topology R^2 at power=6
# Output:  D:/CHOL_Acidosis_Study/results/step6/step6_softthreshold_fit_25pct.csv
# ============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(WGCNA)
})
options(stringsAsFactors = FALSE)
enableWGCNAThreads()
set.seed(42)

cat("==== pickSoftThreshold recompute (signed, 25% variance) ====\n")

# 1. Read expression data (identical to step6_1_wgcna_25pct.R)
expr_icgc <- fread("D:/CHOL_Acidosis_Study/data/processed/gse89749_gene_expr.csv")
expr_mat  <- as.matrix(expr_icgc[, -1, with = FALSE])
rownames(expr_mat) <- expr_icgc$gene

# 2. Match samples with step3 HF scores
hf_icgc <- fread("D:/CHOL_Acidosis_Study/results/step3/step3_HF_score_ICGC.csv")
common_samples <- intersect(colnames(expr_mat), hf_icgc$sample_id)
cat("Common samples:", length(common_samples), "\n")
expr_mat <- expr_mat[, common_samples, drop = FALSE]

# 3. Gene filtering: top 25% variance + above-median mean expression
#    (identical to step6_1_wgcna_25pct.R lines 37-41)
var_genes  <- apply(expr_mat, 1, var,  na.rm = TRUE)
mean_genes <- rowMeans(expr_mat,      na.rm = TRUE)
keep <- (mean_genes > median(mean_genes, na.rm = TRUE)) &
        (var_genes  > quantile(var_genes, 0.75, na.rm = TRUE))
expr_wgcna <- expr_mat[keep, ]
cat("Retained genes:", nrow(expr_wgcna), "/", nrow(expr_mat), "\n")

# WGCNA expects samples in rows, genes in columns
datExpr <- t(expr_wgcna)
cat("datExpr:", nrow(datExpr), "samples x", ncol(datExpr), "genes\n")

# 4. pickSoftThreshold — signed network
#    (step6_1 uses ((1+cor)/2)^power which is the "signed" adjacency formula)
cat("\nRunning pickSoftThreshold (networkType = 'signed')...\n")
powers <- c(1:20)
sft <- pickSoftThreshold(datExpr,
                         powerVector  = powers,
                         networkType  = "signed",
                         verbose      = 0,
                         blockSize    = 5000)

# 5. Extract R^2 and slope for every power
#    In WGCNA, sft$fitIndices$SFT.R.sq is already -sign(slope)*R^2
fit <- sft$fitIndices
r2_vals   <- -sign(fit[, 3]) * fit[, 2]    # scale-free topology R^2
slope_vals <- fit[, 3]
mean_k    <- fit[, 5]                       # mean connectivity

result_dt <- data.table(
  Power     = powers,
  R_squared = round(as.numeric(r2_vals),   6),
  Slope     = round(as.numeric(slope_vals), 6),
  Mean_k    = round(as.numeric(mean_k),     6),
  Meets_R2_0.8  = r2_vals >= 0.80,
  Meets_R2_0.85 = r2_vals >= 0.85,
  Meets_R2_0.90 = r2_vals >= 0.90
)

cat("\n--- Scale-free topology fit (signed) ---\n")
print(result_dt)

# 6. Report power = 6 specifically
r2_at_6 <- result_dt[Power == 6, R_squared]
cat("\n=== RESULT: power=6, R^2 =", r2_at_6, "===\n")

# 7. Save CSV
out_path <- "D:/CHOL_Acidosis_Study/results/step6/step6_softthreshold_fit_25pct.csv"
fwrite(result_dt, out_path)
cat("Saved to:", out_path, "\n")

# 8. Also save a soft-threshold plot (real data, not hand-drawn)
pdf(sub("\\.csv$", ".pdf", out_path), width = 10, height = 5)
par(mfrow = c(1, 2))
# Scale independence
plot(powers, r2_vals, xlab = "Soft Threshold (power)",
     ylab = "Scale Free Topology Model Fit, signed R^2",
     main = "Scale Independence", type = "n")
text(powers, r2_vals, labels = powers, cex = 0.8, col = "red")
abline(h = 0.80, col = "red",  lty = 2)
abline(h = 0.85, col = "blue", lty = 2)
abline(v = 6,     col = "darkgreen", lty = 2)
# Mean connectivity
plot(powers, mean_k, xlab = "Soft Threshold (power)",
     ylab = "Mean Connectivity", main = "Mean Connectivity", type = "n")
text(powers, mean_k, labels = powers, cex = 0.8, col = "red")
abline(v = 6, col = "darkgreen", lty = 2)
dev.off()

png(sub("\\.csv$", ".png", out_path), width = 4000, height = 2000, res = 400)
par(mfrow = c(1, 2))
plot(powers, r2_vals, xlab = "Soft Threshold (power)",
     ylab = "Scale Free Topology Model Fit, signed R^2",
     main = "Scale Independence", type = "n")
text(powers, r2_vals, labels = powers, cex = 0.8, col = "red")
abline(h = 0.80, col = "red",  lty = 2)
abline(h = 0.85, col = "blue", lty = 2)
abline(v = 6,     col = "darkgreen", lty = 2)
plot(powers, mean_k, xlab = "Soft Threshold (power)",
     ylab = "Mean Connectivity", main = "Mean Connectivity", type = "n")
text(powers, mean_k, labels = powers, cex = 0.8, col = "red")
abline(v = 6, col = "darkgreen", lty = 2)
dev.off()

cat("\n==== Done ====\n")
