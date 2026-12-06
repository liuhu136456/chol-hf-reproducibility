# ============================================================
# Step 2: 4-Cohort ssGSEA Dual Scoring + Cross-Cohort Synergy Validation
# Datasets: ICGC(GSE89749), E-MTAB-6389, TCGA-CHOL, GSE107943
# Method: GSVA ssGSEA
# Output: Per-cohort scores + correlation + forest plot
# ============================================================

suppressPackageStartupMessages({
  library(GSVA)
  library(data.table)
})

set.seed(42)

# --- Paths ---
base_dir <- "D:/CHOL_Acidosis_Study"
results_dir <- file.path(base_dir, "results/step2")
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)

# --- Gene sets ---
hypoxia_genes <- toupper(trimws(readLines(file.path(base_dir, "results/hypoxia_genes.txt"))))
hypoxia_genes <- hypoxia_genes[hypoxia_genes != ""]

ferro_genes <- toupper(trimws(readLines(file.path(base_dir, "results/ferroptosis_core_genes_v2.txt"))))
ferro_genes <- ferro_genes[ferro_genes != ""]

cat("Hypoxia genes:", length(hypoxia_genes), "\n")
cat("Ferroptosis genes:", length(ferro_genes), "\n")

# ========== Helper: run ssGSEA for one cohort ==========
run_ssgsea <- function(expr_file, sample_filter_fn, cohort_name) {
  cat("\n==========", cohort_name, "==========\n")
  
  # Load expression
  expr <- fread(expr_file)
  setnames(expr, 1, "Gene")
  expr$Gene <- toupper(expr$Gene)
  
  # Aggregate duplicate genes (mean)
  expr <- expr[, lapply(.SD, mean, na.rm = TRUE), by = Gene]
  
  # Filter to tumor samples
  all_samples <- names(expr)[-1]
  tumor_samples <- sample_filter_fn(all_samples)
  cat("Samples:", length(tumor_samples), "tumor\n")
  
  if (length(tumor_samples) == 0) {
    cat("ERROR: No tumor samples found!\n")
    return(NULL)
  }
  
  # Extract tumor expression matrix
  expr_mat <- as.matrix(expr[, ..tumor_samples])
  rownames(expr_mat) <- expr$Gene
  
  # Filter gene sets to genes present in expression
  hyp_present <- intersect(hypoxia_genes, rownames(expr_mat))
  fer_present <- intersect(ferro_genes, rownames(expr_mat))
  
  cat("Hypoxia genes in expr:", length(hyp_present), "/", length(hypoxia_genes), "\n")
  cat("Ferroptosis genes in expr:", length(fer_present), "/", length(ferro_genes), "\n")
  
  # Build gene sets
  gene_sets <- list(
    Hypoxia = hyp_present,
    Ferroptosis = fer_present
  )
  
  # Run ssGSEA
  par <- ssgseaParam(exprData = expr_mat, geneSets = gene_sets)
  scores <- gsva(par, verbose = FALSE)
  
  cat("ssGSEA scores:", nrow(scores), "sets x", ncol(scores), "samples\n")
  
  # Build output data frame
  scores_df <- data.frame(
    sample = colnames(scores),
    hypoxia_score = scores["Hypoxia", ],
    ferroptosis_score = scores["Ferroptosis", ],
    cohort = cohort_name,
    stringsAsFactors = FALSE
  )
  
  # Correlation
  cor_test <- cor.test(scores_df$hypoxia_score, scores_df$ferroptosis_score, method = "spearman", exact = FALSE)
  
  cat("Spearman rho =", round(cor_test$estimate, 4), 
      ", P =", format(cor_test$p.value, digits = 3), "\n")
  
  # Save per-cohort scores
  fwrite(as.data.table(scores_df), file.path(results_dir, paste0("step2_", cohort_name, "_ssgsea_scores.csv")))
  
  return(list(
    scores = scores_df,
    rho = cor_test$estimate,
    p = cor_test$p.value,
    n = nrow(scores_df),
    hyp_present = length(hyp_present),
    fer_present = length(fer_present)
  ))
}

# ========== Cohort 1: ICGC (GSE89749) ==========
icgc <- run_ssgsea(
  file.path(base_dir, "data/processed/gse89749_gene_expr.csv"),
  function(s) s[grep("^CCA_", s)],  # All ICGC samples are tumor
  "ICGC"
)

# ========== Cohort 2: E-MTAB-6389 ==========
emtab <- run_ssgsea(
  file.path(base_dir, "data/processed/emtab6389_gene_expr.csv"),
  function(s) s[grep("G$", s)],  # Tumor samples end with G
  "EMTAB"
)

# ========== Cohort 3: TCGA-CHOL ==========
tcga <- run_ssgsea(
  file.path(base_dir, "data/processed/tcga_chol_gene_expr.csv"),
  function(s) s[grep("01A", s)],  # Tumor barcodes contain 01A
  "TCGA"
)

# ========== Cohort 4: GSE107943 ==========
gse <- run_ssgsea(
  file.path(base_dir, "data/processed/gse107943_gene_expr.csv"),
  function(s) s[grep("T$", s)],  # Tumor samples end with T
  "GSE107943"
)

# ========== Cross-cohort summary ==========
cat("\n========== CROSS-COHORT SUMMARY ==========\n")

summary_df <- data.frame(
  Cohort = c("ICGC", "EMTAB", "TCGA", "GSE107943"),
  N = c(icgc$n, emtab$n, tcga$n, gse$n),
  Hypoxia_genes = c(icgc$hyp_present, emtab$hyp_present, tcga$hyp_present, gse$hyp_present),
  Ferroptosis_genes = c(icgc$fer_present, emtab$fer_present, tcga$fer_present, gse$fer_present),
  Spearman_rho = c(icgc$rho, emtab$rho, tcga$rho, gse$rho),
  P_value = c(icgc$p, emtab$p, tcga$p, gse$p),
  stringsAsFactors = FALSE
)

# FDR across 4 cohorts
summary_df$FDR_BH <- p.adjust(summary_df$P_value, method = "BH")

# 95% CI approximation for Spearman (Fisher z-transform)
summary_df$z <- 0.5 * log((1 + summary_df$Spearman_rho) / (1 - summary_df$Spearman_rho))
summary_df$se <- 1 / sqrt(summary_df$N - 3)
summary_df$CI_lower <- tanh(summary_df$z - 1.96 * summary_df$se)
summary_df$CI_upper <- tanh(summary_df$z + 1.96 * summary_df$se)

# Pass criteria: rho > 0 and FDR < 0.05
summary_df$Pass <- summary_df$Spearman_rho > 0 & summary_df$FDR_BH < 0.05

fwrite(as.data.table(summary_df), file.path(results_dir, "step2_correlation_summary_all_cohorts.csv"))
cat("\nCross-cohort summary saved.\n")
print(summary_df[, c("Cohort", "N", "Spearman_rho", "P_value", "FDR_BH", "Pass")])

cat("\nPass rate:", sum(summary_df$Pass), "/ 4 cohorts\n")

# ========== Save all scores combined ==========
all_scores <- rbind(icgc$scores, emtab$scores, tcga$scores, gse$scores)
fwrite(as.data.table(all_scores), file.path(results_dir, "step2_all_cohorts_ssgsea_scores.csv"))
cat("All scores saved.\n")

cat("\n========== Step 2 Complete ==========\n")
