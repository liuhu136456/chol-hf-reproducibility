# Step 1b v6: Full 333-gene DEA + Volcano Plots
# All hypoxia (200) + ferroptosis (143) core genes

library(data.table)
library(ggplot2)

# Define gene sets
hypoxia <- toupper(trimws(readLines("D:/CHOL_Acidosis_Study/results/hypoxia_genes.txt")))
ferro <- toupper(trimws(readLines("D:/CHOL_Acidosis_Study/results/ferroptosis_core_genes.txt")))
core_genes <- unique(c(hypoxia[hypoxia != ""], ferro[ferro != ""]))
cat("Total core genes:", length(core_genes), "\n")

outdir <- "D:/CHOL_Acidosis_Study/results/step1b"

# Helper function for paired analysis
run_paired_333 <- function(expr_dt, tumor_cols, normal_cols, patient_map, cohort_name) {
  cat("\n===", cohort_name, "===\n")
  
  expr_target <- expr_dt[Gene %in% core_genes]
  cat("Genes found:", nrow(expr_target), "/", length(core_genes), "\n")
  
  results <- data.frame(
    Gene = expr_target$Gene,
    mean_diff = NA,
    median_diff = NA,
    P_value = NA,
    FDR = NA,
    n_pairs = NA,
    stringsAsFactors = FALSE
  )
  
  for (i in 1:nrow(expr_target)) {
    diffs <- c()
    for (p in names(patient_map)) {
      t_col <- patient_map[[p]]["tumor"]
      n_col <- patient_map[[p]]["normal"]
      if (t_col %in% names(expr_target) && n_col %in% names(expr_target)) {
        t_val <- as.numeric(expr_target[[t_col]][i])
        n_val <- as.numeric(expr_target[[n_col]][i])
        if (!is.na(t_val) && !is.na(n_val)) {
          diffs <- c(diffs, t_val - n_val)
        }
      }
    }
    if (length(diffs) >= 3) {
      test <- wilcox.test(diffs, mu = 0, alternative = "two.sided")
      results$mean_diff[i] <- mean(diffs)
      results$median_diff[i] <- median(diffs)
      results$P_value[i] <- test$p.value
      results$n_pairs[i] <- length(diffs)
    }
  }
  
  results$FDR <- p.adjust(results$P_value, method = "BH")
  results <- results[order(results$P_value), ]
  
  fwrite(as.data.table(results), file.path(outdir, paste0("step1b_", cohort_name, "_333genes.csv")))
  cat("Sig (FDR<0.05):", sum(results$FDR < 0.05, na.rm = TRUE), "/", nrow(results), "\n")
  cat("Sig (P<0.05):", sum(results$P_value < 0.05, na.rm = TRUE), "/", nrow(results), "\n")
  
  return(results)
}

# Helper function for independent analysis
run_independent_333 <- function(expr_dt, tumor_cols, normal_cols, cohort_name) {
  cat("\n===", cohort_name, "===\n")
  
  expr_target <- expr_dt[Gene %in% core_genes]
  cat("Genes found:", nrow(expr_target), "/", length(core_genes), "\n")
  
  results <- data.frame(
    Gene = expr_target$Gene,
    mean_log2FC = NA,
    median_log2FC = NA,
    P_value = NA,
    FDR = NA,
    stringsAsFactors = FALSE
  )
  
  for (i in 1:nrow(expr_target)) {
    tumor_vals <- as.numeric(unlist(expr_target[i, ..tumor_cols]))
    normal_vals <- as.numeric(unlist(expr_target[i, ..normal_cols]))
    tumor_vals <- tumor_vals[!is.na(tumor_vals)]
    normal_vals <- normal_vals[!is.na(normal_vals)]
    
    if (length(tumor_vals) >= 3 && length(normal_vals) >= 3) {
      test <- wilcox.test(tumor_vals, normal_vals, alternative = "two.sided")
      results$mean_log2FC[i] <- mean(tumor_vals) - mean(normal_vals)
      results$median_log2FC[i] <- median(tumor_vals) - median(normal_vals)
      results$P_value[i] <- test$p.value
    }
  }
  
  results$FDR <- p.adjust(results$P_value, method = "BH")
  results <- results[order(results$P_value), ]
  
  fwrite(as.data.table(results), file.path(outdir, paste0("step1b_", cohort_name, "_333genes.csv")))
  cat("Sig (FDR<0.05):", sum(results$FDR < 0.05, na.rm = TRUE), "/", nrow(results), "\n")
  cat("Sig (P<0.05):", sum(results$P_value < 0.05, na.rm = TRUE), "/", nrow(results), "\n")
  
  return(results)
}

# ========== E-MTAB-6389 ==========
cat("Loading EMTAB...\n")
emtab <- fread("D:/CHOL_Acidosis_Study/data/processed/emtab6389_gene_expr.csv")
setnames(emtab, 1, "Gene")
samples <- names(emtab)[-1]
tumor_s <- samples[grep("G$", samples)]
adj_s <- samples[grep("NT$", samples)]

patients <- gsub("G$|NT$", "", tumor_s)
patient_map <- list()
for (p in patients) {
  t_col <- paste0(p, "G")
  n_col <- paste0(p, "NT")
  if (t_col %in% tumor_s && n_col %in% adj_s) {
    patient_map[[p]] <- c(tumor = t_col, normal = n_col)
  }
}

emtab_res <- run_paired_333(emtab, tumor_s, adj_s, patient_map, "EMTAB_333")

# ========== GSE107943 ==========
cat("\nLoading GSE107943...\n")
gse <- fread("D:/CHOL_Acidosis_Study/data/processed/gse107943_gene_expr.csv")
setnames(gse, 1, "Gene")
samples_gse <- names(gse)[-1]
tumor_gse <- samples_gse[grep("T$", samples_gse)]
normal_gse <- samples_gse[grep("N$", samples_gse)]

pair_map <- list()
for (t in tumor_gse) {
  num <- gsub("T$", "", t)
  n <- paste0(num, "N")
  if (n %in% normal_gse) {
    pair_map[[num]] <- c(tumor = t, normal = n)
  }
}

gse_res <- run_paired_333(gse, tumor_gse, normal_gse, pair_map, "GSE107943_333")

# ========== TCGA ==========
cat("\nLoading TCGA...\n")
tcga <- fread("D:/CHOL_Acidosis_Study/data/processed/tcga_chol_gene_expr.csv")
setnames(tcga, 1, "Gene")
tcga_samples <- names(tcga)[-1]
tumor_tcga <- tcga_samples[grep("01A", tcga_samples)]
normal_tcga <- tcga_samples[grep("11A", tcga_samples)]

tcga_res <- run_independent_333(tcga, tumor_tcga, normal_tcga, "TCGA_333")

cat("\n========== COMPLETE ==========\n")
cat("EMTAB:", sum(emtab_res$FDR < 0.05, na.rm = TRUE), "sig /", nrow(emtab_res), "total\n")
cat("GSE107943:", sum(gse_res$FDR < 0.05, na.rm = TRUE), "sig /", nrow(gse_res), "total\n")
cat("TCGA:", sum(tcga_res$FDR < 0.05, na.rm = TRUE), "sig /", nrow(tcga_res), "total\n")
