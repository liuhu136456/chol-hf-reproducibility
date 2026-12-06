library(data.table)
library(SummarizedExperiment)

cat("=" , rep("=", 59), "\n", sep="")
cat("### STEP 0e: Normal Control Preparation ###\n")
cat("=" , rep("=", 59), "\n", sep="")

output_dir <- "D:/CHOL_Acidosis_Study/data/processed"

# ============================================
# 1. E-MTAB-6389: 31 normal + 78 tumor
# ============================================
cat("\n--- 1. E-MTAB-6389 ---\n")
emtab_clin <- fread("D:/CHOL_Acidosis_Study/data/processed/emtab6389_clinical.csv")
cat("Total samples:", nrow(emtab_clin), "\n")
cat("Sample types:", table(emtab_clin$sample_type), "\n")

emtab_normal <- emtab_clin[sample_type == "Normal", sample_id]
emtab_tumor <- emtab_clin[sample_type == "Tumor", sample_id]
cat("Normal samples:", length(emtab_normal), "\n")
cat("Tumor samples:", length(emtab_tumor), "\n")

# Check if normal samples exist in expression matrix
emtab_expr <- fread("D:/CHOL_Acidosis_Study/data/processed/emtab6389_gene_expr.csv", nrows = 1)
emtab_cols <- colnames(emtab_expr)[-1]  # first col is gene
normal_in_expr <- emtab_normal[emtab_normal %in% emtab_cols]
tumor_in_expr <- emtab_tumor[emtab_tumor %in% emtab_cols]
cat("Normal in expression:", length(normal_in_expr), "\n")
cat("Tumor in expression:", length(tumor_in_expr), "\n")

# ============================================
# 2. TCGA-CHOL: 9 normal + 36 tumor
# ============================================
cat("\n--- 2. TCGA-CHOL ---\n")
tcga_se <- readRDS("D:/CHOL_Acidosis_Study/data/tcga/tcga_chol_rnaseq.rds")
tpm <- assay(tcga_se, "tpm_unstrand")
barcodes <- colnames(tpm)
sample_types <- substr(barcodes, 14, 15)

tcga_normal <- barcodes[sample_types == "11"]
tcga_tumor <- barcodes[sample_types == "01"]
cat("Normal samples:", length(tcga_normal), "\n")
cat("Tumor samples:", length(tcga_tumor), "\n")
cat("Normal barcodes:\n")
print(tcga_normal)

# Check if these match the processed expression matrix
tcga_expr <- fread("D:/CHOL_Acidosis_Study/data/processed/tcga_chol_gene_expr.csv", nrows = 1)
tcga_cols <- colnames(tcga_expr)[-1]
normal_in_expr <- tcga_normal[tcga_normal %in% tcga_cols]
tumor_in_expr <- tcga_tumor[tcga_tumor %in% tcga_cols]
cat("Normal in expression:", length(normal_in_expr), "\n")
cat("Tumor in expression:", length(tumor_in_expr), "\n")

# ============================================
# 3. GSE107943: Check normal vs tumor
# ============================================
cat("\n--- 3. GSE107943 ---\n")
gse107943_clin <- fread("D:/CHOL_Acidosis_Study/data/processed/gse107943_clinical.csv")
cat("Total samples:", nrow(gse107943_clin), "\n")
if ("sample_type" %in% colnames(gse107943_clin)) {
  cat("Sample types:", table(gse107943_clin$sample_type), "\n")
  
  gse107943_normal <- gse107943_clin[sample_type == "Normal", sample_id]
  gse107943_tumor <- gse107943_clin[sample_type == "Tumor", sample_id]
  cat("Normal samples:", length(gse107943_normal), "\n")
  cat("Tumor samples:", length(gse107943_tumor), "\n")
  
  # Check expression columns
  gse107943_expr <- fread("D:/CHOL_Acidosis_Study/data/processed/gse107943_gene_expr.csv", nrows = 1)
  gse107943_cols <- colnames(gse107943_expr)[-1]
  cat("Expression columns (first 10):", head(gse107943_cols, 10), "\n")
  
  normal_in_expr <- gse107943_normal[gse107943_normal %in% gse107943_cols]
  tumor_in_expr <- gse107943_tumor[gse107943_tumor %in% gse107943_cols]
  cat("Normal in expression:", length(normal_in_expr), "\n")
  cat("Tumor in expression:", length(tumor_in_expr), "\n")
} else {
  cat("sample_type column not found. Columns:", colnames(gse107943_clin), "\n")
}

# ============================================
# 4. GSE89749: No normal samples
# ============================================
cat("\n--- 4. GSE89749 ---\n")
cat("GSE89749 has NO normal samples (all 118 are tumor)\n")
cat("For limma DE analysis, will use TCGA normal as reference\n")

# ============================================
# 5. Create normal control summary
# ============================================
cat("\n" , rep("=", 59), "\n", sep="")
cat("### Normal Control Summary ###\n")
cat(rep("=", 59), "\n", sep="")

# Strategy:
# - For datasets WITH normal samples: use own normals for limma DE
#   - E-MTAB-6389: 78 tumor vs 31 normal
#   - TCGA-CHOL: 36 tumor vs 9 normal
#   - GSE107943: 30 tumor vs 24 normal
# - For GSE89749 (no normals): use TCGA-CHOL normals as surrogate
#   OR skip DE for GSE89749 and use E-MTAB-6389 DE results for gene selection

cat("\nDataset       | Tumor | Normal | Source\n")
cat("--------------|-------|--------|------------------\n")
cat("GSE89749      |   118 |      0 | Use TCGA normals\n")
cat("E-MTAB-6389   |    78 |     31 | Own normals\n")
cat("TCGA-CHOL     |    36 |      9 | Own normals\n")
cat("GSE107943     |    30 |     24 | Own normals\n")

cat("\nStrategy for Step 1 (limma DE analysis):\n")
cat("- Primary DE: E-MTAB-6389 (78T vs 31N, largest paired set)\n")
cat("- Validation DE: TCGA-CHOL (36T vs 9N) and GSE107943 (30T vs 24N)\n")
cat("- GSE89749: Cross-platform DE not reliable; use gene set\n")
cat("  intersection approach instead (intersect DE genes from\n")
cat("  E-MTAB-6389 and TCGA-CHOL as the input for downstream analysis)\n")

# Save normal control sample lists
normal_controls <- list(
  EMTAB6389_normal = emtab_normal,
  EMTAB6389_tumor = emtab_tumor,
  TCGA_CHOL_normal = tcga_normal,
  TCGA_CHOL_tumor = tcga_tumor,
  GSE107943_normal = if (exists("gse107943_normal")) gse107943_normal else NULL,
  GSE107943_tumor = if (exists("gse107943_tumor")) gse107943_tumor else NULL,
  GSE89749_normal = character(0),
  GSE89749_tumor = TRUE  # all 118 samples are tumor
)

saveRDS(normal_controls, file.path(output_dir, "normal_control_lists.rds"))
cat("\nSaved: normal_control_lists.rds\n")

# Also save as CSV for reference
normal_summary <- data.frame(
  dataset = c("GSE89749", "E-MTAB-6389", "TCGA-CHOL", "GSE107943"),
  tumor_n = c(118, 78, 36, 30),
  normal_n = c(0, 31, 9, 24),
  normal_source = c("TCGA surrogate", "Own", "Own", "Own"),
  stringsAsFactors = FALSE
)
write.csv(normal_summary, file.path(output_dir, "normal_control_summary.csv"), row.names = FALSE)
cat("Saved: normal_control_summary.csv\n")

cat("\n" , rep("=", 59), "\n", sep="")
cat("### STEP 0e COMPLETE ###\n")
cat(rep("=", 59), "\n", sep="")
