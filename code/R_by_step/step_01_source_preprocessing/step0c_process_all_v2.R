# Step 0c: Process all 3 datasets - GSE89749, TCGA-CHOL, GSE107943
# Using GPL10558 annotation for GSE89749 ILMN probe mapping

library(data.table)
library(GEOquery)

output_dir <- "D:/CHOL_Acidosis_Study/data/processed"
set.seed(42)

# ============================================
# 1. GSE89749: log2 + ILMN mapping via GPL10558
# ============================================
cat("=" , rep("=", 59), "\n", sep="")
cat("### 1. GSE89749 Processing ###\n")
cat("=" , rep("=", 59), "\n", sep="")

cat("Reading expression matrix...\n")
gse89749 <- fread("D:/CHOL_Acidosis_Study/data/GSE89749_matched_expression.csv.gz")
cat("Dimensions:", nrow(gse89749), "probes x", ncol(gse89749), "cols\n")

probe_col <- colnames(gse89749)[1]
expr_cols <- colnames(gse89749)[-1]

# Log2 transform
cat("Applying log2(x+1) transformation...\n")
for (col in expr_cols) {
  gse89749[[col]] <- log2(as.numeric(gse89749[[col]]) + 1)
}
cat("Log2 done. Range:", range(as.matrix(gse89749[, ..expr_cols]), na.rm = TRUE), "\n")

# Download GPL10558 annotation
cat("\nDownloading GPL10558 (Illumina HT-12 v4) annotation...\n")
gpl10558 <- getGEO("GPL10558", destdir = "D:/CHOL_Acidosis_Study/data/")
gpl_table <- Table(gpl10558)
cat("GPL10558 annotation:", nrow(gpl_table), "rows\n")
cat("Columns:", colnames(gpl_table)[1:15], "\n")

# Check for gene symbol column
symbol_col <- NULL
for (col in colnames(gpl_table)) {
  if (tolower(col) == "symbol" || grepl("gene.?symbol", col, ignore.case = TRUE)) {
    symbol_col <- col
    break
  }
}
if (is.null(symbol_col)) {
  # Try ILMN_Gene or similar
  for (col in colnames(gpl_table)) {
    if (grepl("gene", col, ignore.case = TRUE)) {
      cat("  Candidate:", col, "->", head(gpl_table[[col]], 3), "\n")
    }
  }
}

cat("Using symbol column:", symbol_col, "\n")
mapping <- data.table(
  probe_id = gpl_table$ID,
  gene_symbol = gpl_table[[symbol_col]]
)
mapping <- mapping[gene_symbol != "" & !is.na(gene_symbol) & gene_symbol != "---"]
mapping <- mapping[!duplicated(probe_id)]
cat("Mapped probes with gene symbol:", nrow(mapping), "\n")

# Merge and collapse
gse89749_mapped <- merge(gse89749, mapping, by.x = probe_col, by.y = "probe_id")
cat("After mapping:", nrow(gse89749_mapped), "probes\n")

gse89749_gene <- gse89749_mapped[, lapply(.SD, median, na.rm = TRUE), by = gene_symbol, .SDcols = expr_cols]
setnames(gse89749_gene, "gene_symbol", "gene")
cat("Gene-level:", nrow(gse89749_gene), "genes x", ncol(gse89749_gene) - 1, "samples\n")

fwrite(gse89749_gene, file.path(output_dir, "gse89749_gene_expr.csv"))
cat("Saved: gse89749_gene_expr.csv\n\n")

# ============================================
# 2. TCGA-CHOL: TPM + log2 + Ensembl->Symbol
# ============================================
cat("=" , rep("=", 59), "\n", sep="")
cat("### 2. TCGA-CHOL Processing ###\n")
cat("=" , rep("=", 59), "\n", sep="")

library(SummarizedExperiment)
tcga_se <- readRDS("D:/CHOL_Acidosis_Study/data/tcga/tcga_chol_rnaseq.rds")
cat("SE dimensions:", dim(tcga_se), "\n")

# Extract TPM
tpm <- assay(tcga_se, "tpm_unstrand")
cat("TPM matrix:", dim(tpm), "\n")

# Log2(TPM+1)
tpm_log <- log2(as.matrix(tpm) + 1)
cat("Log2 range:", range(tpm_log, na.rm = TRUE), "\n")

# Map via rowData$gene_name
gene_names <- rowData(tcga_se)$gene_name
rownames(tpm_log) <- gene_names
valid <- !is.na(rownames(tpm_log)) & rownames(tpm_log) != "" & rownames(tpm_log) != "NA"
tpm_log <- tpm_log[valid, ]
cat("After mapping:", nrow(tpm_log), "genes\n")

# Collapse by gene (median)
tcga_dt <- as.data.table(tpm_log)
tcga_dt <- tcga_dt[, gene := rownames(tpm_log)]
tcga_gene <- tcga_dt[, lapply(.SD, median, na.rm = TRUE), by = gene]
cat("Gene-level:", nrow(tcga_gene), "genes x", ncol(tcga_gene) - 1, "samples\n")

# Sample types
barcodes <- colnames(tpm)
sample_types <- substr(barcodes, 14, 15)
cat("Tumor (01):", sum(sample_types == "01"), "\n")
cat("Normal (11):", sum(sample_types == "11"), "\n")

fwrite(tcga_gene, file.path(output_dir, "tcga_chol_gene_expr.csv"))
cat("Saved: tcga_chol_gene_expr.csv\n\n")

# ============================================
# 3. GSE107943: Clean + log2 + clinical
# ============================================
cat("=" , rep("=", 59), "\n", sep="")
cat("### 3. GSE107943 Processing ###\n")
cat("=" , rep("=", 59), "\n", sep="")

gse107943 <- fread("D:/CHOL_Acidosis_Study/data/GSE107943_RPKM.txt.gz")
cat("Dimensions:", nrow(gse107943), "rows x", ncol(gse107943), "cols\n")

sample_cols <- grep("^s_", colnames(gse107943), value = TRUE)
cat("Sample columns:", length(sample_cols), "\n")

# Clean
gse107943 <- gse107943[!is.na(Genesymbol) & Genesymbol != "" & Genesymbol != "NA"]
cat("After cleaning:", nrow(gse107943), "rows\n")

# Log2(RPKM+1)
cat("Applying log2(RPKM+1)...\n")
for (col in sample_cols) {
  gse107943[[col]] <- log2(as.numeric(gse107943[[col]]) + 1)
}

# Collapse by gene
gse107943_gene <- gse107943[, lapply(.SD, median, na.rm = TRUE), by = Genesymbol, .SDcols = sample_cols]
setnames(gse107943_gene, "Genesymbol", "gene")
cat("Gene-level:", nrow(gse107943_gene), "genes x", ncol(gse107943_gene) - 1, "samples\n")

# Parse clinical from series matrix
cat("\nParsing clinical data...\n")
gse <- getGEO(filename = "D:/CHOL_Acidosis_Study/data/GSE107943_series_matrix.txt.gz")
geo_samples <- pData(gse)
titles <- geo_samples$title
cat("Sample titles:", head(titles, 10), "...\n")

clinical_data <- data.frame(
  sample_id = titles,
  geo_accession = rownames(geo_samples),
  stringsAsFactors = FALSE
)

# Parse characteristics
chars <- geo_samples[, grep("characteristics", colnames(geo_samples))]
for (i in 1:ncol(chars)) {
  char_vals <- chars[, i]
  if (length(unique(char_vals)) > 1 || i <= 10) {
    first_val <- char_vals[char_vals != ""][1]
    if (!is.na(first_val) && grepl(":", first_val)) {
      key <- trimws(gsub("^([^:]+):.*$", "\\1", first_val))
      vals <- gsub("^[^:]+:\\s*", "", char_vals)
      vals[vals == ""] <- NA
      clinical_data[[key]] <- vals
    }
  }
}

# Sample type
clinical_data$sample_type <- ifelse(grepl("T$", clinical_data$sample_id), "Tumor",
                             ifelse(grepl("N$", clinical_data$sample_id), "Normal", "Unknown"))
cat("Sample types:\n")
print(table(clinical_data$sample_type))

# Match columns by order
if (length(sample_cols) == nrow(geo_samples)) {
  cat("Column count matches - mapping by order\n")
  colnames(gse107943_gene)[-1] <- titles
  clinical_data$rpkm_col <- sample_cols
} else {
  cat("WARNING: Column count mismatch!\n")
  cat("RPKM cols:", length(sample_cols), "vs GEO samples:", nrow(geo_samples), "\n")
}

fwrite(gse107943_gene, file.path(output_dir, "gse107943_gene_expr.csv"))
cat("Saved: gse107943_gene_expr.csv\n")
fwrite(clinical_data, file.path(output_dir, "gse107943_clinical.csv"))
cat("Saved: gse107943_clinical.csv\n\n")

# ============================================
# Summary
# ============================================
cat("=" , rep("=", 59), "\n", sep="")
cat("### STEP 0c COMPLETE ###\n")
cat("=" , rep("=", 59), "\n", sep="")
cat("Processed files in", output_dir, ":\n")
files <- list.files(output_dir, pattern = "\\.csv$")
for (f in files) {
  cat("  -", f, "\n")
}
