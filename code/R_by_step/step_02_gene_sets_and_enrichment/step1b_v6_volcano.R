# Step 1b v6: Volcano plots + cross-cohort summary
library(data.table)
library(ggplot2)
library(ggrepel)

outdir <- "D:/CHOL_Acidosis_Study/results/step1b"

# Load results
emtab <- fread(file.path(outdir, "step1b_EMTAB_333_333genes.csv"))
gse <- fread(file.path(outdir, "step1b_GSE107943_333_333genes.csv"))
tcga <- fread(file.path(outdir, "step1b_TCGA_333_333genes.csv"))

# 10 crossover genes from Step 1
crossover_genes <- c("ATF3", "CDKN1A", "FOS", "HMOX1", "HSPA5", "JUN", "LDHA", "MT1E", "PDK1", "PKLR")

# Original 12 target genes (from v2 model)
target12 <- c("SLC2A1", "HIF1A", "CA9", "SLC7A11", "GPX4", "HMOX1", "PFKFB3", "ACTA2", "F3", "TF", "MBOAT2", "UBD")

# ========== Volcano plot function ==========
make_volcano <- function(dt, effect_col, title, label_genes) {
  dt <- as.data.frame(dt)
  dt[[effect_col]] <- as.numeric(dt[[effect_col]])
  dt$P_value <- as.numeric(dt$P_value)
  dt$FDR <- as.numeric(dt$FDR)
  
  dt$neglog10p <- -log10(dt$P_value)
  dt$neglog10p[is.na(dt$neglog10p)] <- 0
  dt$neglog10p[dt$neglog10p == Inf] <- 300
  
  dt$significance <- "NS"
  dt$significance[dt$P_value < 0.05 & abs(dt[[effect_col]]) >= 1] <- "P<0.05, |FC|>=1"
  dt$significance[dt$FDR < 0.05 & abs(dt[[effect_col]]) >= 1] <- "FDR<0.05, |FC|>=1"
  
  dt$significance <- factor(dt$significance, levels = c("NS", "P<0.05, |FC|>=1", "FDR<0.05, |FC|>=1"))
  
  # Label crossover + target genes that are present
  dt$label <- ""
  present_labels <- intersect(label_genes, dt$Gene)
  dt$label[dt$Gene %in% present_labels] <- dt$Gene[dt$Gene %in% present_labels]
  
  n_sig <- sum(dt$significance == "FDR<0.05, |FC|>=1", na.rm = TRUE)
  n_p <- sum(dt$significance == "P<0.05, |FC|>=1", na.rm = TRUE)
  
  p <- ggplot(dt, aes_string(x = effect_col, y = "neglog10p", color = "significance")) +
    geom_point(alpha = 0.6, size = 1.5) +
    scale_color_manual(values = c("NS" = "grey70", "P<0.05, |FC|>=1" = "#FFB347", "FDR<0.05, |FC|>=1" = "#E74C3C")) +
    geom_text_repel(aes(label = label), size = 3, max.overlaps = 20, color = "black", fontface = "bold") +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey50", alpha = 0.5) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50", alpha = 0.5) +
    labs(
      title = title,
      x = "log2 Fold Change (Tumor - Normal)",
      y = "-log10(P value)",
      subtitle = paste0("FDR<0.05 & |FC|>=1: ", n_sig, " genes | P<0.05 & |FC|>=1: ", n_p, " genes")
    ) +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", size = 14),
      legend.position = "bottom",
      legend.title = element_blank()
    )
  
  return(p)
}

all_label_genes <- unique(c(crossover_genes, target12))

# EMTAB volcano (paired, effect = median_diff)
p_emtab <- make_volcano(emtab, "median_diff", "E-MTAB-6389 (Paired, n=27 pairs)", all_label_genes)
ggsave(file.path(outdir, "volcano_EMTAB_333.pdf"), p_emtab, width = 10, height = 8)
ggsave(file.path(outdir, "volcano_EMTAB_333.png"), p_emtab, width = 10, height = 8, dpi = 300)

# GSE107943 volcano (paired, effect = median_diff)
p_gse <- make_volcano(gse, "median_diff", "GSE107943 (Paired, n=27 pairs)", all_label_genes)
ggsave(file.path(outdir, "volcano_GSE107943_333.pdf"), p_gse, width = 10, height = 8)
ggsave(file.path(outdir, "volcano_GSE107943_333.png"), p_gse, width = 10, height = 8, dpi = 300)

# TCGA volcano (independent, effect = median_log2FC)
p_tcga <- make_volcano(tcga, "median_log2FC", "TCGA-CHOL (Independent, 35T vs 9N)", all_label_genes)
ggsave(file.path(outdir, "volcano_TCGA_333.pdf"), p_tcga, width = 10, height = 8)
ggsave(file.path(outdir, "volcano_TCGA_333.png"), p_tcga, width = 10, height = 8, dpi = 300)

cat("Volcano plots saved.\n")

# ========== Cross-cohort summary table ==========
# Normalize column names
emtab2 <- as.data.frame(emtab)
gse2 <- as.data.frame(gse)
tcga2 <- as.data.frame(tcga)

# Use median effect size
emtab_eff <- emtab2$median_diff
gse_eff <- gse2$median_diff
tcga_eff <- tcga2$median_log2FC

summary_dt <- data.frame(
  Gene = emtab2$Gene,
  EMTAB_effect = emtab_eff,
  EMTAB_P = emtab2$P_value,
  EMTAB_FDR = emtab2$FDR,
  stringsAsFactors = FALSE
)

summary_dt <- merge(summary_dt, data.frame(
  Gene = gse2$Gene,
  GSE_effect = gse2$median_diff,
  GSE_P = gse2$P_value,
  GSE_FDR = gse2$FDR
), by = "Gene", all = TRUE)

summary_dt <- merge(summary_dt, data.frame(
  Gene = tcga2$Gene,
  TCGA_effect = tcga2$median_log2FC,
  TCGA_P = tcga2$P_value,
  TCGA_FDR = tcga2$FDR
), by = "Gene", all = TRUE)

# Direction consistency
summary_dt$EMTAB_dir <- ifelse(summary_dt$EMTAB_effect > 0, "Up", ifelse(summary_dt$EMTAB_effect < 0, "Down", "NA"))
summary_dt$GSE_dir <- ifelse(summary_dt$GSE_effect > 0, "Up", ifelse(summary_dt$GSE_effect < 0, "Down", "NA"))
summary_dt$TCGA_dir <- ifelse(summary_dt$TCGA_effect > 0, "Up", ifelse(summary_dt$TCGA_effect < 0, "Down", "NA"))

# Count consistent directions across EMTAB + TCGA (skip GSE since 0 sig)
summary_dt$dir_consistent <- ifelse(
  !is.na(summary_dt$EMTAB_dir) & !is.na(summary_dt$TCGA_dir) & summary_dt$EMTAB_dir == summary_dt$TCGA_dir,
  "Yes", "No"
)

# Significance in at least 2 of 3 cohorts (FDR<0.05)
summary_dt$n_sig_cohorts <- rowSums(cbind(
  ifelse(!is.na(summary_dt$EMTAB_FDR) & summary_dt$EMTAB_FDR < 0.05, 1, 0),
  ifelse(!is.na(summary_dt$GSE_FDR) & summary_dt$GSE_FDR < 0.05, 1, 0),
  ifelse(!is.na(summary_dt$TCGA_FDR) & summary_dt$TCGA_FDR < 0.05, 1, 0)
), na.rm = TRUE)

# Flag crossover genes
summary_dt$is_crossover <- summary_dt$Gene %in% crossover_genes
summary_dt$is_target12 <- summary_dt$Gene %in% target12

# Sort: most significant + most consistent
summary_dt <- summary_dt[order(-summary_dt$n_sig_cohorts, summary_dt$EMTAB_P), ]

fwrite(as.data.table(summary_dt), file.path(outdir, "step1b_333genes_cross_cohort_summary.csv"))
cat("Cross-cohort summary saved.\n")

# Print key stats
cat("\n========== CROSS-COHORT SUMMARY ==========\n")
cat("Total genes in summary:", nrow(summary_dt), "\n")
cat("Sig in >=2 cohorts (FDR<0.05):", sum(summary_dt$n_sig_cohorts >= 2, na.rm = TRUE), "\n")
cat("Sig in all 3 cohorts (FDR<0.05):", sum(summary_dt$n_sig_cohorts == 3, na.rm = TRUE), "\n")
cat("Direction consistent (EMTAB+TCGA):", sum(summary_dt$dir_consistent == "Yes", na.rm = TRUE), "\n")

# Crossover genes status
cat("\n--- 10 Crossover Genes ---\n")
co <- summary_dt[summary_dt$Gene %in% crossover_genes, ]
for (i in 1:nrow(co)) {
  cat(sprintf("%-8s | EMTAB: %s(FDR=%.2e) | GSE: %s(FDR=%.2e) | TCGA: %s(FDR=%.2e) | Consistent: %s\n",
              co$Gene[i],
              co$EMTAB_dir[i], co$EMTAB_FDR[i],
              co$GSE_dir[i], co$GSE_FDR[i],
              co$TCGA_dir[i], co$TCGA_FDR[i],
              co$dir_consistent[i]))
}

# Target 12 genes status
cat("\n--- 12 Target Genes ---\n")
tg <- summary_dt[summary_dt$Gene %in% target12, ]
for (i in 1:nrow(tg)) {
  cat(sprintf("%-8s | EMTAB: %s(FDR=%.2e) | GSE: %s(FDR=%.2e) | TCGA: %s(FDR=%.2e) | Consistent: %s\n",
              tg$Gene[i],
              tg$EMTAB_dir[i], tg$EMTAB_FDR[i],
              tg$GSE_dir[i], tg$GSE_FDR[i],
              tg$TCGA_dir[i], tg$TCGA_FDR[i],
              tg$dir_consistent[i]))
}

cat("\nDone.\n")
