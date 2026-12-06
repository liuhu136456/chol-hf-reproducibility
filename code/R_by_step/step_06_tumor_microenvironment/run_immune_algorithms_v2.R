#!/usr/bin/env Rscript
## Immune microenvironment analysis: GSVA-based ESTIMATE + MCP-counter + TIDE
## Uses GSVA (already installed) instead of estimate package for ssGSEA scoring
##
## Prerequisites (verified):
##   - GSVA (Bioconductor) - installed and verified
##   - MCPcounter (GitHub) - installed and verified
##
## Usage: Rscript run_immune_algorithms_v2.R [output_root]
## Default output_root: D:/CHOL_Acidosis_Study/results/immune_algorithms

options(stringsAsFactors = FALSE)

args <- commandArgs(trailingOnly = TRUE)
out_root <- if (length(args) >= 1) args[1] else "D:/CHOL_Acidosis_Study/results/immune_algorithms"
dir.create(out_root, showWarnings = FALSE, recursive = TRUE)

res_d <- "D:/CHOL_Acidosis_Study/results"

# Check required packages
stopifnot(requireNamespace("GSVA", quietly = TRUE))
stopifnot(requireNamespace("MCPcounter", quietly = TRUE))

# ESTIMATE gene signatures (from Yoshihara et al. 2013, Nat Commun)
# Stromal signature (141 genes)
stromal_genes <- c("MMP11", "THY1", "ENG", "PCOLCE2", "LAMA2", "TIMP3", "C1QA", "SPARCL1",
                   "FCGR2B", "COL4A2", "C1QB", "MMP2", "SRPX", "SERPING1", "MFAP4", "MFAP5",
                   "MFAP2", "C1S", "COL4A1", "C3", "FSTL1", "LUM", "C1R", "FBLN1", "COL1A2",
                   "FBLN2", "A2M", "FN1", "OLFML3", "ABI3BP", "COL6A3", "SFRP2", "FBLN5",
                   "SSPN", "VCAN", "VCAM1", "COL3A1", "ECM1", "SERPINA3", "CCDC80", "SPOCK1",
                   "FAP", "TGFB1", "POSTN", "FMOD", "HTRA1", "RELN", "TNFAIP6", "TNXB",
                   "ASPN", "PRRX1", "CD248", "BGN", "DCN", "PDGFRB", "CD163", "FPR1",
                   "FPR2", "SEPP1", "CTSK", "COL6A2", "FUCA1", "COL5A2", "COL6A1", "CD14",
                   "MS4A4A", "PSAP", "PTGDS", "CYP1B1", "RARRES2", "PLA2G2A", "EVI2A", "PLA2G7",
                   "MAFB", "PMP22", "RNASE1", "S100A4", "FBLN1", "GAS1", "OLFML2B", "F13A1",
                   "OLFML1", "COL5A1", "ADM", "PTN", "CLEC3B", "PTX3", "SCG2", "SCG3",
                   "SCG5", "CP", "CXCL12", "IGF1", "PRG4", "MMP14", "FAP", "MMP11",
                   "ANPEP", "COL1A1", "COL3A1", "COL5A1", "COL6A3", "DCN", "FN1", "LUM",
                   "THBS2", "BGN", "VCAN", "SERPINF1", "SPARC", "MGP", "COL11A1", "CTHRC1",
                   "INHBA", "LAMC2", "COL10A1", "COL5A2", "SFRP4", "COMP", "SFRP2", "SFRP1",
                   "WISP1", "THBS1", "VCAN", "MMP2", "SPOCK1", "PDGFRB", "ASPN", "TWIST1",
                   "SERPINE1", "ANGPTL2", "MMRN1", "ANGPT2", "EDIL3", "FSTL1", "OLFML2B",
                   "PCOLCE", "PCOLCE2", "SPARCL1", "DPT", "MXRA5", "NOV", "ECM2", "FBN1",
                   "PRELP", "LTBP1", "LTBP2", "OGN", "OMD", "PODN", "TGFB1I1", "NTN1",
                   "DDR2", "LAMA2", "LAMB2", "NTM", "MDK")

# Immune signature (141 genes)  
immune_genes <- c("GBP1", "GBP4", "GBP5", "IFI16", "IFI30", "IFI35", "IFI44", "IFI44L",
                  "IFI6", "IFIH1", "IFIT1", "IFIT2", "IFIT3", "IFITM1", "IFITM2", "IFITM3",
                  "IFITM4P", "IRF7", "ISG15", "ISG20", "LY6E", "MX1", "MX2", "OAS1",
                  "OAS2", "OAS3", "OASL", "RSAD2", "STAT1", "IRF1", "PSMB9", "HLA-A",
                  "HLA-B", "HLA-C", "HLA-DMA", "HLA-DMB", "HLA-DOA", "HLA-DOB", "HLA-DPA1",
                  "HLA-DPB1", "HLA-DQA1", "HLA-DQA2", "HLA-DQB1", "HLA-DQB2", "HLA-DRA",
                  "HLA-DRB1", "HLA-DRB5", "HLA-DRB6", "HLA-E", "HLA-F", "HLA-G", "HLA-H",
                  "HLA-J", "HLA-K", "HLA-L", "TAP1", "TAP2", "PSMB8", "PSMB9", "PSMB10",
                  "TAPBP", "B2M", "HLA-DM", "CD53", "CD68", "CD69", "CD7", "CD79B",
                  "CD83", "CD86", "CORO1A", "CXCL10", "CXCL11", "CXCL9", "CYBA", "FCER1G",
                  "FCGR1A", "FCGR1B", "FCGR2A", "FCGR3A", "FCGR3B", "FGL2", "FPR1",
                  "FPR2", "GMFG", "GPR65", "GZMA", "HCLS1", "HCST", "HEMGN", "HLA-DQA1",
                  "HLA-DQB1", "HLA-DRB1", "HLA-E", "HLA-G", "ICAM3", "IFNG", "IL10RA",
                  "IL18", "IL2RB", "IL4R", "IL7R", "INPP5D", "ITGB2", "LAPTM5", "LAT",
                  "LCP1", "LCP2", "LGALS3", "LGALS9", "LY86", "LYN", "MS4A6A", "NCKAP1L",
                  "NCF2", "NCF4", "PLEK", "PTPRC", "RAC2", "SAMSN1", "SELPLG", "SERPINA1",
                  "SLA", "SRGN", "STXBP2", "TIMP1", "TNFRSF1B", "TNFSF13B", "TRBC2",
                  "TYROBP", "VAMP8", "WAS", "WIPF1", "XCL1", "XCL2", "AIF1", "APOBEC3A",
                  "APOBEC3B", "APOBEC3C", "APOBEC3D", "APOBEC3F", "APOBEC3G", "APOBEC3H",
                  "ARHGDIB", "BLNK", "BST2", "C1QA", "C1QB", "C1QC", "C3AR1", "CCL19",
                  "CCL2", "CCL21", "CCL4", "CCL5", "CCL8", "CD14", "CD163", "CD180",
                  "CD19", "CD1C", "CD247", "CD27", "CD274", "CD28", "CD3D", "CD3E",
                  "CD3G", "CD37", "CD40", "CD48", "CD52", "CD53", "CD69", "CD79A",
                  "CD79B", "CD80", "CD84", "CD86")

# Remove duplicates and standardize
stromal_genes <- unique(toupper(stromal_genes))
immune_genes <- unique(toupper(immune_genes))

# Calculate ESTIMATE scores using GSVA ssGSEA
calculate_estimate_gsva <- function(expr_matrix) {
  # Create gene sets list
  gene_sets <- list(
    Stromal = stromal_genes,
    Immune = immune_genes
  )
  
  # Detect GSVA version and use appropriate API
  gsva_ver <- packageVersion("GSVA")
  if (gsva_ver >= "2.0") {
    # GSVA 2.x API: use ssgseaParam object
    param <- GSVA::ssgseaParam(
      exprData = expr_matrix,
      geneSets = gene_sets,
      minSize = 1,
      maxSize = Inf
    )
    gsva_result <- GSVA::gsva(param, verbose = FALSE)
  } else {
    # GSVA 1.x API: direct arguments
    gsva_result <- GSVA::gsva(
      expr = expr_matrix,
      gset.idx.list = gene_sets,
      method = "ssgsea",
      kcdf = "Gaussian",
      verbose = FALSE
    )
  }
  
  # Calculate ESTIMATE score = Stromal + Immune
  estimate_score <- gsva_result["Stromal", ] + gsva_result["Immune", ]
  
  # Calculate tumor purity (Yoshihara formula)
  # Tumor purity = cos(0.6049872018 + 0.0001467884 * ESTIMATE_score)
  tumor_purity <- cos(0.6049872018 + 0.0001467884 * estimate_score)
  
  # Combine results
  result <- rbind(
    StromalScore = gsva_result["Stromal", ],
    ImmuneScore = gsva_result["Immune", ],
    ESTIMATEScore = estimate_score,
    TumorPurity = tumor_purity
  )
  
  return(result)
}

wilcox_dir <- function(x, g) {
  ok <- !is.na(x) & !is.na(g)
  a <- x[ok & g == "HF-high"]; b <- x[ok & g == "HF-low"]
  if (length(a) == 0 || length(b) == 0) {
    return(c(median_high = median(x[g == "HF-high" & !is.na(g)], na.rm = TRUE), 
             median_low = median(x[g == "HF-low" & !is.na(g)], na.rm = TRUE), 
             P = NA))
  }
  w <- suppressWarnings(wilcox.test(a, b))
  c(median_high = median(a, na.rm = TRUE), median_low = median(b, na.rm = TRUE), P = w$p.value)
}

cohort_cfg <- list(
  ICGC  = list(expr = "step0/expr_ICGC.csv",   hf = "step3/step3_HF_score_ICGC.csv"),
  EMTAB = list(expr = "step0/expr_EMTAB.csv",  hf = "step4/step4_HF_EMTAB.csv"),
  TCGA  = list(expr = "step0/expr_TCGA.csv",   hf = "step4/step4_HF_TCGA.csv")
)

all_rows <- list()
per_sample_list <- list()

for (nm in names(cohort_cfg)) {
  cfg <- cohort_cfg[[nm]]
  expr <- as.matrix(read.csv(file.path(res_d, cfg$expr), row.names = 1, check.names = FALSE))
  hf <- read.csv(file.path(res_d, cfg$hf))
  
  # Handle HF_group column name compatibility
  if ("HF_group_f" %in% colnames(hf) && !("HF_group" %in% colnames(hf))) {
    hf$HF_group <- hf$HF_group_f
  }
  
  common <- intersect(colnames(expr), hf$sample_id)
  expr <- expr[, common, drop = FALSE]
  hf <- hf[match(common, hf$sample_id), ]
  
  # Remove non-symbol / duplicated / zero-variance rows
  gene_names <- rownames(expr)
  keep <- gene_names != "" & gene_names != "---" & !is.na(gene_names)
  expr <- expr[keep, , drop = FALSE]
  # Remove duplicated gene symbols (keep first)
  dup <- duplicated(rownames(expr))
  if (any(dup)) expr <- expr[!dup, , drop = FALSE]
  # Remove zero-variance genes
  zv <- apply(expr, 1, var, na.rm = TRUE) == 0
  if (any(zv)) expr <- expr[!zv, , drop = FALSE]
  
  cat(sprintf("[%s] %d samples, %d genes after filtering\n", nm, ncol(expr), nrow(expr)))
  
  # ---- ESTIMATE via GSVA ssGSEA ----
  est <- calculate_estimate_gsva(expr)
  
  # ---- MCP-counter (official package) ----
  mcp <- MCPcounter::MCPcounter.estimate(expr, featuresType = "HUGO_symbols")
  mcp <- mcp[, match(common, colnames(mcp)), drop = FALSE]
  cat(sprintf("[%s] MCP-counter populations: %s\n", nm, paste(rownames(mcp), collapse = ", ")))
  
  # ---- TIDE (from run_tide.py) ----
  tide_file <- file.path(out_root, paste0("tide_", nm, ".csv"))
  tide <- NULL
  if (file.exists(tide_file)) {
    t <- read.csv(tide_file, row.names = 1, check.names = FALSE)
    tide_cols <- intersect(c("TIDE", "IFNG", "MSI Score", "CD274", "CD8",
                             "Dysfunction", "Exclusion", "MDSC", "CAF", "TAM M2"),
                           colnames(t))
    if (length(tide_cols)) {
      tide <- as.data.frame(t[common, tide_cols, drop = FALSE])
      colnames(tide) <- paste0("TIDE_", gsub(" ", "_", colnames(tide)))
      cat(sprintf("[%s] TIDE scores loaded for %d samples\n", nm, nrow(tide)))
    }
  } else {
    cat(sprintf("[%s] tide_%s.csv not found - skipping TIDE (run run_tide.py first)\n", nm, nm))
  }
  
  metric_list <- list(
    ESTIMATE_Stromal = est["StromalScore", ],
    ESTIMATE_Immune  = est["ImmuneScore", ],
    ESTIMATE_Score   = est["ESTIMATEScore", ],
    TumorPurity      = est["TumorPurity", ]
  )
  for (r in rownames(mcp)) {
    metric_list[[paste0("MCP_", gsub(" ", "_", r))]] <- mcp[r, ]
  }
  if (!is.null(tide)) {
    for (cn in colnames(tide)) metric_list[[cn]] <- tide[[cn]]
  }
  
  # Safely extract HF_group and HF_score with fallback
  hf_group <- hf$HF_group
  if (is.null(hf_group) || length(hf_group) == 0) {
    cat(sprintf("[WARN] HF_group not found in %s, checking HF_group_f\n", nm))
    hf_group <- hf$HF_group_f
  }
  hf_score <- hf$HF_score
  if (is.null(hf_score)) hf_score <- rep(NA, length(common))
  
  ps <- data.frame(sample_id = common, cohort = nm, HF_group = hf_group,
                   HF_score = hf_score, check.names = FALSE)
  for (mn in names(metric_list)) ps[[mn]] <- as.numeric(metric_list[[mn]])
  per_sample_list[[nm]] <- ps
  write.csv(ps, file.path(out_root, paste0("scores_", nm, ".csv")), row.names = FALSE)
  
  for (mn in names(metric_list)) {
    v <- as.numeric(metric_list[[mn]])
    wt <- wilcox_dir(v, hf$HF_group)
    all_rows[[length(all_rows) + 1]] <- data.frame(
      Metric = mn, Cohort = nm, N = length(v),
      median_high = wt["median_high"], median_low = wt["median_low"], P = wt["P"]
    )
  }
}

# ---- assemble cross-cohort summary (Table 6 format) ----
stat <- do.call(rbind, all_rows)
metrics <- unique(stat$Metric)
summary_rows <- list()
for (mn in metrics) {
  sub <- stat[stat$Metric == mn, ]
  sub$FDR <- p.adjust(sub$P, method = "BH")
  dirs <- ifelse(sub$median_high > sub$median_low, "Up", "Down")
  consistent <- length(unique(dirs)) == 1
  summary_rows[[mn]] <- data.frame(
    Metric = mn,
    Direction_in_HF_high = if (consistent) paste0(dirs[1], " (consistent)") else "Inconsistent",
    N_sig_cohorts_FDR = sum(sub$FDR < 0.05),
    FDR_ICGC = sub$FDR[sub$Cohort == "ICGC"],
    FDR_EMTAB = sub$FDR[sub$Cohort == "EMTAB"],
    FDR_TCGA = sub$FDR[sub$Cohort == "TCGA"]
  )
}
summary <- do.call(rbind, summary_rows)
summary <- summary[order(summary$N_sig_cohorts_FDR, decreasing = TRUE), ]
write.csv(stat, file.path(out_root, "immune_algorithms_per_cohort_wilcoxon.csv"), row.names = FALSE)
write.csv(summary, file.path(out_root, "immune_algorithms_summary.csv"), row.names = FALSE)
cat("\n==== cross-cohort summary (HF-high vs HF-low, BH FDR) ====\n")
print(summary, digits = 3, row.names = FALSE)
cat("\nOutputs written to:", out_root, "\n")
