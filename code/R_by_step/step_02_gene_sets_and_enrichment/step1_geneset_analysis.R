# Step 1: Gene Set Intersection + Enrichment (GO/KEGG)
# CHOL Hypoxia-Ferroptosis v2 Analysis

base_dir <- "D:/CHOL_Acidosis_Study/results"
step0_dir <- file.path(base_dir, "step0")
step1_dir <- file.path(base_dir, "step1")

dir.create(step1_dir, showWarnings = FALSE, recursive = TRUE)

# ============================
# 1. Gene Set Intersection
# ============================
cat("Loading gene sets...\n")
hypoxia_genes <- toupper(trimws(readLines(file.path(base_dir, "hypoxia_genes.txt"))))
hypoxia_genes <- hypoxia_genes[hypoxia_genes != ""]

ferro_genes <- toupper(trimws(readLines(file.path(base_dir, "ferroptosis_core_genes.txt"))))
ferro_genes <- ferro_genes[ferro_genes != ""]

cat("Hypoxia gene set:", length(hypoxia_genes), "genes\n")
cat("Ferroptosis gene set:", length(ferro_genes), "genes\n")

cross_genes <- intersect(hypoxia_genes, ferro_genes)
cat("Intersection (cross genes):", length(cross_genes), "genes\n")
cat("Cross genes:\n")
print(cross_genes)

union_genes <- union(hypoxia_genes, ferro_genes)
jaccard <- length(cross_genes) / length(union_genes)
cat("Union:", length(union_genes), "genes | Jaccard:", round(jaccard, 4), "\n")

# ============================
# 2. Per-cohort Coverage
# ============================
cat("\n========================================\n")
cat("Gene Set Coverage by Cohort\n")
cat("========================================\n")

cohorts <- c("ICGC", "EMTAB", "TCGA", "GSE107943")
expr_files <- c("expr_ICGC.csv", "expr_EMTAB.csv", "expr_TCGA.csv", "expr_GSE107943.csv")

coverage_list <- list()
for (i in seq_along(cohorts)) {
  cohort <- cohorts[i]
  expr_file <- file.path(step0_dir, expr_files[i])
  all_genes <- read.csv(expr_file, check.names = FALSE, 
                        colClasses = c("character", rep("NULL", 2)))
  all_genes <- toupper(trimws(all_genes[, 1]))
  
  hyp_overlap <- length(intersect(hypoxia_genes, all_genes))
  ferro_overlap <- length(intersect(ferro_genes, all_genes))
  cross_overlap <- length(intersect(cross_genes, all_genes))
  
  coverage_list[[cohort]] <- data.frame(
    Cohort = cohort,
    Total_genes = length(all_genes),
    Hypoxia_present = hyp_overlap,
    Ferroptosis_present = ferro_overlap,
    Cross_present = cross_overlap,
    Hypoxia_pct = round(100 * hyp_overlap / length(hypoxia_genes), 1),
    Ferroptosis_pct = round(100 * ferro_overlap / length(ferro_genes), 1),
    Cross_pct = round(100 * cross_overlap / length(cross_genes), 1),
    stringsAsFactors = FALSE
  )
  cat(cohort, ":", length(all_genes), "genes | Hyp", hyp_overlap, 
      "| Fer", ferro_overlap, "| Cross", cross_overlap, "\n")
}

coverage_df <- do.call(rbind, coverage_list)
write.csv(coverage_df, file.path(step1_dir, "step1_geneset_coverage.csv"), row.names = FALSE)

# ============================
# 3. Save Gene Lists
# ============================
writeLines(cross_genes, file.path(step1_dir, "step1_cross_genes.txt"))

gs_summary <- data.frame(
  GeneSet = c("Hypoxia (MSigDB)", "Ferroptosis (FerrDb Core)", "Intersection", "Union"),
  N_genes = c(length(hypoxia_genes), length(ferro_genes), length(cross_genes), length(union_genes)),
  stringsAsFactors = FALSE
)
write.csv(gs_summary, file.path(step1_dir, "step1_geneset_summary.csv"), row.names = FALSE)

cat("\nGene set summary:\n")
print(gs_summary, row.names = FALSE)

# ============================
# 4. GO/KEGG Enrichment
# ============================
cat("\n========================================\n")
cat("GO/KEGG Enrichment of Cross Genes\n")
cat("========================================\n")

has_cp <- require("clusterProfiler", quietly = TRUE)
has_org <- require("org.Hs.eg.db", quietly = TRUE)

if (has_cp && has_org) {
  cat("Using clusterProfiler + org.Hs.eg.db\n")
  gene_df <- bitr(cross_genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
  cat("Converted", nrow(gene_df), "/", length(cross_genes), "genes to ENTREZID\n")
  
  if (nrow(gene_df) > 0) {
    # GO BP
    ego_bp <- enrichGO(gene = gene_df$ENTREZID, OrgDb = org.Hs.eg.db,
                       ont = "BP", pAdjustMethod = "BH", qvalueCutoff = 0.05, readable = TRUE)
    if (!is.null(ego_bp) && nrow(as.data.frame(ego_bp)) > 0) {
      write.csv(as.data.frame(ego_bp), file.path(step1_dir, "step1_enrichGO_BP.csv"), row.names = FALSE)
      cat("GO BP: found", nrow(as.data.frame(ego_bp)), "terms\n")
    } else {
      cat("GO BP: no significant terms\n")
    }
    
    # GO CC
    ego_cc <- enrichGO(gene = gene_df$ENTREZID, OrgDb = org.Hs.eg.db,
                       ont = "CC", pAdjustMethod = "BH", qvalueCutoff = 0.05, readable = TRUE)
    if (!is.null(ego_cc) && nrow(as.data.frame(ego_cc)) > 0) {
      write.csv(as.data.frame(ego_cc), file.path(step1_dir, "step1_enrichGO_CC.csv"), row.names = FALSE)
      cat("GO CC: found", nrow(as.data.frame(ego_cc)), "terms\n")
    } else {
      cat("GO CC: no significant terms\n")
    }
    
    # GO MF
    ego_mf <- enrichGO(gene = gene_df$ENTREZID, OrgDb = org.Hs.eg.db,
                       ont = "MF", pAdjustMethod = "BH", qvalueCutoff = 0.05, readable = TRUE)
    if (!is.null(ego_mf) && nrow(as.data.frame(ego_mf)) > 0) {
      write.csv(as.data.frame(ego_mf), file.path(step1_dir, "step1_enrichGO_MF.csv"), row.names = FALSE)
      cat("GO MF: found", nrow(as.data.frame(ego_mf)), "terms\n")
    } else {
      cat("GO MF: no significant terms\n")
    }
    
    # KEGG
    ekegg <- enrichKEGG(gene = gene_df$ENTREZID, organism = "hsa",
                        pAdjustMethod = "BH", qvalueCutoff = 0.05)
    if (!is.null(ekegg) && nrow(as.data.frame(ekegg)) > 0) {
      write.csv(as.data.frame(ekegg), file.path(step1_dir, "step1_enrichKEGG.csv"), row.names = FALSE)
      cat("KEGG: found", nrow(as.data.frame(ekegg)), "pathways\n")
    } else {
      cat("KEGG: no significant pathways\n")
    }
    
    # Top GO BP plot
    if (!is.null(ego_bp) && nrow(as.data.frame(ego_bp)) > 0) {
      png(file.path(step1_dir, "step1_enrichGO_BP_dotplot.png"),
          width = 800, height = 600, res = 100)
      print(dotplot(ego_bp, showCategory = 15, title = "GO BP: Hypoxia-Ferroptosis Cross Genes"))
      dev.off()
      cat("GO BP dotplot saved.\n")
    }
    
    if (!is.null(ekegg) && nrow(as.data.frame(ekegg)) > 0) {
      png(file.path(step1_dir, "step1_enrichKEGG_dotplot.png"),
          width = 800, height = 600, res = 100)
      print(dotplot(ekegg, showCategory = 15, title = "KEGG: Hypoxia-Ferroptosis Cross Genes"))
      dev.off()
      cat("KEGG dotplot saved.\n")
    }
  }
} else {
  cat("clusterProfiler or org.Hs.eg.db not available.\n")
  cat("Enrichment analysis skipped.\n")
}

cat("\n========================================\n")
cat("Step 1 completed!\n")
cat("Output:", step1_dir, "\n")
cat("========================================\n")
