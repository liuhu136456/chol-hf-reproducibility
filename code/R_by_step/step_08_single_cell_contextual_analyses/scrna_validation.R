###############################################################################
## Orthogonal single-cell validation for the CCA hypoxia-ferroptosis manuscript
##
## Purpose
##   Determine whether HIF1A, GPX4, SLC7A11, CD274 and NT5E are expressed in
##   malignant epithelial cells or in stromal (CAF) / myeloid compartments,
##   and how hypoxia and ferroptosis program scores distribute across
##   compartments in cholangiocarcinoma.
##
## Inputs
##   D:/CHOL_Acidosis_Study/data/scRNA/<sample or dataset folders>
##       each folder: 10x barcodes/features/matrix (Read10X), or *
##       h5 files are also accepted (set USE_H5 <- TRUE)
##   D:/CHOL_Acidosis_Study/data/gene_sets/hypoxia_genes.txt          (200 genes)
##   D:/CHOL_Acidosis_Study/results/ferroptosis_core_genes_v2.txt     (142 genes)
##
## Outputs (D:/CHOL_Acidosis_Study/results/scrna_validation/)
##   qc_violin.png                 QC before/after filtering
##   umap_celltypes.png            UMAP coloured by compartment
##   dotplot_markers.png           canonical markers per compartment
##   violin_target_genes.png       HIF1A/GPX4/SLC7A11/CD274/NT5E by compartment
##   dotplot_target_genes.png      mean expression + % expressing
##   violin_program_scores.png     hypoxia / ferroptosis module scores
##   gene_expression_by_celltype.csv
##   pseudobulk_by_sample.csv
##   wilcox_results.csv
##
## Install once (takes ~10-20 min):
##   install.packages(c("Seurat","SeuratObject","ggplot2","patchwork","dplyr"))
###############################################################################

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
  library(dplyr)
  library(Matrix)
})

## ------------------------------ parameters --------------------------------
DATA_DIR  <- "D:/CHOL_Acidosis_Study/data/scRNA"
OUT_DIR   <- "D:/CHOL_Acidosis_Study/results/scrna_validation"
HIF_FILE  <- "D:/CHOL_Acidosis_Study/data/gene_sets/hypoxia_genes.txt"
FER_FILE  <- "D:/CHOL_Acidosis_Study/results/ferroptosis_core_genes_v2.txt"

USE_H5          <- FALSE   # TRUE if you downloaded *.h5 files instead of folders
MIN_FEATURES    <- 200
MAX_FEATURES    <- 6000
MAX_PERCENT_MT  <- 20
DIMS            <- 1:20
RESOLUTION      <- 0.5

TARGET_GENES <- c("HIF1A", "GPX4", "SLC7A11", "CD274", "NT5E")

MARKERS <- list(
  `Epithelial/tumor` = c("EPCAM", "KRT19", "KRT7", "KRT18", "SOX9"),
  CAF                = c("COL1A1", "COL1A2", "ACTA2", "FAP", "PDGFRB", "DCN"),
  Myeloid            = c("CD68", "CD14", "LYZ", "ITGAX", "C1QA"),
  `T/NK`             = c("CD3D", "CD3E", "CD8A", "NKG7"),
  Endothelial        = c("PECAM1", "VWF", "KDR"),
  `B/plasma`         = c("MS4A1", "MZB1", "IGHG1")
)

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

## ------------------------------ load data ---------------------------------
if (USE_H5) {
  h5_files <- list.files(DATA_DIR, pattern = "\\.h5$", full.names = TRUE, recursive = TRUE)
  stopifnot(length(h5_files) > 0)
  objs <- lapply(h5_files, function(f) {
    CreateSeuratObject(Read10X_h5(f), project = basename(f),
                       min.cells = 3, min.features = MIN_FEATURES)
  })
} else {
  sample_dirs <- list.dirs(DATA_DIR, recursive = FALSE)
  sample_dirs <- sample_dirs[!grepl("^_", basename(sample_dirs))]
  stopifnot(length(sample_dirs) > 0)
  objs <- lapply(sample_dirs, function(d) {
    CreateSeuratObject(Read10X(d), project = basename(d),
                       min.cells = 3, min.features = MIN_FEATURES)
  })
}
names(objs) <- vapply(objs, function(x) unique(x$orig.ident)[1], character(1))

obj <- if (length(objs) == 1) objs[[1]] else merge(objs[[1]], objs[-1])
obj$sample <- obj$orig.ident

## ------------------------------ QC ----------------------------------------
obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")

p_qc_before <- VlnPlot(obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
                       ncol = 3, pt.size = 0)

obj <- subset(obj, subset = nFeature_RNA > MIN_FEATURES &
                             nFeature_RNA < MAX_FEATURES &
                             percent.mt < MAX_PERCENT_MT)

p_qc_after <- VlnPlot(obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
                      ncol = 3, pt.size = 0)

ggsave(file.path(OUT_DIR, "qc_violin.png"),
       (p_qc_before / p_qc_after) + plot_annotation(title = "QC before / after filtering"),
       width = 11, height = 6, dpi = 300)

## ------------------------------ clustering --------------------------------
obj <- NormalizeData(obj, verbose = FALSE)
obj <- FindVariableFeatures(obj, nfeatures = 2000, verbose = FALSE)
obj <- ScaleData(obj, verbose = FALSE)
obj <- RunPCA(obj, npcs = max(DIMS), verbose = FALSE)
obj <- FindNeighbors(obj, dims = DIMS, verbose = FALSE)
obj <- FindClusters(obj, resolution = RESOLUTION, verbose = FALSE)
obj <- RunUMAP(obj, dims = DIMS, verbose = FALSE)

## ------------------------------ annotation --------------------------------
## Score each compartment from its canonical markers, then assign each cluster
## to the compartment with the highest mean score. Inspect dotplot_markers.png
## and override labels manually if a cluster looks misassigned.
for (ct in names(MARKERS)) {
  genes <- intersect(MARKERS[[ct]], rownames(obj))
  obj <- AddModuleScore(obj, features = list(genes), name = paste0("score_", ct))
}
score_cols <- paste0("score_", names(MARKERS))
cluster_scores <- AverageExpression(obj, features = score_cols, group.by = "seurat_clusters",
                                    assays = "RNA")$RNA
cluster_scores <- scale(t(cluster_scores))          # z-score per compartment
assign <- setNames(names(MARKERS)[max.col(cluster_scores, ties.method = "first")],
                   rownames(cluster_scores))
obj$celltype <- factor(assign[as.character(obj$seurat_clusters)], levels = names(MARKERS))

p_umap <- DimPlot(obj, group.by = "celltype", label = TRUE, repel = TRUE)
ggsave(file.path(OUT_DIR, "umap_celltypes.png"), p_umap, width = 8, height = 6, dpi = 300)

marker_genes <- intersect(unique(unlist(MARKERS)), rownames(obj))
p_markers <- DotPlot(obj, features = marker_genes, group.by = "celltype") +
  RotatedAxis()
ggsave(file.path(OUT_DIR, "dotplot_markers.png"), p_markers, width = 12, height = 5, dpi = 300)

## ------------------------------ program scores ----------------------------
hif_genes <- intersect(readLines(HIF_FILE, warn = FALSE), rownames(obj))
fer_genes <- intersect(readLines(FER_FILE, warn = FALSE), rownames(obj))

obj <- AddModuleScore(obj, features = list(hif_genes), name = "HypoxiaScore")
obj <- AddModuleScore(obj, features = list(fer_genes), name = "FerroptosisScore")

p_scores <- VlnPlot(obj, features = c("HypoxiaScore1", "FerroptosisScore1"),
                    group.by = "celltype", pt.size = 0, ncol = 2)
ggsave(file.path(OUT_DIR, "violin_program_scores.png"), p_scores,
       width = 12, height = 5, dpi = 300)

## ------------------------------ target genes ------------------------------
present <- intersect(TARGET_GENES, rownames(obj))
missing <- setdiff(TARGET_GENES, present)
if (length(missing)) message("genes absent from matrix: ", paste(missing, collapse = ", "))

p_target <- VlnPlot(obj, features = present, group.by = "celltype",
                    pt.size = 0, ncol = 3)
ggsave(file.path(OUT_DIR, "violin_target_genes.png"), p_target,
       width = 14, height = 8, dpi = 300)

p_dot <- DotPlot(obj, features = present, group.by = "celltype",
                 cols = c("lightgrey", "darkred")) + RotatedAxis()
ggsave(file.path(OUT_DIR, "dotplot_target_genes.png"), p_dot,
       width = 8, height = 5, dpi = 300)

## ------------------------------ per-cell-type table ----------------------
expr <- GetAssayData(obj, layer = "data")[present, , drop = FALSE]
celltypes <- levels(obj$celltype)

by_celltype <- do.call(rbind, lapply(celltypes, function(ct) {
  cells <- colnames(obj)[obj$celltype == ct]
  sub <- expr[, cells, drop = FALSE]
  data.frame(
    celltype = ct,
    n_cells = length(cells),
    gene = present,
    mean_expression = round(Matrix::rowMeans(sub), 4),
    pct_expressing = round(Matrix::rowMeans(sub > 0) * 100, 2),
    row.names = NULL
  )
}))
write.csv(by_celltype, file.path(OUT_DIR, "gene_expression_by_celltype.csv"), row.names = FALSE)

## ------------------------------ pseudobulk (sample level) ------------------
## Group comparisons should not treat cells as independent replicates, so we
## also aggregate to sample x celltype means for descriptive statistics.
pb <- AverageExpression(obj, features = present, group.by = c("sample", "celltype"),
                        assays = "RNA")$RNA
write.csv(as.data.frame(pb), file.path(OUT_DIR, "pseudobulk_by_sample.csv"))

## ------------------------------ Wilcoxon tests ----------------------------
## Tumour/epithelial vs CAF and vs myeloid, per gene (cell-level, exploratory).
res <- list()
for (g in present) {
  for (ref in c("CAF", "Myeloid")) {
    if (!all(c("Epithelial/tumor", ref) %in% celltypes)) next
    a <- FetchData(obj, vars = g, cells = colnames(obj)[obj$celltype == "Epithelial/tumor"])[[1]]
    b <- FetchData(obj, vars = g, cells = colnames(obj)[obj$celltype == ref])[[1]]
    wt <- wilcox.test(a, b)
    res[[length(res) + 1]] <- data.frame(
      gene = g, comparison = paste0("Epithelial/tumor vs ", ref),
      median_epithelial = median(a), median_reference = median(b),
      p_value = signif(wt$p.value, 3)
    )
  }
}
res_df <- do.call(rbind, res)
res_df$p_adj_BH <- signif(p.adjust(res_df$p_value, method = "BH"), 3)
write.csv(res_df, file.path(OUT_DIR, "wilcox_results.csv"), row.names = FALSE)

message("Done. Outputs written to ", OUT_DIR)
