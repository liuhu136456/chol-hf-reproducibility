## Figure: patient- and dataset-resolved single-cell descriptive figures
## Date: 2026-12-02
## Target: Immunobiology
## Dimensions: 7.0 inches wide; 600 dpi PNG plus vector PDF
## Key message: localize target genes and program scores descriptively while
## retaining lineage-level labels and restricting GSE201425 to immune cells.

set.seed(42)

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- sub("^--file=", "", script_arg[[1]])
analysis_dir <- normalizePath(dirname(script_path), winslash = "/", mustWork = TRUE)
revision_root <- dirname(analysis_dir)
manuscript_root <- dirname(revision_root)
project_root <- dirname(manuscript_root)
scanpy_root <- file.path(project_root, "results", "scrna_validation_scanpy")
e6_dir <- file.path(analysis_dir, "e6_single_cell")
output_dir <- file.path(e6_dir, "main_figures")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

path_order <- c("HIF1A", "GPX4", "SLC7A11", "CD274", "NT5E")
all_compartments <- c(
  "Epithelial",
  "Fibroblast/CAF-like",
  "Myeloid",
  "Endothelial",
  "T/NK",
  "B/plasma"
)
compartment_colors <- c(
  "Epithelial" = "#0072B2",
  "Fibroblast/CAF-like" = "#E69F00",
  "Myeloid" = "#009E73",
  "Endothelial" = "#56B4E9",
  "T/NK" = "#CC79A7",
  "B/plasma" = "#D55E00"
)
score_colors <- c("#0072B2", "#E69F00")

normalise_labels <- function(labels) {
  labels <- gsub("Epithelial/tumour", "Epithelial", labels, fixed = TRUE)
  labels <- gsub("CAF", "Fibroblast/CAF-like", labels, fixed = TRUE)
  labels
}

read_matrix <- function(path, compartments) {
  value <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  rownames(value) <- normalise_labels(value[[1]])
  value <- value[, -1, drop = FALSE]
  value <- value[compartments, path_order, drop = FALSE]
  value[] <- lapply(value, as.numeric)
  value
}

draw_panel_label <- function(label) {
  mtext(label, side = 3, adj = 0, line = 1.1, font = 2, cex = 0.9)
}

draw_umap <- function() {
  dat <- read.csv(
    file.path(e6_dir, "GSE138709_umap_celltypes.csv"),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  par(mar = c(3.2, 3.3, 3.2, 0.8), mgp = c(1.8, 0.5, 0))
  plot(
    dat$UMAP1,
    dat$UMAP2,
    type = "n",
    xlab = "UMAP 1",
    ylab = "UMAP 2",
    axes = FALSE,
    frame.plot = FALSE
  )
  for (compartment in all_compartments) {
    idx <- dat$celltype == compartment
    points(
      dat$UMAP1[idx],
      dat$UMAP2[idx],
      pch = 16,
      cex = 0.22,
      col = grDevices::adjustcolor(compartment_colors[[compartment]], alpha.f = 0.58)
    )
  }
  legend(
    "topright",
    legend = c("Epi", "Fib/CAF", "Mye", "Endo", "T/NK", "B/Pl"),
    pt.cex = 0.7,
    col = unname(compartment_colors[all_compartments]),
    pch = 16,
    bty = "n",
    cex = 0.58
  )
  draw_panel_label("A")
}

draw_dotplot <- function(mean_matrix, pct_matrix, compartments, label) {
  relative <- mean_matrix
  for (gene in path_order) {
    values <- mean_matrix[[gene]]
    span <- max(values, na.rm = TRUE) - min(values, na.rm = TRUE)
    relative[[gene]] <- if (span > 0) (values - min(values, na.rm = TRUE)) / span else 0.5
  }
  par(mar = c(4.7, 7.6, 3.2, 4.0), mgp = c(1.7, 0.5, 0))
  plot.new()
  plot.window(
    xlim = c(0.5, length(path_order) + 0.5),
    ylim = c(0.5, length(compartments) + 0.5)
  )
  palette <- colorRampPalette(c("#F7FBFF", "#9ECAE1", "#2171B5", "#08306B"))(100)
  for (row_index in seq_along(compartments)) {
    compartment <- compartments[row_index]
    y <- length(compartments) - row_index + 1
    for (column_index in seq_along(path_order)) {
      gene <- path_order[column_index]
      value <- relative[compartment, gene]
      pct <- pct_matrix[compartment, gene]
      color_index <- max(1, min(100, round(value * 99) + 1))
      symbols(
        column_index,
        y,
        circles = 0.10 + sqrt(max(pct, 0) / 100) * 0.25,
        inches = FALSE,
        add = TRUE,
        bg = palette[color_index],
        fg = "#334155",
        lwd = 0.6
      )
    }
    mtext(compartment, side = 2, at = y, las = 1, line = 0.8, cex = 0.64)
  }
  axis(1, at = seq_along(path_order), labels = path_order, tick = FALSE, line = -0.6, cex.axis = 0.65)
  legend(
    "right",
    inset = c(-0.29, 0),
    xpd = TRUE,
    title = "Positive (%)",
    legend = c("1", "5", "25", "75"),
    pch = 21,
    pt.bg = "#9ECAE1",
    pt.cex = 0.10 + sqrt(c(1, 5, 25, 75) / 100) * 0.25,
    bty = "n",
    cex = 0.55
  )
  draw_panel_label(label)
}

draw_score_box <- function(celltype, score, compartments, label) {
  values <- lapply(
    compartments,
    function(compartment) celltype[[score]][celltype$celltype == compartment]
  )
  names(values) <- compartments
  par(mar = c(5.1, 3.4, 3.2, 0.8), mgp = c(1.7, 0.5, 0))
  boxplot(
    values,
    outline = FALSE,
    las = 2,
    col = grDevices::adjustcolor(score_colors[[ifelse(score == "HypoxiaScore", 1, 2)]], alpha.f = 0.72),
    border = "#334155",
    cex.axis = 0.56,
    ylab = ifelse(score == "HypoxiaScore", "Hypoxia score", "Ferroptosis score"),
    xlab = ""
  )
  draw_panel_label(label)
}

render_dot_scores <- function(dataset, compartments, output_stem) {
  mean_matrix <- read_matrix(
    file.path(scanpy_root, dataset, "mean_expression_matrix.csv"),
    compartments
  )
  pct_matrix <- read_matrix(
    file.path(scanpy_root, dataset, "pct_expressing_matrix.csv"),
    compartments
  )
  metadata <- read.csv(
    file.path(scanpy_root, dataset, "cell_metadata.csv"),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  metadata$celltype <- normalise_labels(metadata$celltype)
  metadata <- metadata[metadata$celltype %in% compartments, , drop = FALSE]

  width <- 7
  height <- 7.6
  for (kind in c("pdf", "png")) {
    target <- file.path(output_dir, paste0(output_stem, ".", kind))
    if (kind == "pdf") {
      pdf(target, width = width, height = height)
    } else {
      png(target, width = width * 600, height = height * 600, res = 600.1)
    }
    layout(matrix(c(1, 1, 2, 3), nrow = 2, byrow = TRUE), heights = c(1.2, 1))
    draw_dotplot(mean_matrix, pct_matrix, compartments, "A")
    draw_score_box(metadata, "HypoxiaScore", compartments, "B")
    draw_score_box(metadata, "FerroptosisScore", compartments, "C")
    dev.off()
  }
}

render_gse138709 <- function() {
  mean_matrix <- read_matrix(
    file.path(scanpy_root, "GSE138709", "mean_expression_matrix.csv"),
    all_compartments
  )
  pct_matrix <- read_matrix(
    file.path(scanpy_root, "GSE138709", "pct_expressing_matrix.csv"),
    all_compartments
  )
  metadata <- read.csv(
    file.path(scanpy_root, "GSE138709", "cell_metadata.csv"),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  metadata$celltype <- normalise_labels(metadata$celltype)

  width <- 7
  height <- 9.0
  for (kind in c("pdf", "png")) {
    target <- file.path(output_dir, paste0("Figure_8_corrected.", kind))
    if (kind == "pdf") {
      pdf(target, width = width, height = height)
    } else {
      png(target, width = width * 600, height = height * 600, res = 600.1)
    }
    layout(
      matrix(c(1, 1, 2, 2, 3, 4), nrow = 3, byrow = TRUE),
      heights = c(1.0, 1.05, 1.0)
    )
    draw_umap()
    draw_dotplot(mean_matrix, pct_matrix, all_compartments, "B")
    draw_score_box(metadata, "HypoxiaScore", all_compartments, "C")
    draw_score_box(metadata, "FerroptosisScore", all_compartments, "D")
    dev.off()
  }
}

render_gse138709()
render_dot_scores(
  "GSE181878",
  all_compartments,
  "Figure_9_corrected"
)
render_dot_scores(
  "GSE201425",
  c("Myeloid", "T/NK", "B/plasma"),
  "Figure_10_corrected"
)

message("Corrected single-cell figures written to ", output_dir)
