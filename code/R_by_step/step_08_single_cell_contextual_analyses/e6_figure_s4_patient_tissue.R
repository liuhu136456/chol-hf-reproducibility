## Figure: patient- and tissue-resolved audit of GSE138709
## Date: 2026-12-02
## Target: Immunobiology
## Dimensions: 7.0 x 8.8 inches at 600 DPI
## Key message: tumor and adjacent tissue must remain separate, and only
## four tumor-bearing patients support tumor-compartment descriptions.

set.seed(42)

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- sub("^--file=", "", script_arg[[1]])
analysis_dir <- normalizePath(dirname(script_path), winslash = "/", mustWork = TRUE)
data_dir <- file.path(analysis_dir, "e6_single_cell")
plot_dir <- file.path(data_dir, "figure_s4")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

means <- read.csv(
  file.path(data_dir, "GSE138709_patient_tissue_compartment_means.csv"),
  check.names = FALSE,
  stringsAsFactors = FALSE
)
means$inference_eligible <- as.logical(means$inference_eligible)
manifest <- read.csv(
  file.path(data_dir, "E6_single_cell_library_manifest.csv"),
  check.names = FALSE,
  stringsAsFactors = FALSE
)
composition <- read.csv(
  file.path(data_dir, "GSE138709_patient_tissue_composition.csv"),
  check.names = FALSE,
  stringsAsFactors = FALSE
)
umap_data <- read.csv(
  file.path(data_dir, "GSE138709_umap_celltypes.csv"),
  check.names = FALSE,
  stringsAsFactors = FALSE
)

compartment_order <- c(
  "Epithelial",
  "Fibroblast/CAF-like",
  "Myeloid",
  "Endothelial",
  "T/NK",
  "B/plasma"
)
compartment_short <- c(
  "Epi",
  "Fib/CAF",
  "Mye",
  "Endo",
  "T/NK",
  "B/Pl"
)
compartment_colors <- c(
  "#0072B2",
  "#E69F00",
  "#009E73",
  "#56B4E9",
  "#CC79A7",
  "#D55E00"
)
names(compartment_colors) <- compartment_order

patient_order <- c("ICC_18", "ICC_20", "ICC_23", "ICC_24")
patient_colors <- c(
  ICC_18 = "#E69F00",
  ICC_20 = "#56B4E9",
  ICC_23 = "#009E73",
  ICC_24 = "#CC79A7"
)
patient_pch <- c(
  ICC_18 = 16,
  ICC_20 = 15,
  ICC_23 = 17,
  ICC_24 = 18
)
patient_jitter <- c(
  ICC_18 = -0.18,
  ICC_20 = -0.06,
  ICC_23 = 0.06,
  ICC_24 = 0.18
)

genes <- c("HIF1A", "GPX4", "SLC7A11", "CD274", "NT5E")

plot_umap <- function() {
  par(mar = c(2.8, 3.0, 2.3, 0.8), mgp = c(1.8, 0.5, 0))
  plot(
    umap_data$UMAP1,
    umap_data$UMAP2,
    type = "n",
    xlab = "UMAP 1",
    ylab = "UMAP 2",
    axes = FALSE,
    frame.plot = FALSE,
    main = "A  Lineage-level compartments",
    adj = 0,
    cex.main = 0.9,
    font.main = 2
  )
  for (index in seq_along(compartment_order)) {
    compartment <- compartment_order[index]
    rows <- umap_data$celltype == compartment
    points(
      umap_data$UMAP1[rows],
      umap_data$UMAP2[rows],
      pch = 16,
      cex = 0.16,
      col = grDevices::adjustcolor(
        compartment_colors[[compartment]],
        alpha.f = 0.55
      )
    )
    if (any(rows)) {
      label_x <- median(umap_data$UMAP1[rows])
      label_y <- median(umap_data$UMAP2[rows])
      text(
        label_x,
        label_y,
        compartment_short[index],
        cex = 0.54,
        font = 2,
        col = "black"
      )
    }
  }
}

plot_library_map <- function() {
  par(mar = c(0.2, 0.3, 2.3, 0.1))
  plot.new()
  plot.window(xlim = c(0, 1), ylim = c(0, 1))
  title("B  Patient and library structure", adj = 0, cex.main = 0.9, font.main = 2)
  text(0.46, 0.88, "Adjacent", cex = 0.72, font = 2)
  text(0.77, 0.88, "Tumor", cex = 0.72, font = 2)
  segments(0.00, 0.84, 0.98, 0.84, col = "#B7C3D0", lwd = 0.8)
  patients <- c(patient_order, "ICC_25")
  for (index in seq_along(patients)) {
    patient <- patients[index]
    y <- 0.76 - (index - 1) * 0.125
    color <- ifelse(patient %in% names(patient_colors), patient_colors[[patient]], "#777777")
    pch <- ifelse(patient %in% names(patient_pch), patient_pch[[patient]], 1)
    points(0.02, y, pch = pch, cex = 0.9, col = color)
    text(0.08, y, patient, adj = 0, cex = 0.65)
    cohort <- manifest[
      manifest$dataset == "GSE138709" & manifest$patient_id == patient,
      ,
      drop = FALSE
    ]
    for (item in list(
      list(tissue = "Adjacent", x = 0.49),
      list(tissue = "Tumor", x = 0.78)
    )) {
      selected <- cohort[cohort$tissue == item$tissue, , drop = FALSE]
      label <- if (nrow(selected) == 0L) {
        "not available"
      } else {
        sprintf(
          "%d librar%s / %s cells",
          nrow(selected),
          ifelse(nrow(selected) == 1L, "y", "ies"),
          format(sum(selected$n_cells_post_qc), big.mark = ",")
        )
      }
      text(
        item$x,
        y,
        label,
        adj = 0,
        cex = 0.59,
        col = if (nrow(selected)) "black" else "#777777"
      )
    }
  }
  text(
    0,
    0.11,
    "Five patients; four tumor-bearing; two paired tumor-adjacent.",
    adj = 0,
    cex = 0.56
  )
  text(
    0,
    0.03,
    "Panels D-H use tumor tissue only; ICC_24 aggregates two libraries.",
    adj = 0,
    cex = 0.56
  )
}

plot_composition <- function() {
  tumor <- composition[composition$tissue == "Tumor", , drop = FALSE]
  counts <- matrix(
    0,
    nrow = length(patient_order),
    ncol = length(compartment_order),
    dimnames = list(patient_order, compartment_order)
  )
  for (patient in patient_order) {
    for (compartment in compartment_order) {
      selected <- tumor[
        tumor$patient_id == patient & tumor$celltype == compartment,
        "n_cells"
      ]
      counts[patient, compartment] <- if (length(selected)) selected[1] else 0
    }
  }
  proportions <- counts / rowSums(counts)
  par(mar = c(2.4, 3.2, 2.8, 0.8), mgp = c(1.8, 0.5, 0))
  barplot(
    t(proportions * 100),
    col = compartment_colors,
    border = "white",
    axes = FALSE,
    names.arg = patient_order,
    ylab = "",
    xlab = "",
    main = "C  Cell composition in tumor tissue",
    adj = 0,
    cex.main = 0.9,
    font.main = 2,
    cex.names = 0.72
  )
  axis(2, at = seq(0, 100, 25), labels = paste0(seq(0, 100, 25), "%"), las = 1, cex.axis = 0.7)
  mtext("Cells (%)", side = 2, line = 2.1, cex = 0.72)
  legend(
    "top",
    inset = c(0, -0.18),
    legend = compartment_short,
    fill = compartment_colors,
    border = NA,
    horiz = TRUE,
    bty = "n",
    cex = 0.58,
    xpd = TRUE
  )
}

plot_gene_panel <- function(gene, letter) {
  tumor <- means[
    means$tissue == "Tumor" & means$inference_eligible,
    ,
    drop = FALSE
  ]
  values <- lapply(
    compartment_order,
    function(compartment) {
      selected <- tumor[tumor$celltype == compartment, , drop = FALSE]
      list(rows = selected, values = selected[[gene]])
    }
  )
  all_values <- unlist(lapply(values, `[[`, "values"), use.names = FALSE)
  y_range <- range(all_values, finite = TRUE)
  pad <- max(diff(y_range) * 0.12, 0.01)
  y_limits <- c(max(0, y_range[1] - pad), y_range[2] + pad)
  par(mar = c(3.7, 3.8, 2.2, 0.7), mgp = c(1.9, 0.55, 0))
  plot(
    NA,
    xlim = c(0.45, length(compartment_order) + 0.55),
    ylim = y_limits,
    axes = FALSE,
    frame.plot = TRUE,
    xlab = "",
    ylab = "",
    main = paste(letter, gene),
    adj = 0,
    cex.main = 0.9,
    font.main = 2
  )
  n_labels <- character(length(compartment_order))
  for (compartment_index in seq_along(compartment_order)) {
    item <- values[[compartment_index]]
    rows <- item$rows
    n_labels[compartment_index] <- paste0(
      compartment_short[compartment_index],
      "\nn=", nrow(rows)
    )
    if (nrow(rows) == 0L) {
      next
    }
    for (row_index in seq_len(nrow(rows))) {
      patient <- rows$patient_id[row_index]
      points(
        compartment_index + patient_jitter[[patient]],
        rows[[gene]][row_index],
        pch = patient_pch[[patient]],
        cex = 0.72,
        col = patient_colors[[patient]],
        lwd = 0.6
      )
    }
    segments(
      compartment_index - 0.24,
      median(item$values),
      compartment_index + 0.24,
      median(item$values),
      col = "#222222",
      lwd = 1.1
    )
  }
  axis(1, at = seq_along(compartment_order), labels = n_labels, cex.axis = 0.63, padj = 0.35)
  axis(2, las = 1, cex.axis = 0.68)
  mtext("Mean log-normalized\nexpression", side = 2, line = 2.6, cex = 0.68)
}

draw_figure <- function() {
  layout(
    matrix(c(1, 2, 3, 3, 4, 5, 6, 7, 8, 8), nrow = 5, byrow = TRUE),
    heights = c(1.15, 0.8, 1.0, 1.0, 0.92)
  )
  plot_umap()
  plot_library_map()
  plot_composition()
  for (index in seq_along(genes)) {
    plot_gene_panel(genes[index], LETTERS[index + 3])
  }
}

png_file <- file.path(
  plot_dir,
  "Figure_S4_patient_tissue_resolved.png"
)
pdf_file <- file.path(
  plot_dir,
  "Figure_S4_patient_tissue_resolved.pdf"
)

grDevices::png(
  filename = png_file,
  width = round(7 * 602),
  height = round(8.8 * 602),
  res = 602,
  type = "cairo",
  family = "sans",
  bg = "white"
)
par(oma = c(0, 0, 0, 0), family = "sans")
draw_figure()
dev.off()

grDevices::cairo_pdf(
  filename = pdf_file,
  width = 7,
  height = 8.8,
  family = "sans"
)
par(oma = c(0, 0, 0, 0), family = "sans")
draw_figure()
dev.off()

cat(png_file, "\n")
cat(pdf_file, "\n")
