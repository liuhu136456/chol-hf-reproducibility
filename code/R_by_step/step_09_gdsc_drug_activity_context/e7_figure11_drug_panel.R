## Figure: corrected Figure 11 drug-sensitivity context panel
## Date: 2026-12-02
## Target: Immunobiology
## Dimensions: 7.0 x 6.2 inches at 600 DPI
## Key message: GDSC data describe a mixed biliary-tract cancer cell-line panel;
## these data do not support HF-specific treatment recommendations.

set.seed(42)

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- sub("^--file=", "", script_arg[[1]])
analysis_dir <- normalizePath(dirname(script_path), winslash = "/", mustWork = TRUE)
revision_root <- dirname(analysis_dir)
manuscript_root <- dirname(revision_root)
project_root <- dirname(manuscript_root)
output_dir <- file.path(analysis_dir, "e7_drug_panel")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

matrix_path <- file.path(
  project_root,
  "results",
  "step7",
  "step7_2_cca_aac_matrix.csv"
)
summary_path <- file.path(
  project_root,
  "results",
  "step7",
  "step7_2_cca_drug_summary.csv"
)
cell_info_path <- file.path(project_root, "data", "gdsc_cell_info.csv")

aac_matrix <- read.csv(
  matrix_path,
  check.names = FALSE,
  stringsAsFactors = FALSE
)
drug_summary <- read.csv(
  summary_path,
  check.names = FALSE,
  stringsAsFactors = FALSE
)
cell_info <- read.csv(
  cell_info_path,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  fileEncoding = "UTF-8-BOM"
)

line_order <- c("EGI-1", "ETK-1", "HuCC-T1", "TGBC1TKB", "TGBC24TKB")
metadata_name <- c(
  "EGI-1" = "EGI-1",
  "ETK-1" = "ETK-1",
  "HuCC-T1" = "HuCCT1",
  "TGBC1TKB" = "TGBC1TKB",
  "TGBC24TKB" = "TGBC24TKB"
)
disease_group <- c(
  "EGI-1" = "Cholangiocarcinoma",
  "ETK-1" = "Cholangiocarcinoma",
  "HuCC-T1" = "Cholangiocarcinoma",
  "TGBC1TKB" = "Gallbladder carcinoma",
  "TGBC24TKB" = "Gallbladder carcinoma"
)

annotation_rows <- lapply(line_order, function(line) {
  source_index <- which(
    !is.na(cell_info[[1]]) &
      cell_info[[1]] == metadata_name[[line]]
  )
  if (length(source_index) != 1L) {
    stop(paste("Expected one GDSC record for", line))
  }
  source_row <- cell_info[source_index, , drop = FALSE]
  data.frame(
    display_name = line,
    gdsc_name = metadata_name[[line]],
    disease_group = disease_group[[line]],
    disease_detail = source_row$Cellosaurus.Disease.Type,
    cellosaurus_id = source_row$Cellosaurus.Accession.id,
    source_note = ifelse(
      line %in% c("TGBC1TKB", "TGBC24TKB"),
      "Gallbladder carcinoma line; not a cholangiocarcinoma line.",
      "Biliary-tract cholangiocarcinoma line."
    ),
    stringsAsFactors = FALSE
  )
})
annotation <- do.call(rbind, annotation_rows)
write.csv(
  annotation,
  file.path(output_dir, "E7_cell_line_annotation.csv"),
  row.names = FALSE
)

matrix <- as.matrix(aac_matrix[, line_order, drop = FALSE])
rownames(matrix) <- aac_matrix$drugid

top8 <- drug_summary[
  order(drug_summary$median_AAC, decreasing = TRUE),
  ,
  drop = FALSE
][1:8, , drop = FALSE]

category_colors <- c(
  Chemotherapy = "#0072B2",
  EGFR_inhibitor = "#56B4E9",
  MEK_ERK_inhibitor = "#009E73",
  PI3K_AKT_mTOR = "#E69F00",
  Ferroptosis_multikinase = "#D55E00"
)
disease_colors <- c(
  "Cholangiocarcinoma" = "#56B4E9",
  "Gallbladder carcinoma" = "#E69F00"
)

draw_heatmap <- function() {
  par(mar = c(5.5, 8.2, 3.4, 0.7), mgp = c(1.8, 0.5, 0))
  n_rows <- nrow(matrix)
  n_cols <- ncol(matrix)
  plot.new()
  plot.window(xlim = c(0, n_cols + 0.25), ylim = c(0.4, n_rows + 0.6))
  pal <- colorRampPalette(c("#F7FBFF", "#9ECAE1", "#2171B5", "#08306B"))(6)
  for (row_index in seq_len(n_rows)) {
    for (column_index in seq_len(n_cols)) {
      value <- matrix[row_index, column_index]
      color_index <- max(1, min(6, as.integer(round(value)) + 1L))
      rect(
        column_index - 0.9,
        row_index - 0.4,
        column_index - 0.1,
        row_index + 0.4,
        col = pal[color_index],
        border = "white",
        lwd = 0.6
      )
      text(
        column_index - 0.5,
        row_index,
        value,
        cex = 0.56,
        col = if (value >= 4) "white" else "black"
      )
    }
    text(
      -0.08,
      row_index,
      rownames(matrix)[row_index],
      cex = 0.58,
      adj = 1,
      xpd = NA
    )
  }
  for (column_index in seq_along(line_order)) {
    line <- line_order[column_index]
    text(
      column_index - 0.5,
      n_rows + 0.58,
      line,
      cex = 0.56,
      adj = c(0.5, 0),
      srt = 35
    )
    rect(
      column_index - 0.88,
      n_rows + 0.16,
      column_index - 0.12,
      n_rows + 0.42,
      col = disease_colors[[disease_group[[line]]]],
      border = NA
    )
  }
  mtext("A", side = 3, adj = 0.01, line = 1.1, font = 2, cex = 1.0)
  mtext(
    "AAC score bins in a mixed biliary-tract cancer panel",
    side = 3,
    adj = 0.99,
    line = 1.1,
    cex = 0.58
  )
}

draw_bars <- function() {
  par(mar = c(4.5, 7.5, 3.4, 2.5), mgp = c(1.8, 0.55, 0))
  values <- rev(top8$median_AAC)
  labels <- rev(top8$drugid)
  colors <- category_colors[rev(top8$category)]
  bar_positions <- barplot(
    values,
    horiz = TRUE,
    names.arg = labels,
    col = colors,
    border = NA,
    las = 1,
    xlim = c(0, max(values) * 1.18),
    xlab = "Median AAC (higher indicates greater in vitro activity)",
    cex.names = 0.66,
    cex.lab = 0.66,
    cex.axis = 0.64
  )
  text(
    values,
    bar_positions,
    sprintf("%.2f", values),
    pos = 4,
    cex = 0.58,
    xpd = NA
  )
  mtext("B", side = 3, adj = 0.01, line = 1.1, font = 2, cex = 1.0)
  mtext(
    "Top drugs by median AAC",
    side = 3,
    adj = 0.99,
    line = 1.1,
    cex = 0.58
  )
}

draw_figure <- function() {
  layout(matrix(c(1, 2), nrow = 1), widths = c(1.15, 1.0))
  par(oma = c(0.2, 0.2, 1.3, 0.2), family = "sans")
  draw_heatmap()
  draw_bars()
  mtext(
    paste0(
      "Mixed panel: 3 cholangiocarcinoma and 2 gallbladder carcinoma lines. ",
      "Blue strip, cholangiocarcinoma; orange strip, gallbladder carcinoma."
    ),
    side = 3,
    outer = TRUE,
    line = 0.2,
    cex = 0.58
  )
}

png_file <- file.path(output_dir, "Figure_11_corrected.png")
pdf_file <- file.path(output_dir, "Figure_11_corrected.pdf")

grDevices::png(
  filename = png_file,
  width = round(7.0 * 602),
  height = round(6.2 * 602),
  res = 602,
  type = "cairo",
  family = "sans",
  bg = "white"
)
draw_figure()
dev.off()

grDevices::cairo_pdf(
  filename = pdf_file,
  width = 7.0,
  height = 6.2,
  family = "sans"
)
draw_figure()
dev.off()

caption <- paste0(
  "Figure 11. Descriptive GDSC drug-activity context. (A) AAC score bins ",
  "(0-5) for 21 drugs across five cell lines. The panel comprises three ",
  "cholangiocarcinoma lines (EGI-1, ETK-1 and HuCC-T1) and two gallbladder ",
  "carcinoma lines (TGBC1TKB and TGBC24TKB). (B) Top eight drugs ranked by ",
  "median AAC. Higher AAC indicates greater in vitro drug activity, not ",
  "patient response. These descriptive cell-line data were not linked ",
  "quantitatively to the hypoxia-ferroptosis score and do not support ",
  "HF-specific treatment selection. AAC, area above the dose-response curve; ",
  "GDSC, Genomics of Drug Sensitivity in Cancer."
)
writeLines(caption, file.path(output_dir, "Figure_11_caption.md"))

writeLines(
  c(
    "# Analysis Outputs",
    "",
    "Generated: 2026-12-02",
    "Study type: descriptive GDSC cell-line audit",
    "",
    "## Tables",
    "- `E7_cell_line_annotation.csv` - verified disease origin for five lines",
    "",
    "## Figures",
    "- `Figure_11_corrected.pdf` - two-panel vector figure",
    "- `Figure_11_corrected.png` - 600-dpi raster figure",
    "- `Figure_11_caption.md` - revised caption",
    "",
    "## Script",
    "- `../e7_figure11_drug_panel.R` - reproducible figure code"
  ),
  file.path(output_dir, "_analysis_outputs.md")
)

print(annotation, row.names = FALSE)
cat("\n", caption, "\n")
