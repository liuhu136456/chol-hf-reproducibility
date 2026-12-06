## Figure: HS-FS co-variation with individual-level joint-high quadrants
## Date: 2026-10-28
## Random seed: 42
## R: 4.6.1

set.seed(42)

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- sub("^--file=", "", script_arg[[1]])
base_dir <- normalizePath(dirname(script_path), winslash = "/", mustWork = TRUE)
results_dir <- "D:/CHOL_Acidosis_Study/results/step2"

scores <- read.csv(
  file.path(results_dir, "step2_all_cohorts_ssgsea_scores_3cohorts.csv"),
  check.names = FALSE,
  stringsAsFactors = FALSE
)
correlation <- read.csv(
  file.path(results_dir, "step2_correlation_summary_3cohorts.csv"),
  check.names = FALSE,
  stringsAsFactors = FALSE
)
kegg <- read.csv(
  file.path(results_dir, "step2_sensitivity_kegg42_summary.csv"),
  check.names = FALSE,
  stringsAsFactors = FALSE
)

cohort_keys <- c("ICGC", "EMTAB", "TCGA")
cohort_labels <- c(
  ICGC = "ICGC (n = 118)",
  EMTAB = "E-MTAB-6389 (n = 78)",
  TCGA = "TCGA-CHOL (n = 35)"
)
col_high <- "#D55E00"
col_other <- "#0072B2"

draw_scatter_panel <- function(cohort, panel_letter) {
  dat <- scores[scores$cohort == cohort, , drop = FALSE]
  hs_median <- median(dat$hypoxia_score)
  fs_median <- median(dat$ferroptosis_score)
  hs_high <- dat$hypoxia_score >= hs_median
  fs_high <- dat$ferroptosis_score >= fs_median
  joint_high <- hs_high & fs_high

  xr <- range(dat$hypoxia_score)
  yr <- range(dat$ferroptosis_score)
  xpad <- diff(xr) * 0.06
  ypad <- diff(yr) * 0.07
  xlim <- c(xr[1] - xpad, xr[2] + xpad)
  ylim <- c(yr[1] - ypad, yr[2] + ypad)

  plot(
    dat$hypoxia_score,
    dat$ferroptosis_score,
    pch = 21,
    bg = ifelse(joint_high, col_high, col_other),
    col = "black",
    xlim = xlim,
    ylim = ylim,
    xlab = "Hypoxia score (ssGSEA)",
    ylab = "Ferroptosis score (ssGSEA)",
    cex = 0.85,
    cex.lab = 0.78,
    cex.axis = 0.71,
    axes = FALSE,
    frame.plot = TRUE
  )
  rect(
    hs_median,
    fs_median,
    xlim[2],
    ylim[2],
    col = grDevices::adjustcolor(col_high, alpha.f = 0.09),
    border = NA
  )
  points(
    dat$hypoxia_score,
    dat$ferroptosis_score,
    pch = 21,
    bg = ifelse(joint_high, col_high, col_other),
    col = "black",
    cex = 0.85
  )
  abline(v = hs_median, h = fs_median, lty = 2, col = "grey40", lwd = 0.9)
  axis(1, cex.axis = 0.71)
  axis(2, cex.axis = 0.71)

  n_hh <- sum(hs_high & fs_high)
  n_hl <- sum(hs_high & !fs_high)
  n_lh <- sum(!hs_high & fs_high)
  n_ll <- sum(!hs_high & !fs_high)
  pct_hh <- 100 * n_hh / nrow(dat)
  text(
    xlim[1],
    ylim[2],
    paste0("HS-low/FS-high\nn=", n_lh),
    adj = c(0, 0),
    cex = 0.56,
    col = "grey20"
  )
  text(
    xlim[2],
    ylim[2],
    paste0("HS-high/FS-high\nn=", n_hh, " (", sprintf("%.1f", pct_hh), "%)"),
    adj = c(1, 0),
    cex = 0.56,
    col = "grey20"
  )
  text(
    xlim[1],
    ylim[1],
    paste0("HS-low/FS-low\nn=", n_ll),
    adj = c(0, 1),
    cex = 0.56,
    col = "grey20"
  )
  text(
    xlim[2],
    ylim[1],
    paste0("HS-high/FS-low\nn=", n_hl),
    adj = c(1, 1),
    cex = 0.56,
    col = "grey20"
  )

  correlation_key <- ifelse(cohort == "EMTAB", "E-MTAB", cohort)
  row <- correlation[correlation$Cohort == correlation_key, ]
  fdr_label <- if (row$FDR_BH < 0.001) {
    "<0.001"
  } else {
    sprintf("%.3f", row$FDR_BH)
  }
  mtext(
    sprintf(
      paste0(
        "rho = %.2f (95%% CI %.2f-%.2f); FDR %s"
      ),
      row$Spearman_rho,
      row$CI_lower,
      row$CI_upper,
      fdr_label
    ),
    side = 3,
    line = 1.25,
    cex = 0.58
  )
  mtext(panel_letter, side = 3, adj = 0.01, line = 0.55, font = 2, cex = 0.95)
  mtext(
    cohort_labels[[cohort]],
    side = 3,
    adj = 1,
    line = 0.55,
    cex = 0.66
  )
}

draw_rho_panel <- function() {
  plot.new()
  plot.window(xlim = c(0, 0.85), ylim = c(0.6, 6.6))
  abline(v = 0, lty = 2, col = "grey60")
  y_positions <- c(6, 4, 2)
  cohort_cols <- c("#0072B2", "#009E73", "#CC79A7")
  for (index in seq_along(cohort_keys)) {
    cohort <- cohort_keys[index]
    correlation_key <- ifelse(cohort == "EMTAB", "E-MTAB", cohort)
    main <- correlation[correlation$Cohort == correlation_key, ]
    sensitivity <- kegg[kegg$Cohort == cohort, ]
    for (analysis_index in 1:2) {
      row <- if (analysis_index == 1) main else sensitivity
      color <- if (analysis_index == 1) cohort_cols[index] else "grey40"
      point_type <- if (analysis_index == 1) 21 else 22
      y <- y_positions[index] - (analysis_index - 1)
      segments(row$CI_lower, y, row$CI_upper, y, col = color, lwd = 2)
      points(
        row$Spearman_rho,
        y,
        pch = point_type,
        bg = color,
        cex = 1.5
      )
      text(0.82, y, sprintf("%.2f", row$Spearman_rho), cex = 0.58, adj = 1)
    }
    text(
      0.01,
      y_positions[index] + 0.35,
      c("ICGC", "E-MTAB-6389", "TCGA-CHOL")[index],
      cex = 0.66,
      font = 2,
      adj = 0
    )
  }
  axis(1, at = seq(0, 0.8, 0.2), cex.axis = 0.68)
  mtext("Spearman rho", side = 1, line = 2.2, cex = 0.7)
  mtext("D", side = 3, adj = 0.01, line = 0.55, font = 2, cex = 0.95)
  mtext(
    "Circles = main; squares = KEGG_FERROPTOSIS sensitivity",
    side = 3,
    adj = 1,
    line = 0.55,
    cex = 0.6
  )
}

render_figure <- function() {
  layout(matrix(c(1, 2, 3, 4), nrow = 2, byrow = TRUE))
  par(oma = c(0.3, 0.3, 0.3, 0.3))
  for (index in seq_along(cohort_keys)) {
    par(mar = c(3.8, 3.8, 2.7, 1))
    draw_scatter_panel(cohort_keys[index], LETTERS[index])
  }
  par(mar = c(3.8, 4.6, 2.7, 1))
  draw_rho_panel()
}

png_file <- file.path(base_dir, "fig3_coactivation_quadrants.png")
pdf_file <- file.path(base_dir, "fig3_coactivation_quadrants.pdf")

grDevices::png(
  filename = png_file,
  width = 2100,
  height = 1920,
  res = 300,
  family = "sans"
)
render_figure()
dev.off()

grDevices::cairo_pdf(
  filename = pdf_file,
  width = 7,
  height = 6.4,
  family = "sans"
)
render_figure()
dev.off()

cat(png_file, "\n")
cat(pdf_file, "\n")
