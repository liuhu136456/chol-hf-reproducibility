## Figure: primary joint-high survival association and external Kaplan-Meier curves
## Date: 2026-12-02
## Target: Immunobiology
## Dimensions: 7.0 x 8.4 inches at 600 dpi
## Key message: joint-high tumors have a higher early hazard; external curves are
## shown with numbers at risk and do not imply full independent validation.

set.seed(42)
suppressPackageStartupMessages(library(survival))

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- sub("^--file=", "", script_arg[[1]])
analysis_dir <- normalizePath(dirname(script_path), winslash = "/", mustWork = TRUE)
revision_root <- dirname(analysis_dir)
manuscript_root <- dirname(revision_root)

estimate_path <- file.path(
  analysis_dir,
  "e4_horizon_stromal",
  "E4_comparison_table.csv"
)
survival_path <- file.path(
  manuscript_root,
  "analysis_stromal_sensitivity",
  "cohort_survival_tissue_data.csv"
)
joint_path <- file.path(
  manuscript_root,
  "analysis_coactivation_definition",
  "joint_high_sample_assignments.csv"
)
output_dir <- file.path(analysis_dir, "e4_horizon_stromal", "figure5")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

estimates <- read.csv(estimate_path, check.names = FALSE, stringsAsFactors = FALSE)
survival_data <- read.csv(survival_path, check.names = FALSE, stringsAsFactors = FALSE)
joint <- read.csv(joint_path, check.names = FALSE, stringsAsFactors = FALSE)

primary_rows <- estimates[
  estimates$horizon_months == 24 &
    estimates$period == "0-24 months" &
    estimates$exposure == "HS-high/FS-high vs HS-low/FS-low" &
    estimates$adjustment == "Clinical",
  ,
  drop = FALSE
]
primary_labels <- c(
  "ICGC" = "ICGC / GSE89749",
  "EMTAB" = "E-MTAB-6389",
  "TCGA" = "TCGA-CHOL",
  "All cohorts" = "All cohorts, pooled",
  "Validation cohorts" = "Validation cohorts, pooled"
)
primary_rows$row_key <- ifelse(
  primary_rows$row_type == "Cohort-specific",
  primary_rows$cohort,
  primary_rows$population
)
primary_rows$label <- unname(primary_labels[primary_rows$row_key])
primary_rows <- primary_rows[
  !is.na(primary_rows$label) & !is.na(primary_rows$hr),
  ,
  drop = FALSE
]
primary_rows$label <- factor(
  primary_rows$label,
  levels = rev(primary_labels)
)
primary_rows <- primary_rows[order(primary_rows$label), , drop = FALSE]

sensitivity_rows <- estimates[
  estimates$row_type == "Pooled, all cohorts" &
    estimates$horizon_months == 24 &
    estimates$period == "0-24 months" &
    estimates$exposure == "HS-high/FS-high vs HS-low/FS-low",
  ,
  drop = FALSE
]
sensitivity_order <- c(
  "Clinical",
  "Clinical + ESTIMATE stromal",
  "Clinical + MCP fibroblast"
)
sensitivity_rows <- sensitivity_rows[
  match(sensitivity_order, sensitivity_rows$adjustment),
  ,
  drop = FALSE
]
sensitivity_rows$label <- c(
  "Clinical",
  "+ ESTIMATE stromal",
  "+ MCP fibroblast"
)

forest_plot <- function(dat, title, panel) {
  par(mar = c(3.8, 8.4, 3.0, 1.6), mgp = c(2.0, 0.6, 0))
  labels <- as.character(dat$label)
  y <- rev(seq_along(labels))
  lower <- pmax(dat$ci_lower, 0.2)
  upper <- dat$ci_upper
  xlim <- c(min(lower, na.rm = TRUE), max(upper, na.rm = TRUE))
  plot(
    dat$hr,
    y,
    type = "n",
    log = "x",
    xlim = xlim,
    ylim = c(0.5, length(labels) + 0.5),
    yaxt = "n",
    xlab = "Hazard ratio (log scale)",
    ylab = "",
    bty = "n"
  )
  axis(2, at = y, labels = labels, las = 1, cex.axis = 0.64, tick = FALSE)
  abline(v = 1, lty = 2, col = "#7F8C8D", lwd = 0.8)
  segments(lower, y, upper, y, col = "#425466", lwd = 1.2)
  points(dat$hr, y, pch = 22, bg = "#0072B2", col = "#17365D", cex = 1.1)
  text(
    upper,
    y,
    sprintf("%.2f (%.2f-%.2f)", dat$hr, dat$ci_lower, dat$ci_upper),
    pos = 4,
    cex = 0.54,
    xpd = NA
  )
  mtext(panel, side = 3, adj = 0, line = 0.9, font = 2, cex = 0.9)
  mtext(title, side = 3, adj = 1, line = 0.9, cex = 0.66)
}

risk_counts <- function(data, group, times) {
  vapply(times, function(time) sum(data$OS_months >= time), integer(1))
}

draw_risk_table <- function(data, panel, median_followup) {
  times <- c(0, 12, 24, 36, 48, 60)
  high <- data[data$joint_group == "Joint-high", , drop = FALSE]
  low <- data[data$joint_group == "Joint-low", , drop = FALSE]
  high_counts <- risk_counts(high, "Joint-high", times)
  low_counts <- risk_counts(low, "Joint-low", times)
  par(mar = c(0.5, 5.6, 0.4, 1.4))
  plot.new()
  plot.window(xlim = c(0, 6), ylim = c(0.5, 2.8))
  text(0.05, 2.65, "Number at risk", adj = 0, font = 2, cex = 0.63)
  text(
    0.05,
    0.72,
    sprintf("Reverse-KM median follow-up: %.1f months", median_followup),
    adj = 0,
    cex = 0.53
  )
  text(seq_along(times), 2.15, times, cex = 0.55, font = 2)
  text(0.05, 1.70, "Joint-high", adj = 0, cex = 0.58)
  text(0.05, 1.15, "Joint-low", adj = 0, cex = 0.58)
  text(seq_along(times), 1.70, high_counts, cex = 0.58)
  text(seq_along(times), 1.15, low_counts, cex = 0.58)
  mtext(panel, side = 3, adj = 0, line = -0.4, font = 2, cex = 0.8)
}

draw_km <- function(data, cohort_label, panel) {
  data$joint_group <- factor(
    data$joint_group,
    levels = c("Joint-high", "Joint-low")
  )
  fit <- survfit(Surv(OS_months, OS_event) ~ joint_group, data = data)
  logrank <- survdiff(Surv(OS_months, OS_event) ~ joint_group, data = data)
  p_value <- 1 - pchisq(logrank$chisq, df = 1)
  par(mar = c(3.6, 4.3, 3.0, 1.2), mgp = c(1.8, 0.5, 0))
  plot(
    fit,
    col = c("#D55E00", "#0072B2"),
    lwd = 1.8,
    mark.time = TRUE,
    xlim = c(0, 60),
    ylim = c(0, 1),
    xlab = "Time from diagnosis (months)",
    ylab = "Overall survival",
    bty = "n"
  )
  legend(
    "bottomleft",
    legend = c("Joint-high", "Joint-low"),
    col = c("#D55E00", "#0072B2"),
    lwd = 1.8,
    bty = "n",
    cex = 0.6
  )
  text(
    58,
    0.94,
    sprintf("Log-rank P = %.3f", p_value),
    adj = 1,
    cex = 0.56
  )
  mtext(panel, side = 3, adj = 0, line = 0.9, font = 2, cex = 0.9)
  mtext(cohort_label, side = 3, adj = 1, line = 0.9, cex = 0.68)
}

reverse_km_median <- function(time, event) {
  reverse_data <- data.frame(
    time = as.numeric(time),
    event = as.numeric(event)
  )
  reverse <- survfit(Surv(time, 1 - event) ~ 1, data = reverse_data)
  as.numeric(summary(reverse)$table["median"])
}

survival_data$sample_key <- ifelse(
  survival_data$cohort == "TCGA",
  substr(survival_data$sample_id, 1, 12),
  survival_data$sample_id
)
joint$sample_key <- ifelse(
  joint$cohort == "TCGA",
  substr(joint$sample, 1, 12),
  joint$sample
)

merged <- merge(
  survival_data,
  joint[, c("sample_key", "cohort", "joint_group")],
  by = c("sample_key", "cohort"),
  all = FALSE
)
merged <- merged[
  merged$joint_group %in% c("HS-high/FS-high", "HS-low/FS-low"),
  ,
  drop = FALSE
]
merged <- merged[
  !is.na(merged$OS_months) & !is.na(merged$OS_event),
  ,
  drop = FALSE
]
merged$joint_group <- ifelse(
  merged$joint_group == "HS-high/FS-high",
  "Joint-high",
  "Joint-low"
)

risk_tables <- list()
median_followup <- c()
for (cohort in c("ICGC", "EMTAB", "TCGA")) {
  full_cohort <- survival_data[
    survival_data$cohort == cohort &
      !is.na(survival_data$OS_months) &
      !is.na(survival_data$OS_event),
    ,
    drop = FALSE
  ]
  median_followup[cohort] <- reverse_km_median(
    full_cohort$OS_months,
    full_cohort$OS_event
  )
  if (!cohort %in% c("EMTAB", "TCGA")) {
    next
  }
  cohort_data <- merged[merged$cohort == cohort, , drop = FALSE]
  times <- c(0, 12, 24, 36, 48, 60)
  for (group in c("Joint-high", "Joint-low")) {
    group_data <- cohort_data[cohort_data$joint_group == group, , drop = FALSE]
    risk_tables[[length(risk_tables) + 1L]] <- data.frame(
      cohort = cohort,
      joint_group = group,
      month = times,
      n_at_risk = risk_counts(group_data, group, times)
    )
  }
}
risk_table <- do.call(rbind, risk_tables)
write.csv(
  risk_table,
  file.path(output_dir, "Figure5_external_KM_risk_table.csv"),
  row.names = FALSE
)
write.csv(
  data.frame(cohort = names(median_followup), median_followup_months = median_followup),
  file.path(output_dir, "Figure5_reverse_KM_followup.csv"),
  row.names = FALSE
)

width <- 7
height <- 8.4
for (kind in c("pdf", "png")) {
  target <- file.path(output_dir, paste0("Figure_5_primary.", kind))
  if (kind == "pdf") {
    pdf(target, width = width, height = height, bg = "white")
  } else {
    png(
      target,
      width = width * 600.1,
      height = height * 600.1,
      res = 600.1,
      bg = "white"
    )
  }
  layout(
    matrix(c(1, 1, 2, 2, 3, 4, 5, 6), nrow = 4, byrow = TRUE),
    heights = c(1.1, 0.9, 1.15, 0.45)
  )
  forest_plot(primary_rows, "Primary joint-high vs joint-low", "A")
  forest_plot(sensitivity_rows, "Joint-high sensitivity models", "B")
  draw_km(merged[merged$cohort == "EMTAB", , drop = FALSE], "E-MTAB-6389", "C")
  draw_km(merged[merged$cohort == "TCGA", , drop = FALSE], "TCGA-CHOL", "D")
  draw_risk_table(
    merged[merged$cohort == "EMTAB", , drop = FALSE],
    "C",
    median_followup[["EMTAB"]]
  )
  draw_risk_table(
    merged[merged$cohort == "TCGA", , drop = FALSE],
    "D",
    median_followup[["TCGA"]]
  )
  dev.off()
}

message("Corrected Figure 5 written to ", output_dir)
