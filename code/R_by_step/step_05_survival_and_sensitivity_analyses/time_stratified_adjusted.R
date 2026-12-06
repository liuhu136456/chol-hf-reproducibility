## Analysis: piecewise Cox models for the HF score
## Date: 2026-10-28
## Random seed: 42
## R: 4.6.1

set.seed(42)
suppressPackageStartupMessages(library(survival))

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- sub("^--file=", "", script_arg[[1]])
base_dir <- normalizePath(dirname(script_path), winslash = "/", mustWork = TRUE)
data_path <- file.path(
  dirname(base_dir),
  "analysis_stromal_sensitivity",
  "cohort_survival_tissue_data.csv"
)
data <- read.csv(data_path, check.names = FALSE, stringsAsFactors = FALSE)

data$sex <- factor(data$sex)
data$vasc_inv <- factor(data$vasc_inv)
data$stage_simple <- factor(data$stage_simple)
data$anatomy_model <- factor(
  ifelse(
    data$anatomy %in% c("Intrahepatic", "Perihilar"),
    data$anatomy,
    "Other"
  ),
  levels = c("Intrahepatic", "Perihilar", "Other")
)

clinical_terms <- list(
  ICGC = c("sex", "age", "anatomy_model"),
  EMTAB = c("sex", "vasc_inv"),
  TCGA = c("age_years", "stage_simple")
)

fit_piecewise <- function(cohort, adjusted) {
  dat <- data[data$cohort == cohort, , drop = FALSE]
  covariate_terms <- clinical_terms[[cohort]]
  required <- c("OS_months", "OS_event", "HF_z", covariate_terms)
  dat <- dat[complete.cases(dat[, required, drop = FALSE]), , drop = FALSE]
  # Preserve zero-time events while giving survSplit a positive interval length.
  dat$OS_months[dat$OS_months <= 0] <- 0.01
  split <- survSplit(
    Surv(OS_months, OS_event) ~ .,
    data = dat,
    cut = 24,
    episode = "period",
    start = "tstart",
    end = "tstop",
    zero = -1e-8
  )
  split$period <- factor(
    ifelse(split$period == 1, "0-24", ">24"),
    levels = c("0-24", ">24")
  )

  if (adjusted) {
    formula <- as.formula(
      paste(
        "Surv(tstart, tstop, OS_event) ~ HF_z:period +",
        paste(covariate_terms, collapse = " + "),
        "+ strata(period)"
      )
    )
  } else {
    formula <- Surv(tstart, tstop, OS_event) ~ HF_z:period + strata(period)
  }
  fit <- coxph(formula, data = split, ties = "efron", x = TRUE)
  coefficient_table <- summary(fit)$coefficients
  interval_table <- summary(fit)$conf.int
  coefficient_names <- grep("^HF_z:period", rownames(coefficient_table), value = TRUE)
  if (length(coefficient_names) != 2) {
    stop(
      paste(
        "Expected two HF period coefficients for",
        cohort,
        "; found",
        paste(coefficient_names, collapse = ", ")
      )
    )
  }

  rows <- lapply(
    c("early", "late"),
    function(period) {
      coefficient_name <- coefficient_names[
        grepl(ifelse(period == "early", "0-24$", ">24$"), coefficient_names)
      ]
      period_label <- ifelse(period == "early", "0-24 months", ">24 months")
      events <- sum(
        split$OS_event[split$period == ifelse(period == "early", "0-24", ">24")]
      )
      data.frame(
        cohort = cohort,
        adjustment = ifelse(adjusted, "Clinical-adjusted", "Unadjusted"),
        period = period_label,
        events = events,
        log_hr = unname(coefficient_table[coefficient_name, "coef"]),
        se_log_hr = unname(coefficient_table[coefficient_name, "se(coef)"]),
        hr = unname(interval_table[coefficient_name, "exp(coef)"]),
        ci_lower = unname(interval_table[coefficient_name, "lower .95"]),
        ci_upper = unname(interval_table[coefficient_name, "upper .95"]),
        p_value = unname(coefficient_table[coefficient_name, "Pr(>|z|)"]),
        n = nrow(dat),
        stringsAsFactors = FALSE
      )
    }
  )
  do.call(rbind, rows)
}

rows <- list()
index <- 1L
for (cohort in names(clinical_terms)) {
  for (adjusted in c(FALSE, TRUE)) {
    rows[[index]] <- fit_piecewise(cohort, adjusted)
    index <- index + 1L
  }
}
results <- do.call(rbind, rows)

pool_period <- function(subset) {
  weights <- 1 / subset$se_log_hr^2
  pooled_log_hr <- sum(weights * subset$log_hr) / sum(weights)
  pooled_se <- sqrt(1 / sum(weights))
  q_stat <- sum(weights * (subset$log_hr - pooled_log_hr)^2)
  degrees <- nrow(subset) - 1
  i_squared <- if (q_stat > 0) max(0, (q_stat - degrees) / q_stat) * 100 else 0
  z_value <- pooled_log_hr / pooled_se
  data.frame(
    adjustment = unique(subset$adjustment),
    period = unique(subset$period),
    k_cohorts = nrow(subset),
    pooled_hr = exp(pooled_log_hr),
    ci_lower = exp(pooled_log_hr - 1.96 * pooled_se),
    ci_upper = exp(pooled_log_hr + 1.96 * pooled_se),
    p_value = 2 * pnorm(-abs(z_value)),
    i_squared = i_squared,
    stringsAsFactors = FALSE
  )
}

meta <- do.call(
  rbind,
  lapply(
    split(results, interaction(results$adjustment, results$period, drop = TRUE)),
    pool_period
  )
)

validation_results <- results[results$cohort != "ICGC", , drop = FALSE]
validation_meta <- do.call(
  rbind,
  lapply(
    split(
      validation_results,
      interaction(validation_results$adjustment, validation_results$period, drop = TRUE)
    ),
    pool_period
  )
)

write.csv(
  results,
  file.path(base_dir, "piecewise_HF_HR_by_cohort.csv"),
  row.names = FALSE
)
write.csv(
  meta,
  file.path(base_dir, "piecewise_HF_HR_meta_analysis.csv"),
  row.names = FALSE
)
write.csv(
  validation_meta,
  file.path(base_dir, "piecewise_HF_HR_validation_meta_analysis.csv"),
  row.names = FALSE
)
print(results, row.names = FALSE)
cat("\nFixed-effect pooled estimates:\n")
print(meta, row.names = FALSE)
cat("\nValidation-only fixed-effect pooled estimates:\n")
print(validation_meta, row.names = FALSE)
