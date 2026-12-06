## Analysis: HF survival sensitivity to tumour-stroma composition
## Date: 2026-10-28
## Random seed: 42
## R: 4.6.1

set.seed(42)
suppressPackageStartupMessages(library(survival))

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- sub("^--file=", "", script_arg[[1]])
base_dir <- normalizePath(dirname(script_path), winslash = "/", mustWork = TRUE)
data <- read.csv(
  file.path(base_dir, "cohort_survival_tissue_data.csv"),
  check.names = FALSE,
  stringsAsFactors = FALSE
)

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

cohort_terms <- list(
  ICGC = c("sex", "age", "anatomy_model"),
  EMTAB = c("sex", "vasc_inv"),
  TCGA = c("age_years", "stage_simple")
)

extract_term <- function(fit, term) {
  coefficients <- summary(fit)$coefficients
  intervals <- summary(fit)$conf.int
  list(
    estimate = unname(coefficients[term, "coef"]),
    se = unname(coefficients[term, "se(coef)"]),
    hr = unname(intervals[term, "exp(coef)"]),
    hr_lower = unname(intervals[term, "lower .95"]),
    hr_upper = unname(intervals[term, "upper .95"]),
    p_value = unname(coefficients[term, "Pr(>|z|)"])
  )
}

check_ph <- function(fit) {
  zph <- suppressWarnings(cox.zph(fit, transform = "km"))
  unname(zph$table["GLOBAL", "p"])
}

fit_model <- function(dat, cohort, model_name, formula) {
  required <- all.vars(formula)
  frame <- dat[complete.cases(dat[, required, drop = FALSE]), , drop = FALSE]
  fit <- coxph(formula, data = frame, ties = "efron", x = TRUE)
  hf <- extract_term(fit, "HF_z")
  covariate <- if ("stromal_z" %in% names(coef(fit))) {
    extract_term(fit, "stromal_z")
  } else if ("fibroblast_z" %in% names(coef(fit))) {
    extract_term(fit, "fibroblast_z")
  } else {
    list(
      estimate = NA_real_,
      se = NA_real_,
      hr = NA_real_,
      hr_lower = NA_real_,
      hr_upper = NA_real_,
      p_value = NA_real_
    )
  }
  df <- length(coef(fit))
  events <- sum(frame$OS_event)
  data.frame(
    cohort = cohort,
    model = model_name,
    n = nrow(frame),
    events = events,
    covariate_df = df,
    events_per_df = events / df,
    log_hr_hf = hf$estimate,
    se_log_hr_hf = hf$se,
    hr_hf = hf$hr,
    hr_hf_lower = hf$hr_lower,
    hr_hf_upper = hf$hr_upper,
    p_hf = hf$p_value,
    log_hr_covariate = covariate$estimate,
    se_log_hr_covariate = covariate$se,
    hr_covariate = covariate$hr,
    hr_covariate_lower = covariate$hr_lower,
    hr_covariate_upper = covariate$hr_upper,
    p_covariate = covariate$p_value,
    ph_global_p = check_ph(fit),
    stringsAsFactors = FALSE
  )
}

result_rows <- list()
row_index <- 1L
for (cohort in names(cohort_terms)) {
  dat <- data[data$cohort == cohort, , drop = FALSE]
  clinical_rhs <- paste(cohort_terms[[cohort]], collapse = " + ")

  specifications <- list(
    "Unadjusted, common frame" = Surv(OS_months, OS_event) ~ HF_z,
    "Clinical-adjusted, common frame" = as.formula(
      paste("Surv(OS_months, OS_event) ~ HF_z +", clinical_rhs)
    ),
    "Clinical + ESTIMATE stromal" = as.formula(
      paste("Surv(OS_months, OS_event) ~ HF_z + stromal_z +", clinical_rhs)
    ),
    "Clinical + MCP fibroblast" = as.formula(
      paste("Surv(OS_months, OS_event) ~ HF_z + fibroblast_z +", clinical_rhs)
    ),
    "ESTIMATE stromal only" = Surv(OS_months, OS_event) ~ HF_z + stromal_z,
    "MCP fibroblast only" = Surv(OS_months, OS_event) ~ HF_z + fibroblast_z
  )

  for (model_name in names(specifications)) {
    result_rows[[row_index]] <- fit_model(
      dat,
      cohort,
      model_name,
      specifications[[model_name]]
    )
    row_index <- row_index + 1L
  }
}

results <- do.call(rbind, result_rows)

pool_fixed <- function(subset, model_label) {
  estimates <- subset$log_hr_hf
  ses <- subset$se_log_hr_hf
  weights <- 1 / ses^2
  pooled_log_hr <- sum(weights * estimates) / sum(weights)
  pooled_se <- sqrt(1 / sum(weights))
  q_stat <- sum(weights * (estimates - pooled_log_hr)^2)
  df <- nrow(subset) - 1
  i_squared <- if (q_stat > 0) max(0, (q_stat - df) / q_stat) * 100 else 0
  z_value <- pooled_log_hr / pooled_se
  data.frame(
    model = model_label,
    k_cohorts = nrow(subset),
    pooled_hr = exp(pooled_log_hr),
    pooled_hr_lower = exp(pooled_log_hr - 1.96 * pooled_se),
    pooled_hr_upper = exp(pooled_log_hr + 1.96 * pooled_se),
    pooled_log_hr = pooled_log_hr,
    pooled_se = pooled_se,
    p_value = 2 * pnorm(-abs(z_value)),
    i_squared = i_squared,
    stringsAsFactors = FALSE
  )
}

meta_rows <- lapply(
  unique(results$model),
  function(model_label) {
    pool_fixed(results[results$model == model_label, ], model_label)
  }
)
meta <- do.call(rbind, meta_rows)

# Attenuation compares the HF log-HR in the model with tissue composition
# against the clinical model fitted on the same cohort-specific frame.
attenuation <- merge(
  results[
    results$model == "Clinical-adjusted, common frame",
    c("cohort", "log_hr_hf", "hr_hf")
  ],
  results[
    results$model %in% c(
      "Clinical + ESTIMATE stromal",
      "Clinical + MCP fibroblast"
    ),
    c("cohort", "model", "log_hr_hf", "hr_hf")
  ],
  by = "cohort",
  suffixes = c("_clinical", "_composition")
)
attenuation$log_hr_change_percent <- 100 * (
  1 - attenuation$log_hr_hf_composition / attenuation$log_hr_hf_clinical
)

write.csv(
  results,
  file.path(base_dir, "HF_adjusted_cox_by_cohort.csv"),
  row.names = FALSE
)
write.csv(
  meta,
  file.path(base_dir, "HF_adjusted_cox_meta_analysis.csv"),
  row.names = FALSE
)
write.csv(
  attenuation,
  file.path(base_dir, "HF_adjustment_attenuation.csv"),
  row.names = FALSE
)

print(
  results[
    ,
    c(
      "cohort",
      "model",
      "n",
      "events",
      "events_per_df",
      "hr_hf",
      "hr_hf_lower",
      "hr_hf_upper",
      "p_hf",
      "hr_covariate",
      "p_covariate",
      "ph_global_p"
    )
  ],
  row.names = FALSE
)
cat("\nFixed-effect pooled estimates:\n")
print(meta, row.names = FALSE)
cat("\nChange in HF log-HR after tissue-composition adjustment:\n")
print(attenuation, row.names = FALSE)
