## Analysis: E4 - horizon robustness and stromal adjustment in piecewise Cox models
## Date: 2026-11-23
## Random seed: 42
## R: 4.6.1
## Key packages: survival

set.seed(42)
suppressPackageStartupMessages(library(survival))

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- sub("^--file=", "", script_arg[[1]])
analysis_dir <- normalizePath(dirname(script_path), winslash = "/", mustWork = TRUE)
revision_root <- dirname(analysis_dir)
manuscript_root <- dirname(revision_root)
project_root <- dirname(manuscript_root)
output_dir <- file.path(analysis_dir, "e4_horizon_stromal")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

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
icgc_clinical_path <- file.path(
  project_root,
  "data",
  "GSE89749_matched_clinical.csv"
)
tcga_clinical_path <- file.path(
  project_root,
  "data",
  "tcga_chol_clinical.csv"
)

survival_data <- read.csv(
  survival_path,
  check.names = FALSE,
  stringsAsFactors = FALSE
)
joint_data <- read.csv(
  joint_path,
  check.names = FALSE,
  stringsAsFactors = FALSE
)
icgc_clinical <- read.csv(
  icgc_clinical_path,
  check.names = FALSE,
  stringsAsFactors = FALSE
)
tcga_clinical <- read.csv(
  tcga_clinical_path,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

normalise_sample_key <- function(cohort, value) {
  ifelse(cohort == "TCGA", substr(value, 1, 12), value)
}

survival_data$sample_key <- normalise_sample_key(
  survival_data$cohort,
  survival_data$sample_id
)
joint_data$sample_key <- normalise_sample_key(
  joint_data$cohort,
  joint_data$sample
)

dat <- merge(
  survival_data,
  joint_data[
    ,
    c("sample_key", "cohort", "joint_group", "HS_group", "FS_group")
  ],
  by = c("sample_key", "cohort"),
  all.x = TRUE,
  validate = "many_to_one"
)
if (any(is.na(dat$joint_group))) {
  stop("Some survival-analysis samples lack joint-group assignments.")
}

## Reconstruct the TCGA stage variable from the source clinical record. The
## pre-existing stage_simple field mixes "Stage I" and "I" and truncates
## Stage II/III, so it is not used for modelling.
tcga_source <- tcga_clinical[
  ,
  c(
    "bcr_patient_barcode",
    "age_at_index",
    "ajcc_pathologic_stage",
    "days_to_diagnosis",
    "days_to_death",
    "days_to_last_follow_up",
    "vital_status"
  )
]
names(tcga_source)[1] <- "sample_key"
tcga_source <- tcga_source[!duplicated(tcga_source$sample_key), , drop = FALSE]
dat <- merge(
  dat,
  tcga_source,
  by = "sample_key",
  all.x = TRUE,
  validate = "many_to_one",
  suffixes = c("", ".tcga_source")
)

dat$stage_combined <- ifelse(
  is.na(dat$ajcc_pathologic_stage),
  NA_character_,
  ifelse(
    grepl("^Stage IV", dat$ajcc_pathologic_stage),
    "IV",
    ifelse(
      grepl("^Stage I", dat$ajcc_pathologic_stage),
      "I",
      ifelse(
        grepl("^Stage II", dat$ajcc_pathologic_stage),
        "II",
        ifelse(grepl("^Stage III", dat$ajcc_pathologic_stage), "III", NA_character_)
      )
    )
  )
)
dat$stage_advanced <- ifelse(
  is.na(dat$stage_combined),
  NA_character_,
  ifelse(dat$stage_combined == "IV", "IV", "I-III")
)

normalise_sex <- function(value) {
  value <- tolower(trimws(as.character(value)))
  ifelse(
    startsWith(value, "m"),
    "Male",
    ifelse(startsWith(value, "f"), "Female", NA_character_)
  )
}

dat$sex_model <- factor(
  normalise_sex(dat$sex),
  levels = c("Female", "Male")
)
dat$vasc_inv_model <- factor(
  dat$vasc_inv,
  levels = c("N", "Y")
)
dat$stage_model <- factor(
  dat$stage_advanced,
  levels = c("I-III", "IV")
)
dat$anatomy_model <- factor(
  ifelse(
    dat$anatomy %in% c("Intrahepatic", "Perihilar"),
    dat$anatomy,
    "Other"
  ),
  levels = c("Intrahepatic", "Perihilar", "Other")
)
dat$age10 <- ifelse(
  dat$cohort == "TCGA",
  dat$age_at_index / 10,
  dat$age / 10
)

joint_high <- dat$joint_group == "HS-high/FS-high"
joint_low <- dat$joint_group == "HS-low/FS-low"
dat$joint_exposure <- ifelse(joint_high, 1, ifelse(joint_low, 0, NA_real_))
dat$joint_analysis_set <- ifelse(
  !is.na(dat$joint_exposure),
  "HS-high/FS-high vs HS-low/FS-low",
  "Mixed groups excluded"
)

clinical_terms <- list(
  ICGC = c("sex_model", "age10", "anatomy_model"),
  EMTAB = c("sex_model", "vasc_inv_model"),
  TCGA = c("age10", "stage_model")
)

adjustment_terms <- list(
  Clinical = character(),
  "Clinical + ESTIMATE stromal" = "stromal_z",
  "Clinical + MCP fibroblast" = "fibroblast_z"
)

exposure_metadata <- list(
  joint_high = list(
    column = "joint_exposure",
    label = "HS-high/FS-high vs HS-low/FS-low"
  ),
  HF_z = list(
    column = "HF_z",
    label = "Additive HF score, per 1 SD"
  ),
  HS_z = list(
    column = "z_HS",
    label = "Hypoxia score, per 1 SD"
  ),
  FS_z = list(
    column = "z_FS",
    label = "Ferroptosis score, per 1 SD"
  )
)

horizons <- c(12, 18, 24, 30, 36)

prepare_piecewise_data <- function(d, exposure_column, horizon) {
  required <- c("OS_months", "OS_event", exposure_column)
  d <- d[complete.cases(d[, required, drop = FALSE]), , drop = FALSE]
  d$OS_months[d$OS_months <= 0] <- 0.01
  d$exposure <- d[[exposure_column]]
  split <- survSplit(
    Surv(OS_months, OS_event) ~ .,
    data = d,
    cut = horizon,
    episode = "period_index",
    start = "tstart",
    end = "tstop",
    zero = -1e-8
  )
  split$period <- factor(
    ifelse(split$period_index == 1L, "early", "late"),
    levels = c("early", "late")
  )
  split
}

make_interval_data <- function(d, horizon, period_name) {
  if (period_name == "early") {
    interval_data <- d
    interval_data$interval_start <- 0
    interval_data$interval_stop <- pmin(d$OS_months, horizon)
    interval_data$interval_event <- ifelse(
      d$OS_months <= horizon,
      d$OS_event,
      0
    )
  } else {
    interval_data <- d[d$OS_months > horizon, , drop = FALSE]
    interval_data$interval_start <- horizon
    interval_data$interval_stop <- interval_data$OS_months
    interval_data$interval_event <- interval_data$OS_event
  }
  interval_data
}

make_single_interval_effect <- function(
  cohort,
  exposure_id,
  exposure_label,
  horizon,
  period_name,
  adjustment,
  d,
  split,
  status
) {
  period_rows <- split[split$period == period_name, , drop = FALSE]
  if (exposure_id == "joint_high") {
    exposed_rows <- period_rows$exposure == 1
    reference_rows <- period_rows$exposure == 0
    exposed_n <- length(unique(period_rows$sample_key[exposed_rows]))
    reference_n <- length(unique(period_rows$sample_key[reference_rows]))
    exposed_events <- sum(period_rows$OS_event[exposed_rows])
    reference_events <- sum(period_rows$OS_event[reference_rows])
    exposed_person_months <- sum(
      period_rows$tstop[exposed_rows] - period_rows$tstart[exposed_rows]
    )
    reference_person_months <- sum(
      period_rows$tstop[reference_rows] - period_rows$tstart[reference_rows]
    )
  } else {
    exposed_n <- NA_integer_
    reference_n <- NA_integer_
    exposed_events <- NA_real_
    reference_events <- NA_real_
    exposed_person_months <- NA_real_
    reference_person_months <- NA_real_
  }
  data.frame(
    cohort = cohort,
    horizon_months = horizon,
    period = period_name,
    period_label = ifelse(
      period_name == "early",
      sprintf("0-%g months", horizon),
      sprintf(">%g months", horizon)
    ),
    exposure_id = exposure_id,
    exposure = exposure_label,
    adjustment = adjustment,
    n = nrow(d),
    total_events = sum(d$OS_event),
    period_events = sum(period_rows$OS_event),
    exposed_n = exposed_n,
    reference_n = reference_n,
    exposed_events = exposed_events,
    reference_events = reference_events,
    exposed_person_months = exposed_person_months,
    reference_person_months = reference_person_months,
    model_parameters = NA_integer_,
    events_per_parameter = NA_real_,
    beta = NA_real_,
    se = NA_real_,
    hr = NA_real_,
    ci_lower = NA_real_,
    ci_upper = NA_real_,
    p_value = NA_real_,
    estimate_status = status,
    ph_global_p = NA_real_,
    stringsAsFactors = FALSE
  )
}

fit_one_model <- function(
  cohort,
  exposure_id,
  horizon,
  adjustment,
  data_frame = dat
) {
  exposure_information <- exposure_metadata[[exposure_id]]
  exposure_column <- exposure_information$column
  extra_terms <- adjustment_terms[[adjustment]]
  covariate_terms <- clinical_terms[[cohort]]
  required <- unique(c(
    "OS_months",
    "OS_event",
    exposure_column,
    covariate_terms,
    extra_terms
  ))
  d <- data_frame[
    data_frame$cohort == cohort,
    ,
    drop = FALSE
  ]
  d <- d[complete.cases(d[, required, drop = FALSE]), , drop = FALSE]
  if (nrow(d) == 0L) {
    stop(paste("No complete cases for", cohort, exposure_id, adjustment))
  }

  d$exposure <- d[[exposure_column]]
  split <- prepare_piecewise_data(d, exposure_column, horizon)
  interval_rows <- lapply(c("early", "late"), function(period_name) {
    period_rows <- split[split$period == period_name, , drop = FALSE]
    if (exposure_id == "joint_high") {
      exposed_events <- sum(
        period_rows$OS_event[period_rows$exposure == 1]
      )
      reference_events <- sum(
        period_rows$OS_event[period_rows$exposure == 0]
      )
      if (
        exposed_events == 0 |
          reference_events == 0 |
          sum(period_rows$exposure == 1) == 0 |
          sum(period_rows$exposure == 0) == 0
      ) {
        return(
          make_single_interval_effect(
            cohort,
            exposure_id,
            exposure_information$label,
            horizon,
            period_name,
            adjustment,
            d,
            split,
            "Not estimable: zero events in at least one exposure group"
          )
        )
      }
    }

    interval_data <- make_interval_data(d, horizon, period_name)
    if (nrow(interval_data) == 0L) {
      return(
        make_single_interval_effect(
          cohort,
          exposure_id,
          exposure_information$label,
          horizon,
          period_name,
          adjustment,
          d,
          split,
          "Not estimable: no patients at risk in this interval"
        )
      )
    }
    rhs <- paste(
      c("exposure", covariate_terms, extra_terms),
      collapse = " + "
    )
    fit_error <- NULL
    fit <- tryCatch(
      coxph(
        as.formula(
          paste(
            "Surv(interval_start, interval_stop, interval_event) ~",
            rhs
          )
        ),
        data = interval_data,
        ties = "efron",
        x = TRUE
      ),
      error = function(e) {
        fit_error <<- conditionMessage(e)
        NULL
      }
    )
    if (is.null(fit) || !"exposure" %in% rownames(summary(fit)$coefficients)) {
      return(
        make_single_interval_effect(
          cohort,
          exposure_id,
          exposure_information$label,
          horizon,
          period_name,
          adjustment,
          d,
          split,
          paste("Not estimable:", fit_error)
        )
      )
    }

    coefficients <- summary(fit)$coefficients
    intervals <- summary(fit)$conf.int
    beta <- unname(coefficients["exposure", "coef"])
    se <- unname(coefficients["exposure", "se(coef)"])
    hr <- unname(intervals["exposure", "exp(coef)"])
    ci_lower <- unname(intervals["exposure", "lower .95"])
    ci_upper <- unname(intervals["exposure", "upper .95"])
    p_value <- unname(coefficients["exposure", "Pr(>|z|)"])
    unstable <- (
      !is.finite(beta) |
        !is.finite(se) |
        !is.finite(hr) |
        !is.finite(ci_lower) |
        !is.finite(ci_upper) |
        se > 5 |
        abs(beta) > 10 |
        hr < 0.01 |
        hr > 100
    )
    sparse_group <- FALSE
    if (exposure_id == "joint_high") {
      sparse_group <- (
        exposed_events < 10 |
          reference_events < 10
      )
    }
    estimate_status <- if (unstable) {
      "Unstable estimate excluded from pooling"
    } else if (sparse_group || sum(period_rows$OS_event) < 10) {
      "Sparse but estimable"
    } else {
      "Estimable"
    }

    result <- make_single_interval_effect(
      cohort,
      exposure_id,
      exposure_information$label,
      horizon,
      period_name,
      adjustment,
      d,
      split,
      estimate_status
    )
    result$model_parameters <- length(coef(fit))
    result$events_per_parameter <- if (length(coef(fit)) > 0L) {
      sum(interval_data$interval_event) / length(coef(fit))
    } else {
      NA_real_
    }
    result$ph_global_p <- tryCatch(
      suppressWarnings(cox.zph(fit, transform = "km"))$table["GLOBAL", "p"],
      error = function(e) NA_real_
    )
    if (!unstable) {
      result$beta <- beta
      result$se <- se
      result$hr <- hr
      result$ci_lower <- ci_lower
      result$ci_upper <- ci_upper
      result$p_value <- p_value
    }
    result
  })
  do.call(rbind, interval_rows)
}

fit_grid <- function(model_grid) {
  rows <- list()
  for (i in seq_len(nrow(model_grid))) {
    specification <- model_grid[i, , drop = FALSE]
    result <- tryCatch(
      fit_one_model(
        cohort = specification$cohort,
        exposure_id = specification$exposure_id,
        horizon = specification$horizon_months,
        adjustment = specification$adjustment
      ),
      error = function(e) {
        data.frame(
          cohort = specification$cohort,
          horizon_months = specification$horizon_months,
          period = c("early", "late"),
          period_label = c(
            sprintf("0-%g months", specification$horizon_months),
            sprintf(">%g months", specification$horizon_months)
          ),
          exposure_id = specification$exposure_id,
          exposure = exposure_metadata[[specification$exposure_id]]$label,
          adjustment = specification$adjustment,
          n = NA_integer_,
          total_events = NA_real_,
          period_events = NA_real_,
          exposed_n = NA_integer_,
          reference_n = NA_integer_,
          exposed_events = NA_real_,
          reference_events = NA_real_,
          exposed_person_months = NA_real_,
          reference_person_months = NA_real_,
          model_parameters = NA_integer_,
          events_per_parameter = NA_real_,
          beta = NA_real_,
          se = NA_real_,
          hr = NA_real_,
          ci_lower = NA_real_,
          ci_upper = NA_real_,
          p_value = NA_real_,
          estimate_status = paste(
            "Model failure:",
            conditionMessage(e)
          ),
          ph_global_p = NA_real_,
          fitting_error = conditionMessage(e),
          stringsAsFactors = FALSE
        )
      }
    )
    if (!"fitting_error" %in% names(result)) {
      result$fitting_error <- NA_character_
    }
    rows[[length(rows) + 1L]] <- result
  }
  do.call(rbind, rows)
}

cohorts <- names(clinical_terms)
horizon_exposure_ids <- c("joint_high", "HF_z", "HS_z", "FS_z")

horizon_grid <- expand.grid(
  cohort = cohorts,
  horizon_months = horizons,
  exposure_id = horizon_exposure_ids,
  adjustment = "Clinical",
  stringsAsFactors = FALSE
)

composition_grid <- expand.grid(
  cohort = cohorts,
  horizon_months = 24,
  exposure_id = horizon_exposure_ids,
  adjustment = names(adjustment_terms),
  stringsAsFactors = FALSE
)
composition_grid <- composition_grid[
  composition_grid$adjustment != "Clinical",
  ,
  drop = FALSE
]

model_grid <- rbind(
  horizon_grid,
  composition_grid
)
model_grid <- unique(model_grid)

cohort_results <- fit_grid(model_grid)

significant_digits <- 6L
numeric_columns <- vapply(cohort_results, is.numeric, logical(1))
cohort_results[numeric_columns] <- lapply(
  cohort_results[numeric_columns],
  function(value) round(value, significant_digits)
)

write.csv(
  cohort_results,
  file.path(output_dir, "piecewise_cohort_estimates.csv"),
  row.names = FALSE
)

pool_log_hazard <- function(d, population) {
  valid <- d$estimate_status %in% c(
    "Estimable",
    "Sparse but estimable"
  ) &
    is.finite(d$beta) &
    is.finite(d$se) &
    d$se > 0
  d <- d[valid, , drop = FALSE]
  if (nrow(d) < 2L) {
    return(data.frame())
  }
  fixed_weights <- 1 / d$se^2
  fixed_beta <- sum(fixed_weights * d$beta) / sum(fixed_weights)
  fixed_se <- sqrt(1 / sum(fixed_weights))
  q_stat <- sum(fixed_weights * (d$beta - fixed_beta)^2)
  q_df <- nrow(d) - 1L
  i_squared <- if (q_stat > 0) {
    max(0, (q_stat - q_df) / q_stat) * 100
  } else {
    0
  }
  tau_squared <- if (q_df > 0) {
    max(
      0,
      (q_stat - q_df) /
        (sum(fixed_weights) - sum(fixed_weights^2) / sum(fixed_weights))
    )
  } else {
    0
  }
  random_weights <- 1 / (d$se^2 + tau_squared)
  random_beta <- sum(random_weights * d$beta) / sum(random_weights)
  random_se <- sqrt(1 / sum(random_weights))
  preferred_beta <- if (tau_squared > 0) random_beta else fixed_beta
  preferred_se <- if (tau_squared > 0) random_se else fixed_se

  data.frame(
    population = population,
    horizon_months = unique(d$horizon_months),
    period = unique(d$period),
    period_label = unique(d$period_label),
    exposure_id = unique(d$exposure_id),
    exposure = unique(d$exposure),
    adjustment = unique(d$adjustment),
    k_cohorts = nrow(d),
    n_total = sum(d$n),
    events_total = sum(d$period_events),
    events_exposed = if (all(is.na(d$exposed_events))) {
      NA_real_
    } else {
      sum(d$exposed_events, na.rm = TRUE)
    },
    events_reference = if (all(is.na(d$reference_events))) {
      NA_real_
    } else {
      sum(d$reference_events, na.rm = TRUE)
    },
    fixed_hr = exp(fixed_beta),
    fixed_ci_lower = exp(fixed_beta - 1.96 * fixed_se),
    fixed_ci_upper = exp(fixed_beta + 1.96 * fixed_se),
    fixed_p_value = 2 * pnorm(-abs(fixed_beta / fixed_se)),
    random_hr = exp(random_beta),
    random_ci_lower = exp(random_beta - 1.96 * random_se),
    random_ci_upper = exp(random_beta + 1.96 * random_se),
    random_p_value = 2 * pnorm(-abs(random_beta / random_se)),
    q_statistic = q_stat,
    q_df = q_df,
    i_squared = i_squared,
    tau_squared = tau_squared,
    preferred_model = if (tau_squared > 0) {
      "DerSimonian-Laird random effects"
    } else {
      "Fixed effect"
    },
    preferred_hr = exp(preferred_beta),
    preferred_ci_lower = exp(preferred_beta - 1.96 * preferred_se),
    preferred_ci_upper = exp(preferred_beta + 1.96 * preferred_se),
    preferred_p_value = 2 * pnorm(-abs(preferred_beta / preferred_se)),
    stringsAsFactors = FALSE
  )
}

pooling_rows <- list()
grouping_columns <- c(
  "horizon_months",
  "period",
  "exposure_id",
  "adjustment"
)
group_values <- unique(cohort_results[, grouping_columns, drop = FALSE])
for (i in seq_len(nrow(group_values))) {
  key <- group_values[i, , drop = FALSE]
  selected <- cohort_results
  for (column in grouping_columns) {
    selected <- selected[selected[[column]] == key[[column]], , drop = FALSE]
  }
  all_cohorts <- pool_log_hazard(selected, "All cohorts")
  validation <- pool_log_hazard(
    selected[selected$cohort %in% c("EMTAB", "TCGA"), , drop = FALSE],
    "Validation cohorts"
  )
  if (nrow(all_cohorts) > 0L) {
    pooling_rows[[length(pooling_rows) + 1L]] <- all_cohorts
  }
  if (nrow(validation) > 0L) {
    pooling_rows[[length(pooling_rows) + 1L]] <- validation
  }
}
pooled_results <- do.call(rbind, pooling_rows)
write.csv(
  pooled_results,
  file.path(output_dir, "piecewise_pooled_estimates.csv"),
  row.names = FALSE
)

primary_pooled <- pooled_results[
  pooled_results$horizon_months == 24 &
    pooled_results$exposure_id %in% c("joint_high", "HF_z") &
    pooled_results$adjustment %in% names(adjustment_terms),
  ,
  drop = FALSE
]
write.csv(
  primary_pooled,
  file.path(output_dir, "primary_24m_pooled_matrix.csv"),
  row.names = FALSE
)

sparse_flags <- cohort_results
sparse_flags$sparse_period <- sparse_flags$period_events < 10
sparse_flags$sparse_exposure_group <- ifelse(
  sparse_flags$exposure_id == "joint_high",
  (sparse_flags$exposed_events < 10) | (sparse_flags$reference_events < 10),
  FALSE
)
sparse_flags$low_events_per_parameter <- sparse_flags$events_per_parameter < 10
sparse_flags$sparse_model <- (
  sparse_flags$sparse_period |
    sparse_flags$sparse_exposure_group |
    sparse_flags$low_events_per_parameter
)
write.csv(
  sparse_flags[
    ,
    c(
      "cohort",
      "horizon_months",
      "period",
      "exposure_id",
      "adjustment",
      "n",
      "total_events",
      "period_events",
      "exposed_events",
      "reference_events",
      "events_per_parameter",
      "estimate_status",
      "sparse_period",
      "sparse_exposure_group",
      "low_events_per_parameter",
      "sparse_model"
    )
  ],
  file.path(output_dir, "sparse_stratum_flags.csv"),
  row.names = FALSE
)

model_frame_summary <- function() {
  rows <- list()
  for (cohort in cohorts) {
    for (exposure_id in names(exposure_metadata)) {
      exposure_column <- exposure_metadata[[exposure_id]]$column
      for (adjustment in names(adjustment_terms)) {
        required <- unique(c(
          "OS_months",
          "OS_event",
          exposure_column,
          clinical_terms[[cohort]],
          adjustment_terms[[adjustment]]
        ))
        d <- dat[dat$cohort == cohort, , drop = FALSE]
        source_rows <- nrow(d)
        survival_rows <- sum(
          complete.cases(d[, c("OS_months", "OS_event"), drop = FALSE])
        )
        exposure_rows <- sum(complete.cases(d[, exposure_column, drop = FALSE]))
        complete_rows <- sum(complete.cases(d[, required, drop = FALSE]))
        model_rows <- d[complete.cases(d[, required, drop = FALSE]), , drop = FALSE]
        rows[[length(rows) + 1L]] <- data.frame(
          cohort = cohort,
          exposure_id = exposure_id,
          adjustment = adjustment,
          source_tumor_samples = source_rows,
          survival_complete = survival_rows,
          exposure_complete = exposure_rows,
          complete_case_n = complete_rows,
          complete_case_events = sum(model_rows$OS_event),
          excluded_for_complete_case = source_rows - complete_rows,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  do.call(rbind, rows)
}
analysis_flow <- model_frame_summary()
write.csv(
  analysis_flow,
  file.path(output_dir, "analysis_population_flow.csv"),
  row.names = FALSE
)

## At the primary 24-month horizon, translate the joint-high contrast into
## absolute mortality risk and report the number needed to harm.
absolute_risk_rows <- list()
reverse_km_median <- function(km) {
  value <- km$table["median"]
  if (length(value) == 0L || !is.finite(value[1L])) {
    NA_real_
  } else {
    unname(value[1L])
  }
}
format_reverse_km_median <- function(km, horizon = 36) {
  value <- reverse_km_median(km)
  if (is.na(value) || value > horizon) {
    "Not reached before 36 months"
  } else {
    sprintf("%.1f months", value)
  }
}
for (cohort in cohorts) {
  required <- unique(c(
    "OS_months",
    "OS_event",
    "joint_exposure",
    clinical_terms[[cohort]]
  ))
  d <- dat[
    dat$cohort == cohort &
      !is.na(dat$joint_exposure) &
      complete.cases(dat[, required, drop = FALSE]),
    ,
    drop = FALSE
  ]
  d$joint_factor <- factor(
    d$joint_exposure,
    levels = c(0, 1),
    labels = c("Joint-low", "Joint-high")
  )
  km_low <- survfit(
    Surv(OS_months, OS_event) ~ 1,
    data = d[d$joint_exposure == 0, , drop = FALSE]
  )
  km_high <- survfit(
    Surv(OS_months, OS_event) ~ 1,
    data = d[d$joint_exposure == 1, , drop = FALSE]
  )
  at_24_low <- summary(km_low, times = 24, extend = TRUE)
  at_24_high <- summary(km_high, times = 24, extend = TRUE)
  survival_low <- tail(at_24_low$surv, 1L)
  survival_high <- tail(at_24_high$surv, 1L)
  se_low <- tail(at_24_low$std.err, 1L)
  se_high <- tail(at_24_high$std.err, 1L)
  risk_low <- 1 - survival_low
  risk_high <- 1 - survival_high
  risk_difference <- risk_high - risk_low
  rd_se <- sqrt(se_high^2 + se_low^2)
  reverse_km_low <- survfit(
    Surv(OS_months, 1 - OS_event) ~ 1,
    data = d[d$joint_exposure == 0, , drop = FALSE]
  )
  reverse_km_high <- survfit(
    Surv(OS_months, 1 - OS_event) ~ 1,
    data = d[d$joint_exposure == 1, , drop = FALSE]
  )
  absolute_risk_rows[[length(absolute_risk_rows) + 1L]] <- data.frame(
    cohort = cohort,
    horizon_months = 24,
    n = nrow(d),
    events = sum(d$OS_event),
    joint_high_n = sum(d$joint_exposure == 1),
    joint_high_events = sum(d$OS_event[d$joint_exposure == 1]),
    joint_low_n = sum(d$joint_exposure == 0),
    joint_low_events = sum(d$OS_event[d$joint_exposure == 0]),
    risk_joint_high = risk_high,
    risk_joint_low = risk_low,
    risk_difference = risk_difference,
    rd_ci_lower = max(0, risk_difference - 1.96 * rd_se),
    rd_ci_upper = min(1, risk_difference + 1.96 * rd_se),
    number_needed_to_harm = if (risk_difference > 0) {
      1 / risk_difference
    } else {
      NA_real_
    },
    reverse_km_median_follow_up_joint_high =
      format_reverse_km_median(reverse_km_high),
    reverse_km_median_follow_up_joint_low =
      format_reverse_km_median(reverse_km_low),
    stringsAsFactors = FALSE
  )
}
absolute_risk <- do.call(rbind, absolute_risk_rows)

pool_risk_difference <- function(d) {
  weights <- 1 / ((d$rd_ci_upper - d$rd_ci_lower) / (2 * 1.96))^2
  pooled_rd <- sum(weights * d$risk_difference) / sum(weights)
  pooled_se <- sqrt(1 / sum(weights))
  q_stat <- sum(weights * (d$risk_difference - pooled_rd)^2)
  q_df <- nrow(d) - 1L
  i_squared <- if (q_stat > 0) {
    max(0, (q_stat - q_df) / q_stat) * 100
  } else {
    0
  }
  data.frame(
    population = "All cohorts",
    k_cohorts = nrow(d),
    pooled_risk_difference = pooled_rd,
    ci_lower = pooled_rd - 1.96 * pooled_se,
    ci_upper = pooled_rd + 1.96 * pooled_se,
    number_needed_to_harm = if (pooled_rd > 0) 1 / pooled_rd else NA_real_,
    i_squared = i_squared,
    stringsAsFactors = FALSE
  )
}
absolute_risk_pooled <- pool_risk_difference(absolute_risk)
write.csv(
  absolute_risk,
  file.path(output_dir, "absolute_risk_24m_by_cohort.csv"),
  row.names = FALSE
)
write.csv(
  absolute_risk_pooled,
  file.path(output_dir, "absolute_risk_24m_pooled.csv"),
  row.names = FALSE
)

time_origin_audit <- data.frame(
  cohort = c("ICGC", "EMTAB", "TCGA"),
  documented_origin = c(
    "Not explicitly stated in the public clinical table or reviewed main text",
    "ICC diagnosis",
    "Initial pathologic diagnosis"
  ),
  evidence = c(
    "GSE89749 public clinical file labels age at surgery and reports OS in days but does not define the OS index date; main article methods reviewed did not state it.",
    "Job et al. supplementary methods: overall survival time was calculated from the time of ICC diagnosis.",
    "GDC defines days_to_death and days_to_last_follow_up relative to the index date; days_to_diagnosis was 0 for all included patients."
  ),
  manuscript_wording = c(
    "State that the origin was not explicitly documented; do not assert surgery.",
    "Use diagnosis as the index date.",
    "Use initial pathologic diagnosis as the index date."
  ),
  stringsAsFactors = FALSE
)
write.csv(
  time_origin_audit,
  file.path(output_dir, "time_origin_audit.csv"),
  row.names = FALSE
)

format_effect <- function(hr, lower, upper) {
  ifelse(
    is.finite(hr) & is.finite(lower) & is.finite(upper),
    sprintf("%.2f (%.2f-%.2f)", hr, lower, upper),
    "Not estimable"
  )
}

format_p <- function(p_value) {
  ifelse(
    is.na(p_value),
    "NA",
    ifelse(p_value < 0.001, "<0.001", sprintf("%.3f", p_value))
  )
}

cohort_comparison <- data.frame(
  row_type = "Cohort-specific",
  population = cohort_results$cohort,
  cohort = cohort_results$cohort,
  horizon_months = cohort_results$horizon_months,
  period = cohort_results$period_label,
  exposure = cohort_results$exposure,
  adjustment = cohort_results$adjustment,
  n = cohort_results$n,
  events = cohort_results$period_events,
  exposed_events = cohort_results$exposed_events,
  reference_events = cohort_results$reference_events,
  hr = cohort_results$hr,
  ci_lower = cohort_results$ci_lower,
  ci_upper = cohort_results$ci_upper,
  p_value = cohort_results$p_value,
  k_cohorts = 1L,
  i_squared = NA_real_,
  tau_squared = NA_real_,
  estimate_status = cohort_results$estimate_status,
  stringsAsFactors = FALSE
)

pooled_comparison <- data.frame(
  row_type = ifelse(
    pooled_results$population == "All cohorts",
    "Pooled, all cohorts",
    "Pooled, validation cohorts"
  ),
  population = pooled_results$population,
  cohort = NA_character_,
  horizon_months = pooled_results$horizon_months,
  period = pooled_results$period_label,
  exposure = pooled_results$exposure,
  adjustment = pooled_results$adjustment,
  n = pooled_results$n_total,
  events = pooled_results$events_total,
  exposed_events = pooled_results$events_exposed,
  reference_events = pooled_results$events_reference,
  hr = pooled_results$preferred_hr,
  ci_lower = pooled_results$preferred_ci_lower,
  ci_upper = pooled_results$preferred_ci_upper,
  p_value = pooled_results$preferred_p_value,
  k_cohorts = pooled_results$k_cohorts,
  i_squared = pooled_results$i_squared,
  tau_squared = pooled_results$tau_squared,
  estimate_status = ifelse(
    pooled_results$k_cohorts == 1L,
    "Single estimable cohort; not treated as pooled replication",
    pooled_results$preferred_model
  ),
  stringsAsFactors = FALSE
)

comparison_table <- rbind(
  cohort_comparison,
  pooled_comparison
)
comparison_table$effect <- format_effect(
  comparison_table$hr,
  comparison_table$ci_lower,
  comparison_table$ci_upper
)
comparison_table$p_value_display <- format_p(comparison_table$p_value)
comparison_table <- comparison_table[
  order(
    comparison_table$adjustment,
    comparison_table$exposure,
    comparison_table$horizon_months,
    comparison_table$period,
    comparison_table$row_type,
    comparison_table$population
  ),
  ,
  drop = FALSE
]
write.csv(
  comparison_table,
  file.path(output_dir, "E4_comparison_table.csv"),
  row.names = FALSE
)

primary_joint <- pooled_results[
  pooled_results$population == "All cohorts" &
    pooled_results$horizon_months == 24 &
    pooled_results$period == "early" &
    pooled_results$exposure_id == "joint_high" &
    pooled_results$adjustment %in% names(adjustment_terms),
  ,
  drop = FALSE
]
horizon_joint <- pooled_results[
  pooled_results$population == "All cohorts" &
    pooled_results$period == "early" &
    pooled_results$exposure_id == "joint_high" &
    pooled_results$adjustment == "Clinical",
  ,
  drop = FALSE
]

summary_lines <- c(
  "# E4 horizon and stromal sensitivity",
  "",
  "## Primary exposure",
  "",
  "The primary exposure is HS-high/FS-high versus HS-low/FS-low using",
  "cohort-specific median cutoffs. Mixed HS/FS groups are excluded.",
  "All survival analyses use one tumor per patient.",
  "",
  "## 24-month post hoc cut",
  "",
  sprintf(
    "- Clinical-adjusted joint-high early HR: %s; P %s; k=%d; I2=%.1f%%.",
    primary_joint$preferred_hr[
      primary_joint$adjustment == "Clinical"
    ] |>
      format_effect(
        primary_joint$preferred_ci_lower[
          primary_joint$adjustment == "Clinical"
        ],
        primary_joint$preferred_ci_upper[
          primary_joint$adjustment == "Clinical"
        ]
      ),
    format_p(
      primary_joint$preferred_p_value[
        primary_joint$adjustment == "Clinical"
      ]
    ),
    primary_joint$k_cohorts[
      primary_joint$adjustment == "Clinical"
    ],
    primary_joint$i_squared[
      primary_joint$adjustment == "Clinical"
    ]
  ),
  sprintf(
    paste0(
      "- Additional ESTIMATE stromal adjustment: %s; P %s; ",
      "k=%d; I2=%.1f%%."
    ),
    primary_joint$preferred_hr[
      primary_joint$adjustment == "Clinical + ESTIMATE stromal"
    ] |>
      format_effect(
        primary_joint$preferred_ci_lower[
          primary_joint$adjustment == "Clinical + ESTIMATE stromal"
        ],
        primary_joint$preferred_ci_upper[
          primary_joint$adjustment == "Clinical + ESTIMATE stromal"
        ]
      ),
    format_p(
      primary_joint$preferred_p_value[
        primary_joint$adjustment == "Clinical + ESTIMATE stromal"
      ]
    ),
    primary_joint$k_cohorts[
      primary_joint$adjustment == "Clinical + ESTIMATE stromal"
    ],
    primary_joint$i_squared[
      primary_joint$adjustment == "Clinical + ESTIMATE stromal"
    ]
  ),
  sprintf(
    paste0(
      "- Additional MCP-counter fibroblast adjustment: %s; P %s; ",
      "k=%d; I2=%.1f%%."
    ),
    primary_joint$preferred_hr[
      primary_joint$adjustment == "Clinical + MCP fibroblast"
    ] |>
      format_effect(
        primary_joint$preferred_ci_lower[
          primary_joint$adjustment == "Clinical + MCP fibroblast"
        ],
        primary_joint$preferred_ci_upper[
          primary_joint$adjustment == "Clinical + MCP fibroblast"
        ]
      ),
    format_p(
      primary_joint$preferred_p_value[
        primary_joint$adjustment == "Clinical + MCP fibroblast"
      ]
    ),
    primary_joint$k_cohorts[
      primary_joint$adjustment == "Clinical + MCP fibroblast"
    ],
    primary_joint$i_squared[
      primary_joint$adjustment == "Clinical + MCP fibroblast"
    ]
  ),
  sprintf(
    paste0(
      "- Log-HR attenuation versus clinical adjustment: %.1f%% for ",
      "ESTIMATE stromal and %.1f%% for MCP fibroblast."
    ),
    100 * (
      1 -
        log(
          primary_joint$preferred_hr[
            primary_joint$adjustment == "Clinical + ESTIMATE stromal"
          ]
        ) /
        log(
          primary_joint$preferred_hr[
            primary_joint$adjustment == "Clinical"
          ]
        )
    ),
    100 * (
      1 -
        log(
          primary_joint$preferred_hr[
            primary_joint$adjustment == "Clinical + MCP fibroblast"
          ]
        ) /
        log(
          primary_joint$preferred_hr[
            primary_joint$adjustment == "Clinical"
          ]
        )
    )
  ),
  "",
  "## Alternative early horizons",
  "",
  sprintf(
    "- %g months: %s; P %s; k=%d; I2=%.1f%%.",
    horizon_joint$horizon_months,
    format_effect(
      horizon_joint$preferred_hr,
      horizon_joint$preferred_ci_lower,
      horizon_joint$preferred_ci_upper
    ),
    format_p(horizon_joint$preferred_p_value),
    horizon_joint$k_cohorts,
    horizon_joint$i_squared
  ),
  "",
  "## Absolute risk at 24 months",
  "",
  sprintf(
    "- Pooled mortality risk difference: %.1f percentage points (95%% CI %.1f to %.1f); NNH %.1f.",
    100 * absolute_risk_pooled$pooled_risk_difference,
    100 * absolute_risk_pooled$ci_lower,
    100 * absolute_risk_pooled$ci_upper,
    absolute_risk_pooled$number_needed_to_harm
  ),
  "",
  "## Interpretation guardrails",
  "",
  "- The 24-month cut was not prespecified; it is a post hoc clinical horizon.",
  "- TCGA early joint-high HRs are not estimable at 12 and 18 months",
  "  because the joint-low group has zero early deaths. Late joint-high",
  "  HRs are not estimable at 30 and 36 months because the joint-high",
  "  group has zero late deaths.",
  "- At 24 months, TCGA contributes only five early deaths (four in",
  "  joint-high and one in joint-low), so its HR is very imprecise.",
  "- TCGA stage was reconstructed from the source AJCC field and analyzed",
  "  as Stage IV versus Stage I-III. The legacy stage_simple field was not",
  "  used because it mixed 'Stage I' with 'I' and omitted Stage II/III.",
  "- Events per model parameter are below 10 in several cohort-specific",
  "  models. Adjusted associations are exploratory, not definitive.",
  "- Stromal adjustment attenuates but does not eliminate the early",
  "  association. This supports residual confounding or mediator concerns",
  "  rather than resolving them.",
  "- The validation-only 24-month pooled estimate is driven mainly by",
  "  E-MTAB-6389 (12 versus 4 early deaths); TCGA-CHOL (4 versus 1) is",
  "  inconclusive. This is not validation of a prespecified exposure or",
  "  horizon.",
  ""
)
writeLines(
  summary_lines,
  file.path(output_dir, "E4_summary.md"),
  useBytes = TRUE
)

writeLines(
  c(
    "# Analysis Outputs",
    "",
    "Generated: 2026-11-23",
    "Study type: multi-cohort retrospective survival analysis",
    "",
    "## Tables",
    "- `E4_comparison_table.csv` - cohort and pooled comparison table",
    "- `piecewise_cohort_estimates.csv` - all cohort-specific estimates",
    "- `piecewise_pooled_estimates.csv` - all pooled estimates",
    "- `primary_24m_pooled_matrix.csv` - primary-horizon matrix",
    "- `absolute_risk_24m_by_cohort.csv` - absolute mortality risk",
    "- `absolute_risk_24m_pooled.csv` - pooled absolute risk difference",
    "- `sparse_stratum_flags.csv` - sparse and separation flags",
    "- `analysis_population_flow.csv` - complete-case flow",
    "- `time_origin_audit.csv` - source-derived time-origin audit",
    "",
    "## Report",
    "- `E4_summary.md` - key results and manuscript guardrails",
    "- `E4_Chinese_notes.md` - Chinese working summary and manuscript implications",
    "",
    "## Script",
    "- `../e4_horizon_stromal_sensitivity.R` - reproducible analysis code",
    ""
  ),
  file.path(output_dir, "_analysis_outputs.md"),
  useBytes = TRUE
)

cat("\n=== Primary 24-month pooled matrix ===\n")
print(primary_pooled, row.names = FALSE)
cat("\n=== Joint-high absolute risk at 24 months ===\n")
print(absolute_risk, row.names = FALSE)
cat("\n=== Sparse-model flags ===\n")
print(
  sparse_flags[
    sparse_flags$sparse_model,
    c(
      "cohort",
      "horizon_months",
      "period",
      "exposure_id",
      "adjustment",
      "period_events",
      "exposed_events",
      "reference_events",
      "events_per_parameter",
      "estimate_status"
    )
  ],
  row.names = FALSE
)
