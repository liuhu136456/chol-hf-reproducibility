## Analysis: E2/E3 - joint-high consistency and incremental prognostic value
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
output_dir <- file.path(analysis_dir, "e2_e3")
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

survival_data <- read.csv(survival_path, check.names = FALSE, stringsAsFactors = FALSE)
joint_data <- read.csv(joint_path, check.names = FALSE, stringsAsFactors = FALSE)

survival_data$sample_key <- ifelse(
  survival_data$cohort == "TCGA",
  substr(survival_data$sample_id, 1, 12),
  survival_data$sample_id
)
joint_data$sample_key <- ifelse(
  joint_data$cohort == "TCGA",
  substr(joint_data$sample, 1, 12),
  joint_data$sample
)

dat <- merge(
  survival_data,
  joint_data[
    ,
    c("sample_key", "sample", "cohort", "HS_group", "FS_group", "joint_group")
  ],
  by.x = c("sample_key", "cohort"),
  by.y = c("sample_key", "cohort"),
  all.x = TRUE,
  validate = "many_to_one"
)
if (any(is.na(dat$joint_group))) {
  stop("Some survival-analysis samples lack joint-group assignments")
}

score_files <- list(
  ICGC = file.path(project_root, "results", "immune_algorithms", "scores_ICGC.csv"),
  EMTAB = file.path(project_root, "results", "immune_algorithms", "scores_EMTAB.csv"),
  TCGA = file.path(project_root, "results", "immune_algorithms", "scores_TCGA.csv")
)
tme_score_columns <- c(
  "sample_id",
  "cohort",
  "MCP_CD8_T_cells",
  "TIDE_Exclusion",
  "TIDE_Dysfunction",
  "TIDE_TAM_M2",
  "TIDE_CAF",
  "TIDE_CD8"
)
tme_scores <- do.call(
  rbind,
  lapply(names(score_files), function(cohort) {
    read.csv(score_files[[cohort]], check.names = FALSE)[, tme_score_columns]
  })
)
tme_scores$sample_key <- ifelse(
  tme_scores$cohort == "TCGA",
  substr(tme_scores$sample_id, 1, 12),
  tme_scores$sample_id
)
dat <- merge(
  dat,
  tme_scores,
  by = c("sample_key", "cohort"),
  all.x = TRUE,
  suffixes = c("", ".tme"),
  validate = "many_to_one"
)

dat$sex <- factor(dat$sex)
dat$vasc_inv <- factor(dat$vasc_inv)
dat$stage_simple <- factor(dat$stage_simple)
dat$anatomy_model <- factor(
  ifelse(
    dat$anatomy %in% c("Intrahepatic", "Perihilar"),
    dat$anatomy,
    "Other"
  ),
  levels = c("Intrahepatic", "Perihilar", "Other")
)
dat$hf_high <- dat$HF_group == "HF-high"
dat$joint_high_indicator <- ifelse(
  dat$joint_group == "HS-high/FS-high",
  1,
  ifelse(dat$joint_group == "HS-low/FS-low", 0, NA)
)
dat$joint_high_vs_others <- as.integer(dat$joint_group == "HS-high/FS-high")

clinical_terms <- list(
  ICGC = c("sex", "age", "anatomy_model"),
  EMTAB = c("sex", "vasc_inv"),
  TCGA = c("age_years", "stage_simple")
)

## ---------------------------------------------------------------------------
## 1. Overlap between HF-high and median-defined joint-high
## ---------------------------------------------------------------------------

cohen_kappa <- function(table_2x2) {
  total <- sum(table_2x2)
  observed <- sum(diag(table_2x2)) / total
  expected <- sum(rowSums(table_2x2) * colSums(table_2x2)) / total^2
  if (expected == 1) return(NA_real_)
  (observed - expected) / (1 - expected)
}

overlap_rows <- list()
for (cohort in names(clinical_terms)) {
  for (population in c("All samples", "Survival-analysis samples")) {
    d <- dat[dat$cohort == cohort, , drop = FALSE]
    if (population == "Survival-analysis samples") {
      d <- d[!is.na(d$OS_months) & !is.na(d$OS_event), , drop = FALSE]
    }
    tab <- table(
      HF_high = factor(d$hf_high, levels = c(FALSE, TRUE)),
      Joint_high = factor(
        d$joint_group == "HS-high/FS-high",
        levels = c(FALSE, TRUE)
      )
    )
    overlap_n <- tab["TRUE", "TRUE"]
    union_n <- sum(tab) - tab["FALSE", "FALSE"]
    overlap_rows[[length(overlap_rows) + 1L]] <- data.frame(
      cohort = cohort,
      population = population,
      n = nrow(d),
      both_high = as.integer(overlap_n),
      hf_high_only = as.integer(tab["TRUE", "FALSE"]),
      joint_high_only = as.integer(tab["FALSE", "TRUE"]),
      neither = as.integer(tab["FALSE", "FALSE"]),
      jaccard = as.numeric(overlap_n / union_n),
      percent_hf_high_that_are_joint_high = 100 * overlap_n /
        sum(tab["TRUE", ]),
      percent_joint_high_that_are_hf_high = 100 * overlap_n /
        sum(tab[, "TRUE"]),
      cohen_kappa = cohen_kappa(tab),
      stringsAsFactors = FALSE
    )
  }
}
overlap <- do.call(rbind, overlap_rows)
write.csv(
  overlap,
  file.path(output_dir, "joint_high_vs_HF_high_overlap.csv"),
  row.names = FALSE
)

## ---------------------------------------------------------------------------
## 2. Principal microenvironment metrics in joint-high versus joint-low
## ---------------------------------------------------------------------------

tme_metrics <- c(
  "ESTIMATE_Stromal",
  "MCP_Fibroblasts",
  "MCP_Monocytic_lineage",
  "MCP_CD8_T_cells",
  "TIDE_Exclusion",
  "TIDE_Dysfunction",
  "TIDE_TAM_M2",
  "TIDE_CAF",
  "TIDE_CD8"
)

tme_rows <- list()
for (cohort in names(clinical_terms)) {
  cohort_rows <- list()
  for (metric in tme_metrics) {
    d <- dat[
      dat$cohort == cohort &
        dat$joint_group %in% c("HS-high/FS-high", "HS-low/FS-low") &
        !is.na(dat[[metric]]),
      ,
      drop = FALSE
    ]
    high <- d[[metric]][d$joint_group == "HS-high/FS-high"]
    low <- d[[metric]][d$joint_group == "HS-low/FS-low"]
    if (length(high) < 2L || length(low) < 2L) next
    test <- wilcox.test(high, low, exact = FALSE)
    rank_biserial <- unname(2 * test$statistic / (length(high) * length(low)) - 1)
    cohort_rows[[length(cohort_rows) + 1L]] <- data.frame(
      cohort = cohort,
      metric = metric,
      n_joint_high = length(high),
      n_joint_low = length(low),
      median_joint_high = median(high),
      median_joint_low = median(low),
      median_difference = median(high) - median(low),
      rank_biserial = rank_biserial,
      p_value = test$p.value,
      stringsAsFactors = FALSE
    )
  }
  cohort_table <- do.call(rbind, cohort_rows)
  cohort_table$fdr <- p.adjust(cohort_table$p_value, method = "BH")
  tme_rows[[cohort]] <- cohort_table
}
tme_comparison <- do.call(rbind, tme_rows)
write.csv(
  tme_comparison,
  file.path(output_dir, "joint_high_vs_joint_low_microenvironment.csv"),
  row.names = FALSE
)

## ---------------------------------------------------------------------------
## 3. Nested likelihood-ratio tests within the 24-month piecewise framework
## ---------------------------------------------------------------------------

prepare_piecewise_data <- function(cohort, extra_terms = character()) {
  d <- dat[dat$cohort == cohort, , drop = FALSE]
  required <- unique(c(
    "OS_months", "OS_event", "HF_z", "z_HS", "z_FS",
    clinical_terms[[cohort]], extra_terms
  ))
  d <- d[complete.cases(d[, required, drop = FALSE]), , drop = FALSE]
  d$OS_months[d$OS_months <= 0] <- 0.01
  split <- survSplit(
    Surv(OS_months, OS_event) ~ .,
    data = d,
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
  split
}

fit_piecewise_terms <- function(cohort, terms, extra_required = character()) {
  split <- prepare_piecewise_data(cohort, extra_required)
  original_n <- length(unique(split$sample_key))
  original_events <- sum(tapply(split$OS_event, split$sample_key, max))
  score_terms <- if (length(terms) > 0L) paste0(terms, ":period") else character()
  rhs <- paste(c(
    score_terms,
    clinical_terms[[cohort]],
    "strata(period)"
  ), collapse = " + ")
  fit <- coxph(
    as.formula(paste("Surv(tstart, tstop, OS_event) ~", rhs)),
    data = split,
    ties = "efron",
    x = TRUE
  )
  attr(fit, "original_n") <- original_n
  attr(fit, "original_events") <- original_events
  fit
}

lrt_rows <- list()
for (cohort in names(clinical_terms)) {
  hs <- fit_piecewise_terms(cohort, "z_HS")
  fs <- fit_piecewise_terms(cohort, "z_FS")
  both <- fit_piecewise_terms(cohort, c("z_HS", "z_FS"))

  add_fs <- anova(hs, both, test = "LRT")
  add_hs <- anova(fs, both, test = "LRT")
  lrt_rows[[length(lrt_rows) + 1L]] <- data.frame(
    cohort = cohort,
    comparison = "HS vs HS+FS (FS added to HS)",
    df = add_fs$Df[2],
    chisq = add_fs$Chisq[2],
    p_value = add_fs$`Pr(>|Chi|)`[2],
    n = attr(hs, "original_n"),
    events = attr(hs, "original_events"),
    stringsAsFactors = FALSE
  )
  lrt_rows[[length(lrt_rows) + 1L]] <- data.frame(
    cohort = cohort,
    comparison = "FS vs HS+FS (HS added to FS)",
    df = add_hs$Df[2],
    chisq = add_hs$Chisq[2],
    p_value = add_hs$`Pr(>|Chi|)`[2],
    n = attr(fs, "original_n"),
    events = attr(fs, "original_events"),
    stringsAsFactors = FALSE
  )
}
lrt <- do.call(rbind, lrt_rows)

fisher_rows <- lapply(
  split(lrt, lrt$comparison),
  function(d) {
    fisher_stat <- -2 * sum(log(d$p_value))
    fisher_df <- 2 * nrow(d)
    data.frame(
      comparison = unique(d$comparison),
      cohorts = nrow(d),
      fisher_chisq = fisher_stat,
      df = fisher_df,
      p_value = pchisq(fisher_stat, df = fisher_df, lower.tail = FALSE),
      stringsAsFactors = FALSE
    )
  }
)
fisher <- do.call(rbind, fisher_rows)
write.csv(
  lrt,
  file.path(output_dir, "piecewise_nested_model_lrt_by_cohort.csv"),
  row.names = FALSE
)
write.csv(
  fisher,
  file.path(output_dir, "piecewise_nested_model_lrt_fisher.csv"),
  row.names = FALSE
)

## ---------------------------------------------------------------------------
## 4. Joint-high and component score effects in the same framework
## ---------------------------------------------------------------------------

extract_hr <- function(fit, term_label, model_name, cohort, analysis_set) {
  coefficients <- summary(fit)$coefficients
  intervals <- summary(fit)$conf.int
  rows <- lapply(c("0-24", ">24"), function(period_label) {
    term_names <- grep(term_label, rownames(coefficients), value = TRUE, fixed = TRUE)
    period_names <- term_names[
      grepl(period_label, term_names, fixed = TRUE)
    ]
    coefficient_name <- period_names
    if (length(coefficient_name) != 1) {
      stop(
        paste(
          "Expected one coefficient for", term_label, cohort, period_label,
          "; found", paste(coefficient_name, collapse = ", ")
        )
      )
    }
    data.frame(
      cohort = cohort,
      analysis_set = analysis_set,
      model = model_name,
      term = term_label,
      period = ifelse(period_label == "0-24", "0-24 months", ">24 months"),
      n = attr(fit, "original_n"),
      events = attr(fit, "original_events"),
      beta = unname(coefficients[coefficient_name, "coef"]),
      se = unname(coefficients[coefficient_name, "se(coef)"]),
      hr = unname(intervals[coefficient_name, "exp(coef)"]),
      ci_lower = unname(intervals[coefficient_name, "lower .95"]),
      ci_upper = unname(intervals[coefficient_name, "upper .95"]),
      p_value = unname(coefficients[coefficient_name, "Pr(>|z|)"]),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

effect_rows <- list()
for (cohort in names(clinical_terms)) {
  fit_models <- list(
    "Clinical" = fit_piecewise_terms(cohort, character()),
    "HS + clinical" = fit_piecewise_terms(cohort, "z_HS"),
    "FS + clinical" = fit_piecewise_terms(cohort, "z_FS"),
    "HF + clinical" = fit_piecewise_terms(cohort, "HF_z"),
    "HS + FS + clinical" = fit_piecewise_terms(cohort, c("z_HS", "z_FS"))
  )
  for (model_name in names(fit_models)[-1]) {
    terms <- switch(
      model_name,
      "HS + clinical" = "z_HS",
      "FS + clinical" = "z_FS",
      "HF + clinical" = "HF_z",
      "HS + FS + clinical" = c("z_HS", "z_FS")
    )
    for (term in terms) {
      effect_rows[[length(effect_rows) + 1L]] <- extract_hr(
        fit_models[[model_name]],
        term,
        model_name,
        cohort,
        "All cohorts"
      )
    }
  }
}

for (cohort in names(clinical_terms)) {
  fit <- fit_piecewise_terms(cohort, "joint_high_indicator", "joint_high_indicator")
  effect_rows[[length(effect_rows) + 1L]] <- extract_hr(
    fit,
    "joint_high_indicator",
    "Joint-high vs joint-low + clinical",
    cohort,
    "Joint-high vs joint-low"
  )
  fit_others <- fit_piecewise_terms(cohort, "joint_high_vs_others", "joint_high_vs_others")
  effect_rows[[length(effect_rows) + 1L]] <- extract_hr(
    fit_others,
    "joint_high_vs_others",
    "Joint-high vs all others + clinical",
    cohort,
    "Joint-high vs all others"
  )
}

effects <- do.call(rbind, effect_rows)
write.csv(
  effects,
  file.path(output_dir, "piecewise_score_and_joint_high_estimates.csv"),
  row.names = FALSE
)

pool_effects <- function(d) {
  weights <- 1 / d$se^2
  pooled_beta <- sum(weights * d$beta) / sum(weights)
  pooled_se <- sqrt(1 / sum(weights))
  q_stat <- sum(weights * (d$beta - pooled_beta)^2)
  degrees <- nrow(d) - 1
  i_squared <- if (q_stat > 0 && degrees > 0) {
    max(0, (q_stat - degrees) / q_stat) * 100
  } else {
    0
  }
  data.frame(
    analysis_set = unique(d$analysis_set),
    model = unique(d$model),
    term = unique(d$term),
    period = unique(d$period),
    k_cohorts = nrow(d),
    pooled_hr = exp(pooled_beta),
    ci_lower = exp(pooled_beta - 1.96 * pooled_se),
    ci_upper = exp(pooled_beta + 1.96 * pooled_se),
    p_value = 2 * pnorm(-abs(pooled_beta / pooled_se)),
    i_squared = i_squared,
    stringsAsFactors = FALSE
  )
}

effects$analysis_set <- factor(
  effects$analysis_set,
  levels = c("All cohorts", "Joint-high vs joint-low", "Joint-high vs all others")
)
pooled_effects <- do.call(
  rbind,
  lapply(
    split(
      effects,
      interaction(
        effects$analysis_set,
        effects$model,
        effects$term,
        effects$period,
        drop = TRUE
      )
    ),
    pool_effects
  )
)
write.csv(
  pooled_effects,
  file.path(output_dir, "piecewise_score_and_joint_high_pooled.csv"),
  row.names = FALSE
)

## ---------------------------------------------------------------------------
## 5. Censoring-weighted C-index and optimism correction
## ---------------------------------------------------------------------------

c_index_from_lp <- function(time, event, linear_predictor, ymax = 24) {
  prediction <- data.frame(
    OS_months = time,
    OS_event = event,
    linear_predictor = linear_predictor
  )
  result <- concordance(
    Surv(OS_months, OS_event) ~ linear_predictor,
    data = prediction,
    timewt = "S",
    ymax = ymax,
    reverse = TRUE
  )
  c(
    c_index = unname(result$concordance),
    variance = unname(result$var)
  )
}

model_formulas <- list(
  "Clinical" = NULL,
  "Clinical + HS" = "z_HS",
  "Clinical + FS" = "z_FS",
  "Clinical + HF" = "HF_z",
  "Clinical + HS + FS" = c("z_HS", "z_FS")
)

apparent_rows <- list()
bootstrap_rows <- list()
delta_rows <- list()

for (cohort in names(clinical_terms)) {
  required <- unique(c(
    "OS_months", "OS_event", "HF_z", "z_HS", "z_FS",
    clinical_terms[[cohort]]
  ))
  d <- dat[dat$cohort == cohort, , drop = FALSE]
  d <- d[complete.cases(d[, required, drop = FALSE]), , drop = FALSE]
  d$OS_months[d$OS_months <= 0] <- 0.01

  fits <- list()
  apparent <- list()
  for (model_name in names(model_formulas)) {
    score_terms <- model_formulas[[model_name]]
    rhs <- paste(c(score_terms, clinical_terms[[cohort]]), collapse = " + ")
    formula <- as.formula(paste("Surv(OS_months, OS_event) ~", rhs))
    fit <- coxph(formula, data = d, ties = "efron", x = TRUE)
    fits[[model_name]] <- fit
    c_result <- c_index_from_lp(
      d$OS_months,
      d$OS_event,
      predict(fit, newdata = d, type = "lp")
    )
    apparent[[model_name]] <- c_result
    apparent_rows[[length(apparent_rows) + 1L]] <- data.frame(
      cohort = cohort,
      model = model_name,
      n = nrow(d),
      events = sum(d$OS_event),
      apparent_c_index = c_result["c_index"],
      ci_lower = c_result["c_index"] - 1.96 * sqrt(c_result["variance"]),
      ci_upper = c_result["c_index"] + 1.96 * sqrt(c_result["variance"]),
      stringsAsFactors = FALSE
    )
  }

  bootstrap_count <- 500
  bootstrap_success <- 0
  optimism_values <- setNames(vector("list", length(fits)), names(fits))
  paired_original_c <- list()

  for (b in seq_len(bootstrap_count)) {
    indices <- sample(seq_len(nrow(d)), replace = TRUE)
    boot <- d[indices, , drop = FALSE]
    if (length(unique(boot$OS_event)) < 2 || sum(boot$OS_event) < 5) next

    boot_fits <- list()
    boot_c <- list()
    original_c <- list()
    valid <- TRUE
    for (model_name in names(model_formulas)) {
      score_terms <- model_formulas[[model_name]]
      rhs <- paste(c(score_terms, clinical_terms[[cohort]]), collapse = " + ")
      formula <- as.formula(paste("Surv(OS_months, OS_event) ~", rhs))
      fit <- tryCatch(
        coxph(formula, data = boot, ties = "efron", x = TRUE),
        error = function(e) NULL
      )
      if (is.null(fit)) {
        valid <- FALSE
        break
      }
      boot_lp <- tryCatch(predict(fit, newdata = boot, type = "lp"), error = function(e) NULL)
      original_lp <- tryCatch(predict(fit, newdata = d, type = "lp"), error = function(e) NULL)
      if (is.null(boot_lp) || is.null(original_lp)) {
        valid <- FALSE
        break
      }
      boot_result <- c_index_from_lp(boot$OS_months, boot$OS_event, boot_lp)
      original_result <- c_index_from_lp(d$OS_months, d$OS_event, original_lp)
      boot_c[[model_name]] <- boot_result["c_index"]
      original_c[[model_name]] <- original_result["c_index"]
    }
    if (!valid) next

    bootstrap_success <- bootstrap_success + 1
    for (model_name in names(fits)) {
      optimism_values[[model_name]] <- c(
        optimism_values[[model_name]],
        boot_c[[model_name]] - original_c[[model_name]]
      )
    }
    for (comparison in c(
      "Clinical + HF - Clinical",
      "Clinical + HF - Clinical + HS",
      "Clinical + HS + FS - Clinical + HS",
      "Clinical + HS + FS - Clinical"
    )) {
      model_a <- switch(
        comparison,
        "Clinical + HF - Clinical" = "Clinical + HF",
        "Clinical + HF - Clinical + HS" = "Clinical + HF",
        "Clinical + HS + FS - Clinical + HS" = "Clinical + HS + FS",
        "Clinical + HS + FS - Clinical" = "Clinical + HS + FS"
      )
      model_b <- switch(
        comparison,
        "Clinical + HF - Clinical" = "Clinical",
        "Clinical + HF - Clinical + HS" = "Clinical + HS",
        "Clinical + HS + FS - Clinical + HS" = "Clinical + HS",
        "Clinical + HS + FS - Clinical" = "Clinical"
      )
      delta_rows[[length(delta_rows) + 1L]] <- data.frame(
        cohort = cohort,
        comparison = comparison,
        bootstrap_delta = unname(original_c[[model_a]] - original_c[[model_b]]),
        stringsAsFactors = FALSE
      )
    }
  }

  corrected <- lapply(names(fits), function(model_name) {
    apparent_value <- unname(apparent[[model_name]]["c_index"])
    optimism <- mean(optimism_values[[model_name]], na.rm = TRUE)
    data.frame(
      cohort = cohort,
      model = model_name,
      bootstrap_success = bootstrap_success,
      apparent_c_index = apparent_value,
      mean_optimism = optimism,
      optimism_corrected_c_index = apparent_value - optimism,
      stringsAsFactors = FALSE
    )
  })
  bootstrap_rows <- c(bootstrap_rows, corrected)
}

apparent_c <- do.call(rbind, apparent_rows)
corrected_c <- do.call(rbind, bootstrap_rows)
delta_boot <- do.call(rbind, delta_rows)

delta_summary <- do.call(
  rbind,
  lapply(split(delta_boot, interaction(delta_boot$cohort, delta_boot$comparison, drop = TRUE)), function(d) {
    position_a <- which(
      apparent_c$cohort == d$cohort[1] &
        apparent_c$model == sub(" - .*$", "", d$comparison[1])
    )
    position_b <- which(
      apparent_c$cohort == d$cohort[1] &
        apparent_c$model == sub("^.* - ", "", d$comparison[1])
    )
    apparent_delta <- apparent_c$apparent_c_index[position_a] -
      apparent_c$apparent_c_index[position_b]
    data.frame(
      cohort = d$cohort[1],
      comparison = d$comparison[1],
      apparent_delta_c = apparent_delta,
      bootstrap_ci_lower = quantile(d$bootstrap_delta, 0.025, na.rm = TRUE),
      bootstrap_ci_upper = quantile(d$bootstrap_delta, 0.975, na.rm = TRUE),
      successful_resamples = nrow(d),
      stringsAsFactors = FALSE
    )
  })
)

write.csv(
  apparent_c,
  file.path(output_dir, "cindex_apparent_by_cohort.csv"),
  row.names = FALSE
)
write.csv(
  corrected_c,
  file.path(output_dir, "cindex_optimism_corrected_by_cohort.csv"),
  row.names = FALSE
)
write.csv(
  delta_summary,
  file.path(output_dir, "cindex_incremental_differences.csv"),
  row.names = FALSE
)

cat("\n=== Joint-high/HF-high overlap ===\n")
print(overlap, row.names = FALSE)
cat("\n=== Joint-high versus joint-low microenvironment ===\n")
print(tme_comparison, row.names = FALSE)
cat("\n=== Nested likelihood-ratio tests ===\n")
print(lrt, row.names = FALSE)
cat("\n=== Fisher combined likelihood-ratio tests ===\n")
print(fisher, row.names = FALSE)
cat("\n=== Pooled piecewise effects ===\n")
print(pooled_effects, row.names = FALSE)
cat("\n=== Apparent C-index ===\n")
print(apparent_c, row.names = FALSE)
cat("\n=== Optimism-corrected C-index ===\n")
print(corrected_c, row.names = FALSE)
cat("\n=== Incremental C-index differences ===\n")
print(delta_summary, row.names = FALSE)
