## Analysis: E1 - ferroptosis gene-set annotation and directionality audit
## Date: 2026-11-23
## Random seed: 42
## R: 4.6.1
## Key packages: base R only

set.seed(42)

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- sub("^--file=", "", script_arg[[1]])
analysis_dir <- normalizePath(dirname(script_path), winslash = "/", mustWork = TRUE)
revision_root <- dirname(analysis_dir)
manuscript_root <- dirname(revision_root)
project_root <- dirname(manuscript_root)
output_dir <- file.path(analysis_dir, "e1_gene_audit")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

read_gene_list <- function(path) {
  values <- trimws(readLines(path, warn = FALSE, encoding = "UTF-8"))
  unique(toupper(values[values != ""]))
}

original_core_path <- file.path(
  project_root,
  "results",
  "ferroptosis_core_genes.txt"
)
final_core_path <- file.path(
  project_root,
  "results",
  "ferroptosis_core_genes_v2.txt"
)
gene_set_dir <- file.path(project_root, "data", "gene_sets")

original_core <- read_gene_list(original_core_path)
final_core <- read_gene_list(final_core_path)
hypoxia_genes <- read_gene_list(file.path(gene_set_dir, "hypoxia_genes.txt"))
ferrdb_driver <- read_gene_list(file.path(gene_set_dir, "ferroptosis_driver.txt"))
ferrdb_suppressor <- read_gene_list(
  file.path(gene_set_dir, "ferroptosis_suppressor.txt")
)
ferrdb_marker <- read_gene_list(file.path(gene_set_dir, "ferroptosis_marker.txt"))
ferrdb_unclassified <- read_gene_list(
  file.path(gene_set_dir, "ferroptosis_unclassified.txt")
)
ferrdb_union <- read_gene_list(file.path(gene_set_dir, "ferroptosis_genes.txt"))
kegg_ferroptosis <- read_gene_list(
  file.path(gene_set_dir, "ferroptosis_kegg.txt")
)

original_pro_14 <- c(
  "ACSL4", "ALOX15", "LPCAT3", "TFRC", "NCOA4", "SAT1", "GLS2",
  "ACSL3", "PTGS2", "VDAC2", "VDAC3", "CARS1", "SLC11A2", "FDFT1"
)
revised_pro_13 <- setdiff(original_pro_14, "ACSL3")
defense_12 <- c(
  "GPX4", "SLC7A11", "SLC3A2", "AIFM2", "DHODH", "NFE2L2",
  "FTH1", "FTL", "GCH1", "GCLC", "GCLM", "SLC40A1"
)
context_suppressor_acsl3 <- c("ACSL3")

audit_genes <- unique(c(original_core, final_core))
audit <- data.frame(
  gene = audit_genes,
  in_original_143 = audit_genes %in% original_core,
  in_final_142 = audit_genes %in% final_core,
  removed_from_final = (
    audit_genes %in% original_core &
      !audit_genes %in% final_core
  ),
  ferrdb_driver = audit_genes %in% ferrdb_driver,
  ferrdb_suppressor = audit_genes %in% ferrdb_suppressor,
  ferrdb_marker = audit_genes %in% ferrdb_marker,
  ferrdb_unclassified = audit_genes %in% ferrdb_unclassified,
  ferrdb_union = audit_genes %in% ferrdb_union,
  kegg_ferroptosis = audit_genes %in% kegg_ferroptosis,
  hypoxia_overlap = audit_genes %in% hypoxia_genes,
  original_pro_panel = audit_genes %in% original_pro_14,
  revised_pro_panel = audit_genes %in% revised_pro_13,
  defense_panel = audit_genes %in% defense_12,
  acsl3_separate_context = audit_genes %in% context_suppressor_acsl3,
  stringsAsFactors = FALSE
)

audit$ferrdb_dual <- audit$ferrdb_driver & audit$ferrdb_suppressor
audit$annotation_status <- ifelse(
  audit$removed_from_final,
  "Removed from final score set",
  ifelse(
    audit$acsl3_separate_context,
    "Context-dependent; suppressor-dominant in cholangiocarcinoma",
    ifelse(
      audit$ferrdb_dual,
      "Context-dependent/dual annotation in FerrDb",
      ifelse(
        audit$ferrdb_driver,
        "Driver annotation in FerrDb",
        ifelse(
          audit$ferrdb_suppressor,
          "Suppressor annotation in FerrDb",
          ifelse(
            audit$ferrdb_marker,
            "Marker annotation in FerrDb",
            ifelse(
              audit$ferrdb_unclassified,
              "Unclassified annotation in FerrDb",
              "Not represented in local FerrDb export; literature curation only"
            )
          )
        )
      )
    )
  )
)
audit$annotation_note <- ifelse(
  audit$gene == "ACSL3",
  paste0(
    "Removed from the pro-ferroptotic anchor. In CCA, ACSL3 is ",
    "associated with RSL3 resistance; knockdown increases sensitivity. ",
    "Its role is context-dependent and should not be used as a ",
    "unidirectional pro-ferroptotic marker."
  ),
  ifelse(
    audit$gene == "GABARAP" & audit$removed_from_final,
    "Excluded from the scoring set because of frequent non-detection in ICGC.",
    ifelse(
      audit$ferrdb_dual,
      "FerrDb contains both driver and suppressor records; direction is context-dependent.",
      ifelse(
        !audit$ferrdb_union,
        "The local FerrDb export does not contain this symbol; retain only with an explicit literature source.",
        ""
      )
    )
  )
)
audit <- audit[order(audit$gene), , drop = FALSE]
write.csv(
  audit,
  file.path(output_dir, "gene_annotation_audit.csv"),
  row.names = FALSE
)

final_audit <- audit[audit$in_final_142, , drop = FALSE]
gene_set_summary <- data.frame(
  item = c(
    "Original core genes",
    "Final core genes",
    "Hypoxia genes",
    "Original core-hypoxia overlap",
    "Final core-hypoxia overlap",
    "Original core + hypoxia union",
    "Final genes represented in local FerrDb export",
    "Final genes absent from local FerrDb export",
    "FerrDb genes with both driver and suppressor records",
    "Final genes with dual driver/suppressor records",
    "Original pro anchor genes",
    "Revised pro anchor genes after ACSL3 removal",
    "Defense anchor genes",
    "KEGG ferroptosis genes"
  ),
  value = c(
    length(original_core),
    length(final_core),
    length(hypoxia_genes),
    length(intersect(original_core, hypoxia_genes)),
    length(intersect(final_core, hypoxia_genes)),
    length(union(original_core, hypoxia_genes)),
    sum(final_audit$ferrdb_union),
    sum(!final_audit$ferrdb_union),
    length(intersect(ferrdb_driver, ferrdb_suppressor)),
    sum(final_audit$ferrdb_dual),
    length(original_pro_14),
    length(revised_pro_13),
    length(defense_12),
    length(kegg_ferroptosis)
  ),
  stringsAsFactors = FALSE
)
write.csv(
  gene_set_summary,
  file.path(output_dir, "gene_set_audit_summary.csv"),
  row.names = FALSE
)

cohort_config <- list(
  ICGC = list(
    expression = file.path(
      project_root,
      "results",
      "step0",
      "expr_ICGC.csv"
    ),
    score = file.path(
      project_root,
      "results",
      "step3",
      "step3_HF_score_ICGC.csv"
    )
  ),
  EMTAB = list(
    expression = file.path(
      project_root,
      "results",
      "step0",
      "expr_EMTAB.csv"
    ),
    score = file.path(
      project_root,
      "results",
      "step4",
      "step4_HF_EMTAB.csv"
    )
  ),
  TCGA = list(
    expression = file.path(
      project_root,
      "results",
      "step0",
      "expr_TCGA.csv"
    ),
    score = file.path(
      project_root,
      "results",
      "step4",
      "step4_HF_TCGA.csv"
    )
  )
)

joint_path <- file.path(
  manuscript_root,
  "analysis_coactivation_definition",
  "joint_high_sample_assignments.csv"
)
tme_path <- file.path(
  manuscript_root,
  "analysis_stromal_sensitivity",
  "cohort_survival_tissue_data.csv"
)
joint_assignments <- read.csv(
  joint_path,
  check.names = FALSE,
  stringsAsFactors = FALSE
)
joint_assignments$sample_key <- ifelse(
  joint_assignments$cohort == "TCGA",
  substr(joint_assignments$sample, 1, 12),
  joint_assignments$sample
)
tme_data <- read.csv(
  tme_path,
  check.names = FALSE,
  stringsAsFactors = FALSE
)
tme_data$sample_key <- ifelse(
  tme_data$cohort == "TCGA",
  substr(tme_data$sample_id, 1, 12),
  tme_data$sample_id
)

read_expression <- function(path) {
  expression <- read.csv(
    path,
    row.names = 1,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  expression <- as.matrix(expression)
  storage.mode(expression) <- "double"
  gene_names <- toupper(trimws(rownames(expression)))
  keep <- !is.na(gene_names) & gene_names != ""
  expression <- expression[keep, , drop = FALSE]
  gene_names <- gene_names[keep]
  if (anyDuplicated(gene_names)) {
    expression <- rowsum(expression, group = gene_names, reorder = TRUE)
    rownames(expression) <- sort(unique(gene_names))
  } else {
    rownames(expression) <- gene_names
  }
  expression
}

mean_z_score <- function(expression, genes) {
  matched <- intersect(genes, rownames(expression))
  if (length(matched) == 0L) {
    return(list(
      score = rep(NA_real_, ncol(expression)),
      matched = matched
    ))
  }
  selected <- expression[matched, , drop = FALSE]
  row_means <- rowMeans(selected, na.rm = TRUE)
  row_sds <- apply(selected, 1, sd, na.rm = TRUE)
  row_sds[!is.finite(row_sds) | row_sds == 0] <- 1
  z <- (selected - row_means) / row_sds
  list(
    score = colMeans(z, na.rm = TRUE),
    matched = matched
  )
}

fisher_ci <- function(rho, n) {
  if (
    is.na(rho) ||
      is.na(n) ||
      n <= 3L ||
      abs(rho) >= 1
  ) {
    return(c(lower = NA_real_, upper = NA_real_))
  }
  z_value <- atanh(rho)
  se <- 1 / sqrt(n - 3)
  c(
    lower = tanh(z_value - 1.96 * se),
    upper = tanh(z_value + 1.96 * se)
  )
}

spearman_result <- function(x, y, cohort, family, n_label = "") {
  valid <- is.finite(x) & is.finite(y)
  x <- x[valid]
  y <- y[valid]
  if (length(x) < 4L || length(unique(x)) < 2L || length(unique(y)) < 2L) {
    return(data.frame(
      cohort = cohort,
      family = family,
      x_variable = n_label,
      n = length(x),
      rho = NA_real_,
      ci_lower = NA_real_,
      ci_upper = NA_real_,
      p_value = NA_real_,
      stringsAsFactors = FALSE
    ))
  }
  test <- suppressWarnings(
    cor.test(x, y, method = "spearman", exact = FALSE)
  )
  interval <- fisher_ci(unname(test$estimate), length(x))
  data.frame(
    cohort = cohort,
    family = family,
    x_variable = n_label,
    n = length(x),
    rho = unname(test$estimate),
    ci_lower = unname(interval["lower"]),
    ci_upper = unname(interval["upper"]),
    p_value = test$p.value,
    stringsAsFactors = FALSE
  )
}

partial_spearman_result <- function(
  x,
  y,
  covariate,
  cohort,
  family,
  n_label = ""
) {
  valid <- is.finite(x) & is.finite(y) & is.finite(covariate)
  x <- x[valid]
  y <- y[valid]
  covariate <- covariate[valid]
  if (
    length(x) < 7L ||
      length(unique(x)) < 2L ||
      length(unique(y)) < 2L ||
      length(unique(covariate)) < 2L
  ) {
    return(data.frame(
      cohort = cohort,
      family = family,
      x_variable = n_label,
      n = length(x),
      rho = NA_real_,
      ci_lower = NA_real_,
      ci_upper = NA_real_,
      p_value = NA_real_,
      stringsAsFactors = FALSE
    ))
  }
  rank_x <- rank(x, ties.method = "average")
  rank_y <- rank(y, ties.method = "average")
  rank_covariate <- rank(covariate, ties.method = "average")
  residual_x <- residuals(lm(rank_x ~ rank_covariate))
  residual_y <- residuals(lm(rank_y ~ rank_covariate))
  rho <- unname(cor(residual_x, residual_y, method = "pearson"))
  effective_n <- length(x) - 3L
  interval <- fisher_ci(rho, effective_n)
  t_statistic <- rho * sqrt(effective_n / (1 - rho^2))
  p_value <- 2 * pt(-abs(t_statistic), df = effective_n)
  data.frame(
    cohort = cohort,
    family = family,
    x_variable = n_label,
    n = length(x),
    rho = rho,
    ci_lower = unname(interval["lower"]),
    ci_upper = unname(interval["upper"]),
    p_value = p_value,
    stringsAsFactors = FALSE
  )
}

rank_biserial <- function(x, group) {
  high <- x[group %in% "Joint-high"]
  high <- high[is.finite(high)]
  low <- x[group %in% "Joint-low"]
  low <- low[is.finite(low)]
  if (length(high) < 2L || length(low) < 2L) {
    return(c(
      n_high = length(high),
      n_low = length(low),
      median_high = NA_real_,
      median_low = NA_real_,
      rank_biserial = NA_real_,
      rank_biserial_ci_lower = NA_real_,
      rank_biserial_ci_upper = NA_real_,
      bootstrap_success = 0L,
      p_value = NA_real_
    ))
  }
  test <- suppressWarnings(wilcox.test(high, low, exact = FALSE))
  observed <- 2 * unname(test$statistic) /
    (length(high) * length(low)) - 1
  bootstrap_values <- replicate(
    2000L,
    {
      boot_high <- sample(high, length(high), replace = TRUE)
      boot_low <- sample(low, length(low), replace = TRUE)
      boot_test <- suppressWarnings(
        wilcox.test(boot_high, boot_low, exact = FALSE)
      )
      2 * unname(boot_test$statistic) /
        (length(boot_high) * length(boot_low)) - 1
    }
  )
  c(
    n_high = length(high),
    n_low = length(low),
    median_high = median(high),
    median_low = median(low),
    rank_biserial = observed,
    rank_biserial_ci_lower = unname(
      quantile(bootstrap_values, 0.025, na.rm = TRUE)
    ),
    rank_biserial_ci_upper = unname(
      quantile(bootstrap_values, 0.975, na.rm = TRUE)
    ),
    bootstrap_success = sum(is.finite(bootstrap_values)),
    p_value = test$p.value
  )
}

correlation_rows <- list()
group_rows <- list()
score_summary_rows <- list()

for (cohort in names(cohort_config)) {
  expression <- read_expression(cohort_config[[cohort]]$expression)
  score_data <- read.csv(
    cohort_config[[cohort]]$score,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  score_data$sample_key <- if (cohort == "TCGA") {
    substr(score_data$sample_id, 1, 12)
  } else {
    score_data$sample_id
  }
  joint <- joint_assignments[
    joint_assignments$cohort == cohort,
    ,
    drop = FALSE
  ]
  common_samples <- Reduce(
    intersect,
    list(colnames(expression), score_data$sample_key, joint$sample_key)
  )
  expression <- expression[, common_samples, drop = FALSE]
  score_data <- score_data[
    match(common_samples, score_data$sample_key),
    ,
    drop = FALSE
  ]
  joint <- joint[
    match(common_samples, joint$sample_key),
    ,
    drop = FALSE
  ]
  tme <- tme_data[
    tme_data$cohort == cohort,
    ,
    drop = FALSE
  ]
  tme <- tme[
    match(common_samples, tme$sample_key),
    ,
    drop = FALSE
  ]
  if (!identical(score_data$sample_key, joint$sample_key)) {
    stop(paste("Sample order mismatch after merge:", cohort))
  }
  if (!identical(score_data$sample_key, tme$sample_key)) {
    stop(paste("TME sample order mismatch after merge:", cohort))
  }

  pro14_result <- mean_z_score(expression, original_pro_14)
  pro13_result <- mean_z_score(expression, revised_pro_13)
  defense_result <- mean_z_score(expression, defense_12)
  acsl3_result <- mean_z_score(expression, context_suppressor_acsl3)
  fs_mean_z_142_result <- mean_z_score(expression, final_core)
  non_anchors <- setdiff(final_core, union(original_pro_14, defense_12))
  fs_without_anchors_result <- mean_z_score(expression, non_anchors)

  score_summary_rows[[length(score_summary_rows) + 1L]] <- data.frame(
    cohort = cohort,
    n = length(common_samples),
    pro14_matched = length(pro14_result$matched),
    pro13_matched = length(pro13_result$matched),
    defense12_matched = length(defense_result$matched),
    acsl3_matched = length(acsl3_result$matched),
    fs142_matched = length(fs_mean_z_142_result$matched),
    fs_without_anchor_matched = length(fs_without_anchors_result$matched),
    missing_pro14 = paste(
      setdiff(original_pro_14, pro14_result$matched),
      collapse = ";"
    ),
    missing_defense12 = paste(
      setdiff(defense_12, defense_result$matched),
      collapse = ";"
    ),
    stringsAsFactors = FALSE
  )

  full_fs <- score_data$ferroptosis_score
  correlation_rows[[length(correlation_rows) + 1L]] <- rbind(
    spearman_result(
      full_fs,
      pro14_result$score,
      cohort,
      "Full ssGSEA FS vs original pro14",
      "FS vs original pro14"
    ),
    spearman_result(
      full_fs,
      pro13_result$score,
      cohort,
      "Full ssGSEA FS vs revised pro13",
      "FS vs revised pro13"
    ),
    spearman_result(
      full_fs,
      defense_result$score,
      cohort,
      "Full ssGSEA FS vs defense12",
      "FS vs defense12"
    ),
    spearman_result(
      full_fs,
      acsl3_result$score,
      cohort,
      "Full ssGSEA FS vs ACSL3",
      "FS vs ACSL3"
    ),
    spearman_result(
      pro13_result$score,
      defense_result$score,
      cohort,
      "Revised pro13 vs defense12",
      "Pro13 vs defense12"
    ),
    spearman_result(
      fs_without_anchors_result$score,
      pro13_result$score,
      cohort,
      "FS without anchor genes vs revised pro13",
      "Non-anchor FS vs revised pro13"
    ),
    spearman_result(
      fs_without_anchors_result$score,
      defense_result$score,
      cohort,
      "FS without anchor genes vs defense12",
      "Non-anchor FS vs defense12"
    ),
    spearman_result(
      fs_without_anchors_result$score,
      acsl3_result$score,
      cohort,
      "FS without anchor genes vs ACSL3",
      "Non-anchor FS vs ACSL3"
    ),
    partial_spearman_result(
      full_fs,
      pro13_result$score,
      tme$stromal_z,
      cohort,
      "Full ssGSEA FS vs revised pro13, adjusted for ESTIMATE stromal",
      "Partial FS vs revised pro13 | stromal"
    ),
    partial_spearman_result(
      full_fs,
      defense_result$score,
      tme$stromal_z,
      cohort,
      "Full ssGSEA FS vs defense12, adjusted for ESTIMATE stromal",
      "Partial FS vs defense12 | stromal"
    ),
    partial_spearman_result(
      pro13_result$score,
      defense_result$score,
      tme$stromal_z,
      cohort,
      "Revised pro13 vs defense12, adjusted for ESTIMATE stromal",
      "Partial pro13 vs defense12 | stromal"
    ),
    partial_spearman_result(
      full_fs,
      pro13_result$score,
      tme$fibroblast_z,
      cohort,
      "Full ssGSEA FS vs revised pro13, adjusted for MCP fibroblast",
      "Partial FS vs revised pro13 | fibroblast"
    ),
    partial_spearman_result(
      full_fs,
      defense_result$score,
      tme$fibroblast_z,
      cohort,
      "Full ssGSEA FS vs defense12, adjusted for MCP fibroblast",
      "Partial FS vs defense12 | fibroblast"
    ),
    partial_spearman_result(
      pro13_result$score,
      defense_result$score,
      tme$fibroblast_z,
      cohort,
      "Revised pro13 vs defense12, adjusted for MCP fibroblast",
      "Partial pro13 vs defense12 | fibroblast"
    )
  )

  joint_group <- ifelse(
    joint$joint_group == "HS-high/FS-high",
    "Joint-high",
    ifelse(
      joint$joint_group == "HS-low/FS-low",
      "Joint-low",
      NA_character_
    )
  )
  metrics <- list(
    "Revised pro13" = pro13_result$score,
    "Defense12" = defense_result$score,
    "ACSL3" = acsl3_result$score
  )
  for (metric in names(metrics)) {
    result <- rank_biserial(metrics[[metric]], joint_group)
    group_rows[[length(group_rows) + 1L]] <- data.frame(
      cohort = cohort,
      metric = metric,
      n_high = unname(result["n_high"]),
      n_low = unname(result["n_low"]),
      median_high = unname(result["median_high"]),
      median_low = unname(result["median_low"]),
      median_difference = unname(result["median_high"]) -
        unname(result["median_low"]),
      rank_biserial = unname(result["rank_biserial"]),
      rank_biserial_ci_lower = unname(result["rank_biserial_ci_lower"]),
      rank_biserial_ci_upper = unname(result["rank_biserial_ci_upper"]),
      bootstrap_success = unname(result["bootstrap_success"]),
      p_value = unname(result["p_value"]),
      stringsAsFactors = FALSE
    )
  }
}

score_summary <- do.call(rbind, score_summary_rows)
correlations <- do.call(rbind, correlation_rows)
correlations$fdr_bh <- ave(
  correlations$p_value,
  correlations$family,
  FUN = function(p) p.adjust(p, method = "BH")
)
group_contrasts <- do.call(rbind, group_rows)
group_contrasts$fdr_bh <- ave(
  group_contrasts$p_value,
  group_contrasts$metric,
  FUN = function(p) p.adjust(p, method = "BH")
)

write.csv(
  score_summary,
  file.path(output_dir, "cohort_gene_coverage.csv"),
  row.names = FALSE
)
write.csv(
  correlations,
  file.path(output_dir, "directionality_correlations.csv"),
  row.names = FALSE
)
write.csv(
  group_contrasts,
  file.path(output_dir, "joint_high_anchor_scores.csv"),
  row.names = FALSE
)

format_p <- function(p) {
  ifelse(
    is.na(p),
    "NA",
    ifelse(p < 0.001, "<0.001", paste0("=", sprintf("%.3f", p)))
  )
}

annotation_counts <- table(final_audit$annotation_status)
annotation_count_lines <- c(
  "## Final-set annotation categories",
  "",
  sprintf(
    "- %s: %d",
    names(annotation_counts),
    as.integer(annotation_counts)
  ),
  ""
)

summary_lines <- c(
  "# E1 gene annotation and directionality audit",
  "",
  "## Gene-set provenance",
  "",
  sprintf(
    paste0(
      "- The final score set contains %d genes; the local FerrDb export ",
      "contains %d, and %d are literature-only in this audit."
    ),
    length(final_core),
    sum(final_audit$ferrdb_union),
    sum(!final_audit$ferrdb_union)
  ),
  annotation_count_lines,
  sprintf(
    "- %d FerrDb symbols have both driver and suppressor records, including %d ",
    length(intersect(ferrdb_driver, ferrdb_suppressor)),
    sum(final_audit$ferrdb_dual)
  ),
  "  genes in the final score set. Directional labels are therefore context-dependent.",
  "- The 142-gene set is a manually curated composite, not a canonical unidirectional",
  "  ferroptosis activation signature.",
  "",
  "## ACSL3",
  "",
  "- ACSL3 was incorrectly included in the original unqualified pro-ferroptotic anchor.",
  "- In cholangiocarcinoma, ACSL3 is associated with RSL3 resistance; ACSL3 silencing",
  "  increases sensitivity to RSL3 (Sae-Fung et al., npj Precision Oncology 2024).",
  "- ACSL3 was removed from the revised pro anchor and is reported separately as a",
  "  context-dependent suppressor.",
  "",
  "## Directionality",
  "",
  "- Spearman correlations use Fisher-z 95% CIs. BH FDR is calculated",
  "  separately across the three cohorts for each comparison family.",
  "- Anchor components use within-cohort, gene-wise z-score means. The",
  "  non-anchor sensitivity score is the mean z-score of the remaining 115",
  "  to 116 detected score genes; FS itself remains the original ssGSEA score.",
  "- Group contrasts report the rank-biserial effect and a 2,000-resample",
  "  bootstrap 95% CI; BH FDR is calculated across cohorts for each metric.",
  ""
)

for (family in unique(correlations$family)) {
  selected <- correlations[correlations$family == family, , drop = FALSE]
  summary_lines <- c(
    summary_lines,
    sprintf(
      "- %s: %s.",
      family,
      paste(
        sprintf(
          "%s rho=%.3f (%.3f to %.3f), P%s, FDR%s",
          selected$cohort,
          selected$rho,
          selected$ci_lower,
          selected$ci_upper,
          format_p(selected$p_value),
          format_p(selected$fdr_bh)
        ),
        collapse = "; "
      )
    )
  )
}

group_summary_lines <- c(
  "",
  "## Joint-high versus joint-low anchor scores",
  ""
)
for (metric in unique(group_contrasts$metric)) {
  selected <- group_contrasts[group_contrasts$metric == metric, , drop = FALSE]
  group_summary_lines <- c(
    group_summary_lines,
    sprintf(
      "- %s: %s.",
      metric,
      paste(
        sprintf(
          paste0(
            "%s n=%d vs %d, rank-biserial=%.3f ",
            "(95%% CI %.3f to %.3f), P%s, FDR%s"
          ),
          selected$cohort,
          selected$n_high,
          selected$n_low,
          selected$rank_biserial,
          selected$rank_biserial_ci_lower,
          selected$rank_biserial_ci_upper,
          format_p(selected$p_value),
          format_p(selected$fdr_bh)
        ),
        collapse = "; "
      )
    )
  )
}

summary_lines <- c(
  summary_lines,
  group_summary_lines,
  "",
  "## Interpretation guardrails",
  "",
  "- Correlation of FS with the pro and defense anchors does not identify ongoing",
  "  ferroptotic cell death or functional resistance.",
  "- The anchors are nested within the original composite score. The non-anchor",
  "  sensitivity reduces, but does not eliminate, this circularity.",
  "- Partial Spearman analyses adjusted for ESTIMATE stromal and MCP-counter",
  "  fibroblast scores test whether the pro/defense co-variation is explained",
  "  by measured tissue composition.",
  "- The defensible description is a mixed, context-dependent ferroptosis-related",
  "  transcriptional program.",
  "- Remove statements that HF-high tumors have an established adaptive,",
  "  ferroptosis-resistant phenotype.",
  ""
)
writeLines(
  summary_lines,
  file.path(output_dir, "E1_summary.md"),
  useBytes = TRUE
)

writeLines(
  c(
    "# Analysis Outputs",
    "",
    "Generated: 2026-11-23",
    "Study type: gene-set annotation and cross-sectional correlation audit",
    "",
    "## Tables",
    "- `Supplementary_Table_S2_Ferroptosis_Annotation.xlsx` - reviewer-ready workbook",
    "- `gene_annotation_audit.csv` - per-gene FerrDb and curated-panel audit",
    "- `gene_set_audit_summary.csv` - set-level provenance counts",
    "- `cohort_gene_coverage.csv` - gene coverage in each cohort",
    "- `directionality_correlations.csv` - revised directionality correlations",
    "- `joint_high_anchor_scores.csv` - joint-high versus joint-low anchor scores",
    "",
    "## Report",
    "- `E1_summary.md` - key findings and manuscript guardrails",
    "- `E1_Chinese_notes.md` - Chinese working summary",
    "- `README.md` - methods, provenance and manuscript decision",
    "",
    "## Script",
    "- `../e1_gene_annotation_directionality.R` - reproducible analysis code",
    ""
  ),
  file.path(output_dir, "_analysis_outputs.md"),
  useBytes = TRUE
)

cat("\n=== Gene-set summary ===\n")
print(gene_set_summary, row.names = FALSE)
cat("\n=== Directionality correlations ===\n")
print(
  correlations[
    ,
    c(
      "cohort",
      "family",
      "n",
      "rho",
      "ci_lower",
      "ci_upper",
      "p_value",
      "fdr_bh"
    )
  ],
  row.names = FALSE
)
cat("\n=== Joint-high anchor-score contrasts ===\n")
print(group_contrasts, row.names = FALSE)
