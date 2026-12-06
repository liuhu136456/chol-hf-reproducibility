## Analysis: E6 - tumor-only patient-level paired comparisons for GSE138709
## Date: 2026-12-02
## Random seed: 42
## R: 4.6.1
## Key packages: base R only

set.seed(42)

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- sub("^--file=", "", script_arg[[1]])
analysis_dir <- normalizePath(dirname(script_path), winslash = "/", mustWork = TRUE)
output_dir <- file.path(analysis_dir, "e6_single_cell")
pair_path <- file.path(output_dir, "GSE138709_tumor_patient_pairs.csv")
pairs <- read.csv(pair_path, check.names = FALSE, stringsAsFactors = FALSE)

rank_biserial_paired <- function(differences) {
  differences <- differences[is.finite(differences) & differences != 0]
  if (length(differences) == 0L) {
    return(NA_real_)
  }
  ranks <- rank(abs(differences), ties.method = "average")
  positive <- sum(ranks[differences > 0])
  negative <- sum(ranks[differences < 0])
  (positive - negative) / (positive + negative)
}

rows <- list()
for (gene in unique(pairs$gene)) {
  for (comparison in unique(pairs$comparison)) {
    selected <- pairs[
      pairs$gene == gene & pairs$comparison == comparison,
      ,
      drop = FALSE
    ]
    if (nrow(selected) < 2L) {
      next
    }
    differences <- selected$paired_difference
    test <- tryCatch(
      suppressWarnings(
        wilcox.test(
          selected$epithelial_value,
          selected$reference_value,
          paired = TRUE,
          alternative = "two.sided",
          exact = TRUE,
          correct = FALSE,
          conf.int = TRUE
        )
      ),
      error = function(e) NULL
    )
    rows[[length(rows) + 1L]] <- data.frame(
      gene = gene,
      comparison = comparison,
      n_pairs = nrow(selected),
      n_nonzero_pairs = sum(differences != 0),
      patients = paste(selected$patient_id, collapse = ";"),
      median_epithelial = median(selected$epithelial_value),
      median_reference = median(selected$reference_value),
      median_paired_difference = median(differences),
      rank_biserial = rank_biserial_paired(differences),
      hodges_lehmann = if (is.null(test)) {
        NA_real_
      } else {
        unname(test$estimate)
      },
      ci_lower = if (is.null(test)) {
        NA_real_
      } else {
        unname(test$conf.int[1])
      },
      ci_upper = if (is.null(test)) {
        NA_real_
      } else {
        unname(test$conf.int[2])
      },
      p_value = if (is.null(test)) NA_real_ else test$p.value,
      test_method = "Exact two-sided Wilcoxon signed-rank",
      stringsAsFactors = FALSE
    )
  }
}

results <- do.call(rbind, rows)
results$fdr_bh <- p.adjust(results$p_value, method = "BH")
write.csv(
  results,
  file.path(output_dir, "GSE138709_tumor_patient_exact_tests.csv"),
  row.names = FALSE
)

print(results, row.names = FALSE)
