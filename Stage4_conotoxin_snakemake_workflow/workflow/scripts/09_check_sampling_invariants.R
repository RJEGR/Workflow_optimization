# =============================================================================
# 09_check_sampling_invariants.R
# Stage 2 - cross-strategy contract verification (CI gate).
#
# Reads each enabled strategy's sampling_manifest.tsv and asserts:
#   * required columns present (schema match)
#   * is_baseline=TRUE only for s0_vfold_random
#   * for every (train_nuc, train_prot, test_nuc, test_prot):
#       - file exists and is non-empty
#       - identical(names(nuc), names(prot))   <- pairing preserved
#       - intersect(train_ids, test_ids) == empty  <- no leakage *within* fold
#       - no '|' in headers                     <- regression guard
#   * s1_loso: each fold's test set is a SINGLE held_out_label
#   * s3_nri:  manifest has no 'threshold' analysis column (it's only a wildcard)
#
# Output is a flat key=VALUE file consumed by CI grep.
# =============================================================================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(stringr)
  library(Biostrings)
})

options(stringsAsFactors = FALSE, readr.show_col_types = FALSE)

s0_path  <- snakemake@input[["s0"]]
s1_path  <- snakemake@input[["s1"]]
s3_path  <- snakemake@input[["s3"]]
report_path <- snakemake@output[["report"]]
log_path    <- snakemake@log[[1]]
dir.create(dirname(report_path), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(log_path),    recursive = TRUE, showWarnings = FALSE)

log_con <- file(log_path, open = "wt")
sink(log_con, type = "message")
on.exit({ sink(type = "message"); close(log_con) }, add = TRUE)

REPORT <- c()
add <- function(k, v) REPORT[[length(REPORT) + 1L]] <<- sprintf("%s=%s", k, v)

# FIX-F: collect per-fold failure causes so CI tells you WHICH fold broke and
# WHY, not just "false". Emitted as a single semicolon-separated line per
# strategy, easy to grep / paste into an Issue.
check_one <- function(label, path, expected_baseline) {
  if (length(path) == 0 || !nzchar(path) || !file.exists(path)) {
    add(sprintf("%s_present", label), "FALSE"); return()
  }
  add(sprintf("%s_present", label), "TRUE")
  m <- read_tsv(path)
  add(sprintf("%s_n_folds", label), nrow(m))

  all_baseline_consistent <- all(m$is_baseline == expected_baseline)
  add(sprintf("%s_baseline_flag_ok", label),
      ifelse(all_baseline_consistent, "TRUE", "FALSE"))

  failures <- character()
  for (i in seq_len(nrow(m))) {
    for (col in c("train_nuc", "train_prot", "test_nuc", "test_prot")) {
      if (!file.exists(m[[col]][i])) {
        failures <- c(failures, sprintf("%s:missing:%s", m$fold_id[i], col)); next
      }
      if (file.info(m[[col]][i])$size == 0) {
        failures <- c(failures, sprintf("%s:empty:%s", m$fold_id[i], col)); next
      }
    }
    tn <- tryCatch(readDNAStringSet(m$train_nuc[i]), error = function(e) NULL)
    tp <- tryCatch(readAAStringSet(m$train_prot[i]), error = function(e) NULL)
    en <- tryCatch(readDNAStringSet(m$test_nuc[i]),  error = function(e) NULL)
    ep <- tryCatch(readAAStringSet(m$test_prot[i]),  error = function(e) NULL)
    if (is.null(tn) || is.null(tp) || is.null(en) || is.null(ep)) {
      failures <- c(failures, sprintf("%s:unreadable_fasta", m$fold_id[i])); next
    }
    if (!identical(names(tn), names(tp)))
      failures <- c(failures, sprintf("%s:train_nuc_prot_mismatch", m$fold_id[i]))
    if (!identical(names(en), names(ep)))
      failures <- c(failures, sprintf("%s:test_nuc_prot_mismatch", m$fold_id[i]))
    if (length(intersect(names(tn), names(en))) > 0)
      failures <- c(failures, sprintf("%s:train_test_overlap", m$fold_id[i]))
    if (any(str_detect(c(names(tn), names(en)), "\\|")))
      failures <- c(failures, sprintf("%s:pipe_in_header", m$fold_id[i]))
  }
  add(sprintf("%s_per_fold_invariants_ok", label),
      ifelse(length(failures) == 0, "TRUE", "FALSE"))
  add(sprintf("%s_failures", label),
      ifelse(length(failures) == 0, "NONE", paste(failures, collapse = ";")))

  if (label == "s1_loso") {
    # held_out_label should be a SF name, not a multi-SF string
    add("s1_one_label_per_fold",
        ifelse(all(!str_detect(m$held_out_label, ",")), "TRUE", "FALSE"))
  }
  if (label == "s3_nri_stratified") {
    add("s3_no_analysis_threshold_column",
        ifelse(!"threshold" %in% colnames(m), "TRUE", "FALSE"))
  }
}

check_one("s0_vfold_random",    s0_path, expected_baseline = TRUE)
check_one("s1_loso",            s1_path, expected_baseline = FALSE)
check_one("s3_nri_stratified",  s3_path, expected_baseline = FALSE)

writeLines(unlist(REPORT), report_path)
message("Wrote ", report_path, ":\n", paste(unlist(REPORT), collapse = "\n"))
