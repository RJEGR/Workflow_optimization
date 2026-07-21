# ====================================================================
# LOSO_metrics_core.R  -  Stage 5 fork (workflow/scripts/)
#
# Verbatim copy of the legacy metric core (originally under
# context/legacy_stage5/LOSO_metrics_core.R).  ONLY change vs. the
# legacy version: read_contigs() is refactored to accept sample_id
# and tool as explicit parameters, because Stage 4 emits contigs.csv
# under
#   {strategy}/{fold_id}/cov{cov}/{assembler}/transrate/contigs.csv
# and the legacy basename-parsing heuristic
#   asm_dir <- basename(dirname(csv_path))     # = "transrate"
#   tool    <- tail(strsplit(asm_dir, "_"),1)  # -> "transrate"
# does NOT recover (sample_id, tool) from that layout.
#
# The metric functions - calculate_metrics(), three_way_classify(),
# compute_cif() - are IDENTICAL to the legacy version.  They must
# stay identical: they are what the manuscript's section 3.2 metric
# is defined by, and any silent change would invalidate published
# numbers.  The audit-trail for reproducibility lives in
# context/legacy_stage5/LOSO_metrics_core.R.
#
# Public API:
#   read_contigs(csv_path, sample_id, tool)   -- REFACTORED (adapter)
#   calculate_metrics(df, reference_coverage_val, input_n_seq_tbl)  -- verbatim
#   three_way_classify(metrics_tbl, leak_tbl)                       -- verbatim
#   compute_cif(three_way_tbl)                                       -- verbatim
# ====================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(purrr)
  library(tibble)
  library(stringr)
})


# -----------------------------------------------------------------
# read_contigs(csv_path, sample_id, tool)
#
# ADAPTER refactor. Load a single TransRate contigs.csv and tag it
# with the (sample_id, tool) provided explicitly by the caller.
# The caller is the Snakemake rule, which already knows (fold_id,
# assembler) from wildcards; there is no need to parse the disk
# layout.
#
# Arguments:
#   csv_path   character(1) - absolute path to TransRate contigs.csv
#   sample_id  character(1) - canonical fold identifier used to join
#                             against input_n_seq_tbl (typically the
#                             Stage 4 wildcard fold_id, e.g. "S1_Fold05").
#   tool       character(1) - assembler label ("trinity", "rnaspades",
#                             "rnabloom").
#
# Returns:
#   grouped tibble (sample_id, tool) with at minimum
#     - contig_name
#     - length
#     - reference_coverage
#     - hits          (NA when no BLAST hit)
#   Missing columns are coerced to NA so calculate_metrics() never
#   breaks on TransRate version drift.
#
# Returns NULL on unreadable / empty inputs (callers must check).
# -----------------------------------------------------------------
read_contigs <- function(csv_path, sample_id, tool) {

  stopifnot(
    is.character(csv_path),  length(csv_path)  == 1L,
    is.character(sample_id), length(sample_id) == 1L, nzchar(sample_id),
    is.character(tool),      length(tool)      == 1L, nzchar(tool)
  )

  df <- tryCatch(
    suppressWarnings(readr::read_csv(csv_path, show_col_types = FALSE)),
    error = function(e) NULL
  )
  if (is.null(df) || nrow(df) == 0) return(NULL)

  for (col in c("reference_coverage", "hits", "length")) {
    if (!col %in% colnames(df)) df[[col]] <- NA
  }

  df <- df %>%
    dplyr::mutate(
      tool      = tool,
      sample_id = sample_id
    ) %>%
    dplyr::group_by(sample_id, tool)

  return(df)
}


# -----------------------------------------------------------------
# calculate_metrics(df, reference_coverage_val, input_n_seq_tbl)
#
# VERBATIM from legacy LOSO_metrics_core.R.
#
# Compute TP / FP / TN / FN counts at one or more coverage thresholds.
# Mirrors the Behera et al. (2022) categorization used in manuscript
# section 3.2; default threshold = 0.90 (full-length 90% identity RBH).
#
# Inputs:
#   df                     grouped tibble from read_contigs()
#   reference_coverage_val numeric scalar or vector of thresholds in [0,1]
#   input_n_seq_tbl        tibble with cols (sample_id, InputNsequences) -
#                          the number of test-set reference sequences
#                          (used as the denominator of sensitivity).
#
# Returns a tibble with one row per (sample_id, tool, threshold) and
# columns: rawcontigs, TP, FP, TN, FN, sensitivity, precision, F1.
# -----------------------------------------------------------------
calculate_metrics <- function(df,
                              reference_coverage_val = 0.90,
                              input_n_seq_tbl) {

  stopifnot(
    !is.null(df),
    all(c("reference_coverage", "hits") %in% colnames(df)),
    is.numeric(reference_coverage_val),
    is.data.frame(input_n_seq_tbl),
    all(c("sample_id", "InputNsequences") %in% colnames(input_n_seq_tbl))
  )

  group_cols <- dplyr::group_vars(df)
  if (length(group_cols) == 0) group_cols <- c("sample_id", "tool")

  IS_CHIMERIC <- 0   # reference_coverage == 0 means "no BLAST evidence"

  # Behera et al. (2022) collapses partial and no-hit contigs into a
  # single FP bucket; the split is retained as FP_partial / FP_nohit
  # for diagnostics.
  result <- df %>%
    dplyr::ungroup() %>%
    tidyr::crossing(coverage_threshold = reference_coverage_val) %>%
    dplyr::mutate(
      ref_cov_clean = ifelse(is.na(reference_coverage), 0, reference_coverage)
    ) %>%
    dplyr::group_by(across(all_of(c(group_cols, "coverage_threshold")))) %>%
    dplyr::summarise(
      rawcontigs = dplyr::n(),
      TP         = sum(ref_cov_clean >= coverage_threshold, na.rm = TRUE),
      FP_partial = sum(ref_cov_clean > IS_CHIMERIC &
                       ref_cov_clean < coverage_threshold, na.rm = TRUE),
      FP_nohit   = sum(ref_cov_clean <= IS_CHIMERIC, na.rm = TRUE),
      TP_refs    = dplyr::n_distinct(hits[ref_cov_clean >= coverage_threshold]),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      FP = FP_partial + FP_nohit                # Behera FP collapsed
    ) %>%
    dplyr::left_join(input_n_seq_tbl, by = "sample_id") %>%
    dplyr::mutate(
      FN = pmax(0L, InputNsequences - TP_refs),
      precision   = ifelse((TP + FP) > 0, TP / (TP + FP), NA_real_),
      sensitivity = ifelse(InputNsequences > 0, TP_refs / InputNsequences, NA_real_),
      F1 = ifelse((precision + sensitivity) > 0,
                  2 * precision * sensitivity / (precision + sensitivity),
                  NA_real_)
    ) %>%
    dplyr::rename(reference_coverage_val = coverage_threshold) %>%
    dplyr::select(
      all_of(group_cols), reference_coverage_val,
      rawcontigs, TP, FP, FP_partial, FP_nohit, TP_refs, FN,
      InputNsequences,
      precision, sensitivity, F1
    )

  return(result)
}


# -----------------------------------------------------------------
# three_way_classify(metrics_tbl, leak_tbl)
#
# VERBATIM from legacy LOSO_metrics_core.R.
#
# Augment per-assembly metrics with the three-way TP / FP_paralog /
# FP_spurious decomposition by intersecting test-reference hits with
# the BLAST-against-training leakage audit.
# -----------------------------------------------------------------
three_way_classify <- function(metrics_tbl, leak_tbl) {

  stopifnot(
    is.data.frame(metrics_tbl),
    is.data.frame(leak_tbl),
    all(c("assembly", "hits_pident90_qcov80") %in% colnames(leak_tbl))
  )

  # Legacy leakage table keys assemblies by "sample_id_tool" basename;
  # here we pre-parse (sample_id, tool) from that key and aggregate.
  # In the Stage 5 pipeline the leakage rows are already one per
  # (sample_id, tool), so the group-by is a no-op in practice.
  leak_key <- leak_tbl %>%
    dplyr::mutate(
      asm_bs    = sub("_dir$", "", assembly),
      tool      = stringr::str_extract(asm_bs, "[^_]+$"),
      sample_id = sub("_[^_]+$", "", asm_bs),
      sample_id = gsub("_200x_PE|_100x_PE|_50x_PE", "", sample_id)
    ) %>%
    dplyr::select(sample_id, tool, n_leak_high = hits_pident90_qcov80) %>%
    dplyr::group_by(sample_id, tool) %>%
    dplyr::summarise(n_leak_high = sum(n_leak_high, na.rm = TRUE),
                     .groups = "drop")

  out <- metrics_tbl %>%
    dplyr::left_join(leak_key, by = c("sample_id", "tool")) %>%
    dplyr::mutate(
      n_leak_high = tidyr::replace_na(n_leak_high, 0L),
      n_non_tp = pmax(0L, rawcontigs - TP),
      FP_paralog  = pmin(n_non_tp, n_leak_high),
      FP_spurious = pmax(0L, rawcontigs - TP - FP_paralog),
      precision_ood       = ifelse(rawcontigs > 0, TP / rawcontigs, NA_real_),
      precision_combined  = ifelse(rawcontigs > 0,
                                   (TP + FP_paralog) / rawcontigs,
                                   NA_real_)
    ) %>%
    dplyr::select(-n_non_tp)

  return(out)
}


# -----------------------------------------------------------------
# compute_cif(three_way_tbl)
#
# VERBATIM from legacy LOSO_metrics_core.R.
#
# Circularity Inflation Factor (CIF) per (tool, threshold), summarised
# over held-out superfamilies.
#   CIF == 1  -> random-CV would have given the same precision as LOSO
#   CIF >> 1  -> random-CV was inflated by within-family homology
# -----------------------------------------------------------------
compute_cif <- function(three_way_tbl) {

  stopifnot(
    all(c("tool", "reference_coverage_val",
          "precision_ood", "precision_combined") %in% colnames(three_way_tbl))
  )

  per_assembly <- three_way_tbl %>%
    dplyr::mutate(
      CIF_assembly = ifelse(precision_ood > 0,
                            precision_combined / precision_ood,
                            NA_real_)
    )

  per_tool <- per_assembly %>%
    dplyr::group_by(tool, reference_coverage_val) %>%
    dplyr::summarise(
      n_assemblies    = dplyr::n(),
      median_CIF      = median(CIF_assembly, na.rm = TRUE),
      mean_CIF        = mean(CIF_assembly,   na.rm = TRUE),
      sd_CIF          = sd(CIF_assembly,     na.rm = TRUE),
      mean_p_ood      = mean(precision_ood,      na.rm = TRUE),
      mean_p_combined = mean(precision_combined, na.rm = TRUE),
      .groups = "drop"
    )

  list(per_assembly = per_assembly, per_tool = per_tool)
}
