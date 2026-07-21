# ====================================================================
# accuracy_row.R
#
# Stage 5 - one invocation per (fold_id, assembler) row of
# assembly_manifest.tsv (120 invocations total: 40 folds x 3 assemblers).
#
# Composes the legacy LOSO framework verbatim:
#   1. read_contigs(contigs.csv, sample_id=fold_id, tool=assembler)
#         -> uses TransRate CRBB reference_coverage (contigs vs test_nuc)
#   2. calculate_metrics(df, ref_cov_threshold, input_n_seq_tbl)
#         -> Behera 2022 section 3.2: TP/FP/TP_refs/precision/sensitivity/F1
#   3. three_way_classify(metrics, leak_tbl)
#         -> Grimm 2015 / Bernett 2024: FP_paralog / FP_spurious /
#            precision_ood / precision_combined
#   4. compute_cif(three_way)  -> CIF_assembly
#   5. Grimm flags (this script only):
#         grimm_type_1_flag = (n_train_hits_high > 0) AND (strategy in type1_scope)
#         grimm_type_2_flag = (precision_combined - precision_ood) > type2_cif_delta_tau
#
# The output row schema (19 columns) is the "additions" side of the Stage 5
# manifest; accuracy_aggregate_manifest.py joins it with the 25 columns
# inherited from Stage 4 to produce the final 44-column accuracy_manifest.tsv.
#
# Snakemake invocation:
#     input:
#         contigs_csv  = TransRate contigs.csv (Stage 4 artefact)
#         input_n_seq  = accuracy_count_test_denominator output for this fold
#         leakage_row  = blast_parse_leakage_row output for this (fold, asm)
#     output:
#         accuracy_row  = 19-col row.tsv
#         row_sha256    = sha256 of accuracy_row
#     params:
#         fold_id, assembler, strategy, held_out_label
#         ref_cov_threshold, type2_tau, type1_scope (list)
# ====================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(digest)
})

# Snakemake-aware script directory resolution. When invoked via `script:`,
# the running copy lives in .snakemake/scripts/tmp*.R; snakemake@scriptdir
# points to the ORIGINAL location (workflow/scripts/) where LOSO_metrics_core.R
# lives as a sibling module.
if (exists("snakemake")) {
  .SCRIPT_DIR <- snakemake@scriptdir
} else {
  .SCRIPT_DIR <- tryCatch(
    dirname(sys.frame(1)$ofile),
    error = function(e) {
      args <- commandArgs(trailingOnly = FALSE)
      file_arg <- grep("^--file=", args, value = TRUE)
      if (length(file_arg) > 0) dirname(sub("^--file=", "", file_arg[1])) else "."
    }
  )
}
source(file.path(.SCRIPT_DIR, "LOSO_metrics_core.R"))


# Fixed output column order. Consumer (accuracy_aggregate_manifest.py)
# depends on this ordering; do NOT reshuffle.
OUT_COLS <- c(
  "fold_id", "assembler", "strategy",
  "n_train_hits_total", "n_train_hits_high",
  "input_n_seq_denominator",
  "rawcontigs",
  "TP", "FP", "FP_partial", "FP_nohit", "TP_refs", "FN",
  "precision", "sensitivity", "F1",
  "FP_paralog", "FP_spurious",
  "precision_ood", "precision_combined", "CIF_assembly",
  "grimm_type_1_flag", "grimm_type_2_flag"
)


read_leakage_row <- function(path) {
  # Consumes the 4-col schema emitted by blast_parse_leakage_row.py.
  d <- readr::read_tsv(path, show_col_types = FALSE)
  stopifnot(
    all(c("assembly", "held_out_sf",
          "total_hits", "hits_pident90_qcov80") %in% colnames(d)),
    nrow(d) == 1L
  )
  d
}


compute_row <- function(contigs_csv,
                        input_n_seq_tsv,
                        leakage_row_tsv,
                        fold_id,
                        assembler,
                        strategy,
                        ref_cov_threshold,
                        type2_tau,
                        type1_scope) {

  input_n_seq <- readr::read_tsv(input_n_seq_tsv, show_col_types = FALSE)
  leak_row    <- read_leakage_row(leakage_row_tsv)

  df <- read_contigs(contigs_csv, sample_id = fold_id, tool = assembler)
  if (is.null(df)) {
    stop("read_contigs returned NULL for ", contigs_csv,
         " (empty or unreadable TransRate output).")
  }

  metrics <- calculate_metrics(
    df,
    reference_coverage_val = ref_cov_threshold,
    input_n_seq_tbl        = input_n_seq
  )
  stopifnot(nrow(metrics) == 1L)

  # Reshape the leakage row into the schema three_way_classify() expects.
  leak_for_join <- tibble::tibble(
    assembly              = paste0(fold_id, "_", assembler),
    hits_pident90_qcov80  = as.integer(leak_row$hits_pident90_qcov80)
  )
  # Also align the join keys - three_way_classify() parses (sample_id, tool)
  # from the assembly basename. We override sample_id in metrics so both
  # tables key on the fold_id, avoiding the legacy basename heuristic.
  metrics$sample_id <- fold_id
  metrics$tool      <- assembler

  three_way <- three_way_classify(metrics, leak_for_join)
  stopifnot(nrow(three_way) == 1L)

  cif <- compute_cif(three_way)
  stopifnot(nrow(cif$per_assembly) == 1L)
  CIF_assembly <- cif$per_assembly$CIF_assembly

  # Grimm flags per Ronda 3 decisions D+E.
  n_high        <- as.integer(leak_row$hits_pident90_qcov80)
  in_type1_scope <- strategy %in% type1_scope
  grimm_1 <- as.integer(n_high > 0 & in_type1_scope)

  p_ood      <- three_way$precision_ood
  p_combined <- three_way$precision_combined
  delta_cif  <- ifelse(is.na(p_ood) | is.na(p_combined),
                       NA_real_, p_combined - p_ood)
  grimm_2 <- as.integer(!is.na(delta_cif) & delta_cif > type2_tau)

  # Emit exactly one row, in canonical OUT_COLS order.
  out <- tibble::tibble(
    fold_id                 = fold_id,
    assembler               = assembler,
    strategy                = strategy,
    n_train_hits_total      = as.integer(leak_row$total_hits),
    n_train_hits_high       = n_high,
    input_n_seq_denominator = as.integer(input_n_seq$InputNsequences[1]),
    rawcontigs              = as.integer(three_way$rawcontigs),
    TP                      = as.integer(three_way$TP),
    FP                      = as.integer(three_way$FP),
    FP_partial              = as.integer(three_way$FP_partial),
    FP_nohit                = as.integer(three_way$FP_nohit),
    TP_refs                 = as.integer(three_way$TP_refs),
    FN                      = as.integer(three_way$FN),
    precision               = three_way$precision,
    sensitivity             = three_way$sensitivity,
    F1                      = three_way$F1,
    FP_paralog              = as.integer(three_way$FP_paralog),
    FP_spurious             = as.integer(three_way$FP_spurious),
    precision_ood           = p_ood,
    precision_combined      = p_combined,
    CIF_assembly            = CIF_assembly,
    grimm_type_1_flag       = grimm_1,
    grimm_type_2_flag       = grimm_2
  )[, OUT_COLS]

  out
}


run <- function(contigs_csv, input_n_seq_tsv, leakage_row_tsv,
                out_tsv, out_sha256,
                fold_id, assembler, strategy,
                ref_cov_threshold, type2_tau, type1_scope) {

  out <- compute_row(contigs_csv, input_n_seq_tsv, leakage_row_tsv,
                     fold_id, assembler, strategy,
                     ref_cov_threshold, type2_tau, type1_scope)

  dir.create(dirname(out_tsv), recursive = TRUE, showWarnings = FALSE)
  readr::write_tsv(out, out_tsv)

  # File-level checksum for the invariants gate.
  hash <- digest::digest(file = out_tsv, algo = "sha256")
  writeLines(sprintf("%s  %s", hash, basename(out_tsv)), out_sha256)

  message(sprintf(
    "OK  accuracy_row  %s/%s  TP=%d  P=%.3f  R=%.3f  F1=%.3f  CIF=%s  G1=%d  G2=%d",
    fold_id, assembler,
    out$TP[1], out$precision[1], out$sensitivity[1], out$F1[1],
    ifelse(is.na(out$CIF_assembly[1]), "NA",
           sprintf("%.3f", out$CIF_assembly[1])),
    out$grimm_type_1_flag[1], out$grimm_type_2_flag[1]
  ))
}


if (exists("snakemake")) {
  run(
    contigs_csv       = as.character(snakemake@input[["contigs_csv"]]),
    input_n_seq_tsv   = as.character(snakemake@input[["input_n_seq"]]),
    leakage_row_tsv   = as.character(snakemake@input[["leakage_row"]]),
    out_tsv           = as.character(snakemake@output[["accuracy_row"]]),
    out_sha256        = as.character(snakemake@output[["row_sha256"]]),
    fold_id           = as.character(snakemake@params[["fold_id"]]),
    assembler         = as.character(snakemake@params[["assembler"]]),
    strategy          = as.character(snakemake@params[["strategy"]]),
    ref_cov_threshold = as.numeric(snakemake@params[["ref_cov_threshold"]]),
    type2_tau         = as.numeric(snakemake@params[["type2_tau"]]),
    type1_scope       = as.character(snakemake@params[["type1_scope"]])
  )
} else {
  # Standalone CLI mode is intentionally minimal - Stage 5 is designed to run
  # via Snakemake, but this allows local debugging of a single (fold, asm) pair.
  suppressPackageStartupMessages(library(optparse))
  opt <- optparse::parse_args(optparse::OptionParser(option_list = list(
    optparse::make_option("--contigs_csv",      type = "character"),
    optparse::make_option("--input_n_seq",      type = "character"),
    optparse::make_option("--leakage_row",      type = "character"),
    optparse::make_option("--out",              type = "character"),
    optparse::make_option("--sha256",           type = "character"),
    optparse::make_option("--fold_id",          type = "character"),
    optparse::make_option("--assembler",        type = "character"),
    optparse::make_option("--strategy",         type = "character"),
    optparse::make_option("--ref_cov_threshold", type = "numeric",  default = 0.90),
    optparse::make_option("--type2_tau",        type = "numeric",  default = 0.10),
    optparse::make_option("--type1_scope",      type = "character",
                          default = "s1_loso,s3_nri")
  )))
  scope <- strsplit(opt$type1_scope, ",", fixed = TRUE)[[1]]
  run(opt$contigs_csv, opt$input_n_seq, opt$leakage_row,
      opt$out, opt$sha256,
      opt$fold_id, opt$assembler, opt$strategy,
      opt$ref_cov_threshold, opt$type2_tau, scope)
}
