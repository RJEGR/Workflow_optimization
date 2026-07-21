# ====================================================================
# accuracy_count_test_denominator.R
#
# Stage 5 - one invocation per fold_id. Reads splits/{fold_id}/test_nuc.fasta,
# counts sequences with width >= min_len (canonical 100 bp, sourced from
# config["filters"]["min_nucleotide_length"]), and emits a one-row TSV to
# be consumed by accuracy_row.R.
#
# Emission schema (fixed, keyed by fold_id so downstream joins are unambiguous):
#     sample_id   InputNsequences   min_len_bp
#
# The `sample_id` is FORCED to equal fold_id (not the fasta basename) so the
# join in accuracy_row.R keys on fold identity, not on filename convention.
#
# Snakemake invocation:
#     snakemake.input.test_fasta
#     snakemake.output.input_n_seq
#     snakemake.params.fold_id
#     snakemake.params.min_len
#
# CLI fallback:
#     Rscript accuracy_count_test_denominator.R \
#             --test_fasta <path> --out <path> --fold_id <id> --min_len 100
# ====================================================================

suppressPackageStartupMessages({
  library(readr)
  library(optparse)
})

# Load the LOSO_io fork (count_test_fasta with parameterised min_len).
# Snakemake copies scripts to .snakemake/scripts/<tmp>.R at run time, so a
# naive sys.frame(1)$ofile-based path resolves to the temp dir and misses the
# sibling module. `snakemake@scriptdir` is the officially supported way to
# resolve the ORIGINAL script directory (workflow/scripts/) from inside a
# Snakemake-invoked R script.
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
source(file.path(.SCRIPT_DIR, "LOSO_io.R"))


run <- function(test_fasta, out_tsv, fold_id, min_len) {

  stopifnot(
    is.character(test_fasta), length(test_fasta) == 1L, file.exists(test_fasta),
    is.character(out_tsv),    length(out_tsv)    == 1L,
    is.character(fold_id),    length(fold_id)    == 1L, nzchar(fold_id),
    is.numeric(min_len),      length(min_len)    == 1L, min_len >= 1
  )

  tbl <- count_test_fasta(test_fasta, min_len)
  # Override the derived sample_id with the canonical fold_id key so the join
  # in accuracy_row.R is unambiguous even when multiple folds share a filename
  # convention (e.g. "test_nuc.fasta" repeated per fold).
  tbl$sample_id  <- fold_id
  tbl$min_len_bp <- as.integer(min_len)
  tbl <- tbl[, c("sample_id", "InputNsequences", "min_len_bp")]

  dir.create(dirname(out_tsv), recursive = TRUE, showWarnings = FALSE)
  readr::write_tsv(tbl, out_tsv)
  message(sprintf("OK  count_test_denominator  fold=%s  n=%d  min_len=%d",
                  fold_id, tbl$InputNsequences[1], as.integer(min_len)))
}


if (exists("snakemake")) {
  run(
    test_fasta = as.character(snakemake@input[["test_fasta"]]),
    out_tsv    = as.character(snakemake@output[["input_n_seq"]]),
    fold_id    = as.character(snakemake@params[["fold_id"]]),
    min_len    = as.numeric(snakemake@params[["min_len"]])
  )
} else {
  opt <- optparse::parse_args(optparse::OptionParser(option_list = list(
    optparse::make_option("--test_fasta", type = "character"),
    optparse::make_option("--out",        type = "character"),
    optparse::make_option("--fold_id",    type = "character"),
    optparse::make_option("--min_len",    type = "integer", default = 100L)
  )))
  run(opt$test_fasta, opt$out, opt$fold_id, opt$min_len)
}
