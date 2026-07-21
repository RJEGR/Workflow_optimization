# ====================================================================
# LOSO_io.R  -  Stage 5 fork (workflow/scripts/)
#
# Fork of context/legacy_stage5/LOSO_io.R.
#
# CHANGES vs. legacy (documented for auditability):
#   1. count_test_fasta(loso_dir)  ->  count_test_fasta(test_fasta, min_len)
#      * min_len is now a REQUIRED parameter, not a hardcoded 200.
#        The legacy hardcoded value silently undercounts the sensitivity
#        denominator (see memory: min_length_100 - canonical value is
#        100 bp everywhere, driven by config["filters"]["min_nucleotide_length"]).
#      * Signature now takes a SINGLE test_*.fasta path plus min_len,
#        instead of scanning a whole loso_dir. Stage 5 iterates by
#        (fold, assembler) so per-fold denominators are computed once
#        per fold_id, cached and joined at the accuracy-row step.
#   2. Legacy helpers used only by the monolithic LOSO_aggregate_v2.R
#      (discover_contig_files, load_manifest, load_metadata,
#       load_leakage, join_loso_context) are OMITTED here on purpose:
#      Snakemake rules already do path discovery and Stage 4 already
#      emits assembly_manifest.tsv - the aggregator responsibilities
#      move into workflow/scripts/28_aggregate_accuracy_manifest.py.
#
# Public API of this fork:
#   count_test_fasta(test_fasta, min_len)
#
# The original file is preserved intact under context/legacy_stage5/.
# ====================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(Biostrings)
})


# -----------------------------------------------------------------
# count_test_fasta(test_fasta, min_len)
#
# For a single test_*.fasta produced by Stage 2, count the number of
# nucleotide sequences whose width is >= min_len bp. Used as
# InputNsequences (the sensitivity denominator) in calculate_metrics().
#
# Arguments:
#   test_fasta  character(1) - absolute path to splits/{fold_id}/test_nuc.fasta
#   min_len     integer(1)   - minimum nucleotide length. MUST be passed
#                              explicitly; there is no default. Callers
#                              MUST source the value from
#                              config["filters"]["min_nucleotide_length"]
#                              (canonical: 100).
#
# Returns:
#   tibble with columns
#     sample_id        (basename of the fasta with .fasta stripped)
#     InputNsequences  (integer count of seqs with width >= min_len)
# -----------------------------------------------------------------
count_test_fasta <- function(test_fasta, min_len) {

  stopifnot(
    is.character(test_fasta), length(test_fasta) == 1L, file.exists(test_fasta),
    is.numeric(min_len),      length(min_len)    == 1L, min_len >= 1
  )

  min_len <- as.integer(min_len)

  dna <- Biostrings::readDNAStringSet(test_fasta)
  n   <- sum(Biostrings::width(dna) >= min_len)

  tibble::tibble(
    sample_id       = sub("\\.fasta$", "", basename(test_fasta)),
    InputNsequences = n
  )
}
