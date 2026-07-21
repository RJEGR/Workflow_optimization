# =============================================================================
# _sampling_manifest_schema.R
#
# Single source of truth for the Stage 2 sampling_manifest.tsv schema.
# Sourced by 04_, 05_, 08_, 09_ so changes ripple through every strategy.
# =============================================================================

SAMPLING_MANIFEST_COLS <- c(
  "strategy",        # "s0_vfold_random" | "s1_loso" | "s3_nri_stratified"
  "fold_id",         # human-readable fold name, unique within strategy
  "fold_index",      # 1-based integer
  "held_out_label",  # SF name (S1), threshold (S3), or fold number (S0)
  "seed",            # effective seed used to draw this fold
  "n_train",
  "n_test",
  "train_nuc",       # relative path
  "train_prot",
  "test_nuc",
  "test_prot",
  "is_baseline",     # logical; TRUE only for S0
  "notes"
)

new_manifest <- function() {
  tibble::tibble(
    strategy        = character(),
    fold_id         = character(),
    fold_index      = integer(),
    held_out_label  = character(),
    seed            = integer(),
    n_train         = integer(),
    n_test          = integer(),
    train_nuc       = character(),
    train_prot      = character(),
    test_nuc        = character(),
    test_prot       = character(),
    is_baseline     = logical(),
    notes           = character()
  )
}

assert_manifest_schema <- function(df) {
  missing <- setdiff(SAMPLING_MANIFEST_COLS, colnames(df))
  if (length(missing) > 0)
    stop("sampling_manifest is missing columns: ",
         paste(missing, collapse = ", "))
  invisible(TRUE)
}

# ---- Helper: write paired (nuc, prot) FASTAs for one fold ------------------
# Headers come straight from Stage 1 (MMseqs2-safe, no '|' concat).
# The caller must pass ALREADY-SUBSET StringSets, in the same order.
write_paired_fastas <- function(nuc_set, prot_set,
                                 train_nuc_path, train_prot_path,
                                 test_nuc_path,  test_prot_path,
                                 train_ids,      test_ids) {
  suppressPackageStartupMessages(library(Biostrings))
  stopifnot(identical(names(nuc_set), names(prot_set)))
  stopifnot(length(intersect(train_ids, test_ids)) == 0)

  train_ix <- match(train_ids, names(nuc_set))
  test_ix  <- match(test_ids,  names(nuc_set))
  stopifnot(!any(is.na(train_ix)), !any(is.na(test_ix)))

  dir.create(dirname(train_nuc_path), recursive = TRUE, showWarnings = FALSE)
  writeXStringSet(nuc_set[train_ix],  train_nuc_path)
  writeXStringSet(prot_set[train_ix], train_prot_path)
  writeXStringSet(nuc_set[test_ix],   test_nuc_path)
  writeXStringSet(prot_set[test_ix],  test_prot_path)
  invisible(TRUE)
}

# ---- Helper: invariants block (txt format consumed by CI grep) -------------
write_split_invariants <- function(path, lines) {
  writeLines(unlist(lines), path)
}
