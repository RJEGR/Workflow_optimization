# =============================================================================
# 04_s0_vfold.R
# Stage 2 - Strategy S0: random v-fold cross-validation.
#
# This is the LEAK-POSITIVE BASELINE control. Each fold's test set is a random
# subset of curated sequences; superfamily structure is ignored, so Grimm
# Type-1 + Type-2 are both present by design. The contrast S0 vs S1 vs S3
# quantifies how much the original benchmark's accuracy was inflated by
# circularity.
#
# Marks every fold with is_baseline=TRUE so downstream stages can decide
# whether to include it in headline figures or restrict it to ablation panels.
# =============================================================================

suppressPackageStartupMessages({
  library(Biostrings)
  library(readr)
  library(dplyr)
  library(tibble)
  library(rsample)
})

options(stringsAsFactors = FALSE, readr.show_col_types = FALSE)

source(file.path(snakemake@scriptdir, "_sampling_manifest_schema.R"))

nuc_path    <- snakemake@input[["nuc_fa"]]
prot_path   <- snakemake@input[["prot_fa"]]
meta_path   <- snakemake@input[["meta"]]
out_dir     <- snakemake@params[["out_dir"]]
manifest_out   <- snakemake@output[["manifest"]]
invariants_out <- snakemake@output[["invariants"]]
log_path    <- snakemake@log[[1]]

v_param     <- as.integer(snakemake@params[["v"]])
seed_param  <- as.integer(snakemake@params[["seed"]])

dir.create(dirname(log_path),    recursive = TRUE, showWarnings = FALSE)
dir.create(out_dir,              recursive = TRUE, showWarnings = FALSE)
splits_dir <- file.path(out_dir, "splits")
dir.create(splits_dir, recursive = TRUE, showWarnings = FALSE)

log_con <- file(log_path, open = "wt")
sink(log_con, type = "message")
on.exit({ sink(type = "message"); close(log_con) }, add = TRUE)

set.seed(seed_param)

nuc_set  <- readDNAStringSet(nuc_path)
prot_set <- readAAStringSet(prot_path)
stopifnot(length(nuc_set) == length(prot_set),
          identical(names(nuc_set), names(prot_set)))

ids <- names(nuc_set)

# FIX-E: fail loud when v > N. A v-fold split with fewer sequences than folds
# is undefined and produces empty test sets that crash Stage 3 silently. Better
# to error here with a precise message than to ship empty FASTAs downstream.
if (v_param > length(ids)) {
  stop(sprintf(
    "[S0] v=%d but only %d curated sequences are available; refusing to emit empty folds. ",
    v_param, length(ids)
  ),
  "Lower sampling.s0_vfold.v in config.yaml or use a larger curated dataset.")
}

df  <- tibble(hits = ids, fold_index = sample(rep_len(seq_len(v_param), length(ids))))

manifest <- new_manifest()
for (i in seq_len(v_param)) {
  fold_id   <- sprintf("Fold%02d", i)
  test_ids  <- df$hits[df$fold_index == i]
  train_ids <- df$hits[df$fold_index != i]

  train_nuc  <- file.path(splits_dir, fold_id, "train_nuc.fasta")
  train_prot <- file.path(splits_dir, fold_id, "train_prot.fasta")
  test_nuc   <- file.path(splits_dir, fold_id, "test_nuc.fasta")
  test_prot  <- file.path(splits_dir, fold_id, "test_prot.fasta")

  write_paired_fastas(nuc_set, prot_set,
                      train_nuc, train_prot, test_nuc, test_prot,
                      train_ids, test_ids)

  manifest <- bind_rows(manifest, tibble(
    strategy        = "s0_vfold_random",
    fold_id         = fold_id,
    fold_index      = i,
    held_out_label  = sprintf("random_fold_%02d", i),
    seed            = seed_param,
    n_train         = length(train_ids),
    n_test          = length(test_ids),
    train_nuc       = train_nuc,
    train_prot      = train_prot,
    test_nuc        = test_nuc,
    test_prot       = test_prot,
    is_baseline     = TRUE,
    notes           = "leak-positive baseline (Grimm Type-1 + Type-2)"
  ))

  message(sprintf("[S0] fold=%s n_train=%d n_test=%d", fold_id,
                  length(train_ids), length(test_ids)))
}

assert_manifest_schema(manifest)
write_tsv(manifest, manifest_out, na = "")

# FIX-A: per-fold disjointness is guaranteed BY CONSTRUCTION here (each id
# carries exactly one fold_index, so train (!= i) and test (== i) cannot
# share members). The previous version "verified" this by reading the
# FASTAs back with read_tsv which is wrong (FASTA is not TSV). Cross-file
# verification is done end-to-end by 09_check_sampling_invariants.R.
all_ids_assigned <- length(unique(df$hits)) == length(ids)
write_split_invariants(invariants_out, list(
  sprintf("strategy=s0_vfold_random"),
  sprintf("n_folds=%d", v_param),
  sprintf("n_total=%d", length(ids)),
  sprintf("is_baseline=TRUE"),
  sprintf("seed=%d", seed_param),
  sprintf("disjoint_by_construction=TRUE"),
  sprintf("all_ids_assigned=%s", ifelse(all_ids_assigned, "TRUE", "FALSE"))
))

message("[S0] Done. ", v_param, " folds written to ", splits_dir)
