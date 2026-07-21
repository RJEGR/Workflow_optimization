# =============================================================================
# 08_s3_aggregate_manifest.R
# Stage 2 - Strategy S3: pool per-threshold outputs into the unified S3
# sampling_manifest.tsv + nearest_reference_identity.tsv.
#
# KEY DESIGN: the threshold is a SPLITTING covariate, NOT an analysis axis.
# Downstream analysis (Stage 5/6) must pool across thresholds; reporting a
# logistic fit *within* a threshold reproduces the bug noted in
# STRATEGY_1_AND_3_CONTEXT section 5.1. We enforce this by writing ONE row
# per threshold in the manifest (each threshold = one "fold") but pooling
# all per-test-sequence NRI rows into a single table that downstream uses
# unstratified.
# =============================================================================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tibble)
  library(stringr)
})

options(stringsAsFactors = FALSE, readr.show_col_types = FALSE)
source(file.path(snakemake@scriptdir, "_sampling_manifest_schema.R"))

nri_nuc_paths  <- snakemake@input[["nri_nuc"]]
nri_prot_paths <- snakemake@input[["nri_prot"]]
cluster_paths  <- snakemake@input[["cluster_splits"]]

manifest_out   <- snakemake@output[["manifest"]]
nri_pooled_out <- snakemake@output[["nri_pooled"]]
invariants_out <- snakemake@output[["invariants"]]

thresholds   <- snakemake@params[["thresholds"]]
primary_axis <- snakemake@params[["primary_axis"]]
seed_param   <- as.integer(snakemake@params[["seed"]])
version      <- snakemake@params[["version"]]
log_path     <- snakemake@log[[1]]

dir.create(dirname(log_path), recursive = TRUE, showWarnings = FALSE)
log_con <- file(log_path, open = "wt")
sink(log_con, type = "message")
on.exit({ sink(type = "message"); close(log_con) }, add = TRUE)

stopifnot(length(nri_nuc_paths) == length(thresholds),
          length(nri_prot_paths) == length(thresholds))

# ---- Build the per-threshold "fold" manifest -------------------------------
manifest <- new_manifest()
for (i in seq_along(thresholds)) {
  thr <- thresholds[i]
  # File paths the simulation stage will consume
  base <- sprintf(
    "results/02_sampling/%s/s3_nri/splits/thr_%s",
    version, thr
  )
  # BUG-I fix (2026-06-30). The legacy comparison `test_id != "NA"` returned
  # NA (not TRUE/FALSE) because readr::read_tsv() converts the literal
  # cluster_split TSV string "NA" into R's NA_character_ by default — so the
  # comparison NA != "NA" propagates NA, sum(NA) = NA, and n_test/n_train
  # end up empty in the manifest. The correct test is is.na() on the parsed
  # column. Verified empirically: at threshold 1.00, n_test must equal the
  # number of multi-member clusters (27 in the 20062025 snapshot), and
  # n_train + n_test must equal the total of cluster_size.
  cluster_split <- read_tsv(cluster_paths[i])
  n_test  <- sum(!is.na(cluster_split$test_id))
  n_train <- sum(cluster_split$cluster_size) - n_test

  manifest <- bind_rows(manifest, tibble(
    strategy        = "s3_nri_stratified",
    fold_id         = sprintf("thr_%s", thr),
    fold_index      = i,
    held_out_label  = sprintf("threshold=%s", thr),
    seed            = seed_param,
    n_train         = as.integer(n_train),
    n_test          = as.integer(n_test),
    train_nuc       = file.path(base, "train_nuc.fasta"),
    train_prot      = file.path(base, "train_prot.fasta"),
    test_nuc        = file.path(base, "test_nuc.fasta"),
    test_prot       = file.path(base, "test_prot.fasta"),
    is_baseline     = FALSE,
    notes           = sprintf("primary_axis=%s; threshold is splitting-only, never analysis", primary_axis)
  ))
}
assert_manifest_schema(manifest)
write_tsv(manifest, manifest_out, na = "")

# ---- Pool per-test-sequence NRI across thresholds (NUC + PROT) -------------
nri_nuc <- bind_rows(lapply(nri_nuc_paths, function(p)
  read_tsv(p) %>% mutate(axis = "nucleotide")
))
nri_prot <- bind_rows(lapply(nri_prot_paths, function(p)
  read_tsv(p) %>% mutate(axis = "protein")
))
nri_pooled <- bind_rows(nri_nuc, nri_prot)
write_tsv(nri_pooled, nri_pooled_out, na = "")

write_split_invariants(invariants_out, list(
  sprintf("strategy=s3_nri_stratified"),
  sprintf("n_thresholds=%d", length(thresholds)),
  sprintf("primary_axis=%s", primary_axis),
  sprintf("seed=%d", seed_param),
  sprintf("threshold_used_post_nri=FALSE  # per STRATEGY_1_AND_3_CONTEXT 5.1"),
  sprintf("nri_axes_present=nucleotide,protein")
))

message("[S3] manifest with ", nrow(manifest),
        " thresholds + pooled NRI (", nrow(nri_pooled), " rows) written.")
