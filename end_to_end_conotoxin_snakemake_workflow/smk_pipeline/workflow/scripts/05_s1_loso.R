# =============================================================================
# 05_s1_loso.R
# Stage 2 - Strategy S1: Leave-One-Superfamily-Out (LOSO).
#
# Replaces random k-fold with group_vfold_cv where each fold's assessment()
# contains exactly one geneSuperfamily. SFs with n < min_sf_size are pooled
# into training of every fold and never held out.
#
# Re-implements LOSO_conoServerDB.R against the new Stage 1 contract:
#   - reads curated_metadata.tsv (sidecar from emit_paired_fasta)
#   - reads curated_nuc/prot.fasta (MMseqs2-safe headers, no '|')
#   - applies superfamily_aliases.tsv for canonical labels (no hardcoded grep)
#   - emits the unified sampling_manifest.tsv schema
#   - drops the legacy '<hits>|<superfamily>' header concat (regression fix)
# =============================================================================

suppressPackageStartupMessages({
  library(Biostrings)
  library(readr)
  library(dplyr)
  library(tibble)
  library(stringr)
  library(rsample)
})

options(stringsAsFactors = FALSE, readr.show_col_types = FALSE)
source(file.path(snakemake@scriptdir, "_sampling_manifest_schema.R"))

nuc_path       <- snakemake@input[["nuc_fa"]]
prot_path      <- snakemake@input[["prot_fa"]]
meta_path      <- snakemake@input[["meta"]]
aliases_path   <- snakemake@input[["aliases"]]

manifest_out   <- snakemake@output[["manifest"]]
diag_out       <- snakemake@output[["diagnostics"]]
sf_dist_out    <- snakemake@output[["sf_dist"]]
invariants_out <- snakemake@output[["invariants"]]
out_dir        <- snakemake@params[["out_dir"]]

min_sf_size    <- as.integer(snakemake@params[["min_sf_size"]])
min_train_size <- as.integer(snakemake@params[["min_train_size"]])
seed_param     <- as.integer(snakemake@params[["seed"]])
log_path       <- snakemake@log[[1]]

dir.create(dirname(log_path), recursive = TRUE, showWarnings = FALSE)
splits_dir <- file.path(out_dir, "splits")
dir.create(splits_dir, recursive = TRUE, showWarnings = FALSE)

log_con <- file(log_path, open = "wt")
sink(log_con, type = "message")
on.exit({ sink(type = "message"); close(log_con) }, add = TRUE)

set.seed(seed_param)

# ---- Load curated artefacts ------------------------------------------------
nuc_set  <- readDNAStringSet(nuc_path)
prot_set <- readAAStringSet(prot_path)
stopifnot(identical(names(nuc_set), names(prot_set)))

meta <- read_tsv(meta_path) %>%
  filter(hits %in% names(nuc_set))

# ---- Apply superfamily aliases (no more hardcoded grep on 'Divergent') -----
# FIX-B / FIX-C: handle NA / empty strings BEFORE the regex loop so that
# str_detect(NA, ...) never triggers a missing-value-in-if error. Removed the
# %||% operator (it only checked is.null, not is.na) since the explicit guard
# below is clearer and safer.
aliases <- read_tsv(aliases_path)
apply_aliases <- function(sf, aliases) {
  if (is.na(sf) || !nzchar(str_trim(as.character(sf)))) {
    return("UNCLASSIFIED")
  }
  sf <- str_trim(as.character(sf))
  for (i in seq_len(nrow(aliases))) {
    pat <- aliases$alias_regex[i]
    if (!nzchar(pat)) next
    if (isTRUE(str_detect(sf, regex(pat)))) {
      return(aliases$canonical_label[i])
    }
  }
  sf
}
meta$geneSuperfamily <- vapply(meta$geneSuperfamily, apply_aliases,
                                character(1), aliases = aliases)

# ---- Superfamily distribution + fold eligibility ---------------------------
sf_counts <- meta %>%
  count(geneSuperfamily, sort = TRUE, name = "n_sequences") %>%
  mutate(
    pct           = n_sequences / sum(n_sequences) * 100,
    fold_eligible = n_sequences >= min_sf_size
  )
write_tsv(sf_counts, sf_dist_out)

eligible_sfs <- sf_counts %>% filter(fold_eligible) %>% pull(geneSuperfamily)
message(sprintf("Eligible SFs (n>=%d): %d of %d",
                min_sf_size, length(eligible_sfs), nrow(sf_counts)))

if (length(eligible_sfs) < 2)
  stop("LOSO needs >= 2 eligible superfamilies. Lower min_sf_size or check input.")

meta_eligible <- meta %>% filter(geneSuperfamily %in% eligible_sfs)
meta_pooled   <- meta %>% filter(!geneSuperfamily %in% eligible_sfs)
message(sprintf("Eligible sequences: %d, pooled-into-training sequences: %d",
                nrow(meta_eligible), nrow(meta_pooled)))

# ---- Build LOSO folds ------------------------------------------------------
folds <- group_vfold_cv(meta_eligible,
                        group = geneSuperfamily,
                        v     = length(eligible_sfs))

manifest <- new_manifest()
diag_rows <- list()
for (i in seq_along(folds$splits)) {
  s <- folds$splits[[i]]
  test_meta  <- assessment(s)
  train_meta <- bind_rows(analysis(s), meta_pooled)
  held_sf    <- unique(test_meta$geneSuperfamily)
  stopifnot(length(held_sf) == 1)

  if (nrow(train_meta) < min_train_size) {
    warning(sprintf("Fold %d (SF=%s) skipped: training size %d < min %d",
                    i, held_sf, nrow(train_meta), min_train_size))
    next
  }

  sf_safe   <- gsub("[^A-Za-z0-9]", "_", held_sf)
  fold_id   <- sprintf("Fold%02d_%s", i, sf_safe)

  train_nuc  <- file.path(splits_dir, fold_id, "train_nuc.fasta")
  train_prot <- file.path(splits_dir, fold_id, "train_prot.fasta")
  test_nuc   <- file.path(splits_dir, fold_id, "test_nuc.fasta")
  test_prot  <- file.path(splits_dir, fold_id, "test_prot.fasta")

  write_paired_fastas(nuc_set, prot_set,
                      train_nuc, train_prot, test_nuc, test_prot,
                      train_meta$hits, test_meta$hits)

  manifest <- bind_rows(manifest, tibble(
    strategy        = "s1_loso",
    fold_id         = fold_id,
    fold_index      = i,
    held_out_label  = held_sf,
    seed            = seed_param,
    n_train         = nrow(train_meta),
    n_test          = nrow(test_meta),
    train_nuc       = train_nuc,
    train_prot      = train_prot,
    test_nuc        = test_nuc,
    test_prot       = test_prot,
    is_baseline     = FALSE,
    notes           = "LOSO; held-out SF excluded entirely from training"
  ))
  diag_rows[[length(diag_rows) + 1L]] <- tibble(
    fold_id = fold_id, held_out_superfamily = held_sf,
    n_test = nrow(test_meta), n_train = nrow(train_meta),
    log10_n_test = log10(nrow(test_meta)),
    p_test = nrow(test_meta) / (nrow(test_meta) + nrow(train_meta))
  )
  message(sprintf("[S1] fold=%s n_test=%d n_train=%d", fold_id,
                  nrow(test_meta), nrow(train_meta)))
}

assert_manifest_schema(manifest)
write_tsv(manifest, manifest_out, na = "")
write_tsv(bind_rows(diag_rows), diag_out, na = "")

write_split_invariants(invariants_out, list(
  sprintf("strategy=s1_loso"),
  sprintf("n_folds=%d", nrow(manifest)),
  sprintf("seed=%d", seed_param),
  sprintf("min_sf_size=%d", min_sf_size),
  sprintf("min_train_size=%d", min_train_size),
  sprintf("one_sf_per_test=TRUE"),
  sprintf("aliases_applied=%d", nrow(aliases))
))

message("[S1] Done. ", nrow(manifest), " folds written.")
