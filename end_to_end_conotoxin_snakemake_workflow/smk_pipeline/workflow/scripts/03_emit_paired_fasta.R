# =============================================================================
# 03_emit_paired_fasta.R
# Stage 1.4 - emit nucleotide+protein FASTAs with synchronised headers.
#
# Contract delivered to Stage 2 (Sampling):
#   * length(nuc_fa) == length(prot_fa)
#   * identical(names(nuc_fa), names(prot_fa))
#   * headers match ^[A-Za-z0-9._-]+$  (MMseqs2-safe, no whitespace)
#   * no '|' concatenation in headers (paired joint dedup)
#   * metadata.tsv has one row per 'hits' header
#
# Invariants are verified at the end and written to header_invariants.txt.
# Build fails (stopifnot) if any invariant breaks.
# =============================================================================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(stringr)
  library(Biostrings)
})

options(stringsAsFactors = FALSE, readr.show_col_types = FALSE)

filtered_path   <- snakemake@input[["filtered_tsv"]]
nuc_fa_path     <- snakemake@output[["nuc_fa"]]
prot_fa_path    <- snakemake@output[["prot_fa"]]
meta_path       <- snakemake@output[["meta_tsv"]]
invariants_path <- snakemake@output[["invariants"]]
log_path        <- snakemake@log[[1]]

dir.create(dirname(nuc_fa_path), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(log_path),    recursive = TRUE, showWarnings = FALSE)

log_con <- file(log_path, open = "wt")
sink(log_con, type = "message")
on.exit({ sink(type = "message"); close(log_con) }, add = TRUE)

df <- read_tsv(filtered_path) %>%
  mutate(
    entry_id        = str_trim(as.character(entry_id)),
    sequence        = str_to_upper(str_trim(as.character(sequence))),
    proteinSequence = str_to_upper(str_trim(as.character(proteinSequence)))
  ) %>%
  filter(!is.na(entry_id), entry_id != "",
         !is.na(sequence), sequence != "",
         !is.na(proteinSequence), proteinSequence != "")

# MMseqs2-safe sanitisation of the header
df <- df %>%
  mutate(hits = str_replace_all(entry_id, "[^A-Za-z0-9._-]", "_"))

# Disambiguate collisions introduced by sanitisation
dup <- df %>% count(hits) %>% filter(n > 1)
if (nrow(dup) > 0) {
  message("Note: ", nrow(dup), " id collision(s) after sanitisation; suffixing.")
  df <- df %>%
    group_by(hits) %>%
    mutate(hits = if (n() > 1) paste0(hits, "_", row_number()) else hits) %>%
    ungroup()
}

# PAIRED dedup at the (nucleotide, protein) precursor level.
# One representative 'hits' per unique (sequence, proteinSequence) pair.
df_dedup <- df %>%
  arrange(hits) %>%
  group_by(sequence, proteinSequence) %>%
  summarise(
    hits            = dplyr::first(hits),
    n_collapsed     = n(),
    merged_ids      = paste(sort(unique(hits)), collapse = ";"),
    geneSuperfamily = if ("geneSuperfamily" %in% names(df)) dplyr::first(geneSuperfamily) else NA_character_,
    organismLatin   = if ("organismLatin"   %in% names(df)) dplyr::first(organismLatin)   else NA_character_,
    organismDiet    = if ("organismDiet"    %in% names(df)) dplyr::first(organismDiet)    else NA_character_,
    organismRegion  = if ("organismRegion"  %in% names(df)) dplyr::first(organismRegion)  else NA_character_,
    .groups = "drop"
  ) %>%
  arrange(hits)

message(sprintf("Unique (nuc, prot) precursors: %d (collapsed %d duplicate record(s))",
                nrow(df_dedup), nrow(df) - nrow(df_dedup)))

# Build StringSets with identical headers
nuc_set  <- DNAStringSet(df_dedup$sequence)
prot_set <- AAStringSet(df_dedup$proteinSequence)
names(nuc_set)  <- df_dedup$hits
names(prot_set) <- df_dedup$hits

# Hard invariants (build fails if any breaks)
stopifnot(length(nuc_set) == length(prot_set))
stopifnot(identical(names(nuc_set), names(prot_set)))
stopifnot(all(str_detect(names(nuc_set), "^[A-Za-z0-9._-]+$")))
stopifnot(!any(str_detect(names(nuc_set), "\\|")))

# Write outputs
writeXStringSet(nuc_set,  nuc_fa_path)
writeXStringSet(prot_set, prot_fa_path)

df_dedup %>%
  select(hits, geneSuperfamily, organismLatin, organismDiet, organismRegion,
         n_collapsed, merged_ids) %>%
  write_tsv(meta_path, na = "")

# Persist the invariants as a text artefact (for CI assertions)
writeLines(c(
  sprintf("n_records_nuc=%d",  length(nuc_set)),
  sprintf("n_records_prot=%d", length(prot_set)),
  sprintf("ids_identical=%s",  identical(names(nuc_set), names(prot_set))),
  sprintf("mmseqs_safe=%s",    all(str_detect(names(nuc_set), "^[A-Za-z0-9._-]+$"))),
  sprintf("no_pipe_concat=%s", !any(str_detect(names(nuc_set), "\\|")))
), invariants_path)

message("Wrote nuc=", nuc_fa_path,
        " prot=", prot_fa_path,
        " meta=", meta_path,
        " invariants=", invariants_path)
