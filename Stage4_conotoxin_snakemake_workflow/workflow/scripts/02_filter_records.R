# =============================================================================
# 02_filter_records.R
# Stage 1.3 - apply the four confirmed filters (config-driven).
#
# Filters (all configured via config/config.yaml -> filters:):
#   1. min_nucleotide_length     : nchar(sequence) >= N
#   2. require_methionine_start  : proteinSequence starts with 'M'
#   3. drop_patent_records       : name_feature != 'patent'
#   4. forbid_ambiguous_bases    : sequence contains no 'N'
#
# Emits:
#   filtered_tsv   - records that passed every filter
#   filter_report  - one row per filter with kept/dropped counts (audit trail)
# =============================================================================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(stringr)
})

options(stringsAsFactors = FALSE, readr.show_col_types = FALSE)

raw_path        <- snakemake@input[["raw_tsv"]]
filtered_path   <- snakemake@output[["filtered_tsv"]]
report_path     <- snakemake@output[["filter_report"]]
log_path        <- snakemake@log[[1]]

p_min_len       <- as.integer(snakemake@params[["min_nuc_len"]])
p_require_M     <- as.logical(snakemake@params[["require_M_start"]])
p_drop_patent   <- as.logical(snakemake@params[["drop_patent"]])
p_forbid_amb    <- as.logical(snakemake@params[["forbid_ambiguous"]])

dir.create(dirname(filtered_path), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(log_path),      recursive = TRUE, showWarnings = FALSE)

log_con <- file(log_path, open = "wt")
sink(log_con, type = "message")
on.exit({ sink(type = "message"); close(log_con) }, add = TRUE)

raw <- read_tsv(raw_path)
n0  <- nrow(raw)
message("Loaded ", n0, " raw records")

# Audit-trail helper
report <- tibble(filter = character(),
                 enabled = logical(),
                 kept = integer(),
                 dropped = integer())

apply_filter <- function(df, name, enabled, predicate) {
  if (!enabled) {
    report <<- bind_rows(report,
      tibble(filter = name, enabled = FALSE,
             kept = nrow(df), dropped = 0L))
    return(df)
  }
  keep <- predicate(df)
  keep[is.na(keep)] <- FALSE
  out  <- df[keep, , drop = FALSE]
  report <<- bind_rows(report,
    tibble(filter = name, enabled = TRUE,
           kept = nrow(out), dropped = nrow(df) - nrow(out)))
  message(sprintf("[%s] kept=%d dropped=%d",
                  name, nrow(out), nrow(df) - nrow(out)))
  out
}

df <- raw

# NOTE on 'patent' detection. The ConoServer XML carries a
# feature="patent" attribute on EVERY <name> element (verified on the
# 2025-06-20 snapshot: 3073/3073 entries). That attribute is therefore not a
# usable discriminator. The legacy R pipeline filtered by the WORD 'patent'
# appearing in the name text itself (~12.6% of entries on the same snapshot).
# We preserve that behaviour and document the rationale in CONTRIBUTING.md.
df <- apply_filter(df, "drop_patent_records", p_drop_patent,
                   function(x) !is.na(x$name) &
                               !str_detect(x$name, regex("patent", ignore_case = TRUE)))

df <- apply_filter(df, "require_methionine_start", p_require_M,
                   function(x) !is.na(x$proteinSequence) &
                               str_starts(x$proteinSequence, "M"))

df <- apply_filter(df, "forbid_ambiguous_bases", p_forbid_amb,
                   function(x) !is.na(x$sequence) &
                               !str_detect(x$sequence, "N"))

df <- apply_filter(df, sprintf("min_nucleotide_length>=%d", p_min_len), TRUE,
                   function(x) !is.na(x$sequence) &
                               nchar(x$sequence) >= p_min_len)

message(sprintf("Final retained: %d / %d (%.1f%%)",
                nrow(df), n0, 100 * nrow(df) / max(n0, 1L)))

write_tsv(df,     filtered_path, na = "")
write_tsv(report, report_path,   na = "")
