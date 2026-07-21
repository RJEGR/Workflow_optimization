# ====================================================================
# stats_bootstrap_ci.R
#
# Stage 6 - headline Table 1 (CIF per assembler with bootstrap CI).
#
# Design:
#   * Pool all 120 accuracy_manifest rows per assembler (no strategy
#     stratification here -- the stats_wilcoxon_kruskal.R script handles
#     the per-strategy comparison separately).
#   * Bootstrap: R=10000 percentile CI at 95% via boot::boot(); seed
#     pinned from config.analysis.stats.bootstrap.seed for byte-
#     deterministic output.
#   * NA-aware: some CIF cells are NA (when precision_ood == 0). The
#     bootstrap statistic is `mean(x, na.rm = TRUE)` so degenerate folds
#     do not corrupt the CI.
#
# Emission schema (5 columns per metric-with-CI plus n_folds):
#   assembler
#   n_folds
#   mean_F1  F1_ci_lo  F1_ci_hi  median_F1
#   mean_CIF CIF_ci_lo CIF_ci_hi median_CIF
#   n_CIF_finite    (audit: how many rows had a defined CIF)
#
# Snakemake invocation:
#   input.accuracy_manifest
#   output.table1
#   output.sha256
#   params.R, ci_conf, seed
# ====================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(boot)
  library(digest)
})


boot_mean_ci <- function(x, R, ci_conf, seed_offset) {
  # Bootstrap the mean of x, ignoring NAs. Returns list(mean, ci_lo, ci_hi).
  # seed_offset is added to the base seed so each (assembler, metric)
  # cell gets its own reproducible bootstrap replicates without leaking
  # state across cells.
  x <- x[!is.na(x)]
  if (length(x) < 2L) {
    return(list(mean = if (length(x) == 1L) x[1] else NA_real_,
                ci_lo = NA_real_, ci_hi = NA_real_, n = length(x)))
  }
  stat_fn <- function(data, idx) mean(data[idx])
  set.seed(seed_offset)
  b <- boot::boot(x, statistic = stat_fn, R = R)
  # Use `perc` for the percentile method (deterministic, no bias correction).
  ci <- tryCatch(
    boot::boot.ci(b, conf = ci_conf, type = "perc"),
    error = function(e) NULL
  )
  if (is.null(ci)) {
    return(list(mean = mean(x), ci_lo = NA_real_, ci_hi = NA_real_,
                n = length(x)))
  }
  list(mean  = mean(x),
       ci_lo = ci$percent[4],
       ci_hi = ci$percent[5],
       n     = length(x))
}


compute_table1 <- function(am, R, ci_conf, base_seed) {

  stopifnot(all(c("assembler", "F1", "CIF_assembly") %in% colnames(am)))

  assemblers <- sort(unique(am$assembler))
  out_rows <- lapply(seq_along(assemblers), function(i) {
    a  <- assemblers[i]
    df <- am %>% dplyr::filter(assembler == a)
    # Two separate cell seeds per assembler (F1, CIF) so re-running the
    # F1 bootstrap does not perturb the CIF replicates and vice versa.
    f1  <- boot_mean_ci(df$F1,           R, ci_conf, base_seed + 100L * i + 1L)
    cif <- boot_mean_ci(df$CIF_assembly, R, ci_conf, base_seed + 100L * i + 2L)
    tibble::tibble(
      assembler      = a,
      n_folds        = nrow(df),
      mean_F1        = f1$mean,
      F1_ci_lo       = f1$ci_lo,
      F1_ci_hi       = f1$ci_hi,
      median_F1      = median(df$F1,           na.rm = TRUE),
      mean_CIF       = cif$mean,
      CIF_ci_lo      = cif$ci_lo,
      CIF_ci_hi      = cif$ci_hi,
      median_CIF     = median(df$CIF_assembly, na.rm = TRUE),
      n_CIF_finite   = cif$n
    )
  })
  dplyr::bind_rows(out_rows) %>%
    dplyr::arrange(dplyr::desc(mean_CIF))
}


run <- function(accuracy_manifest, out_tsv, out_sha256,
                R, ci_conf, seed) {
  am <- readr::read_tsv(accuracy_manifest, show_col_types = FALSE)
  tbl <- compute_table1(am, R = R, ci_conf = ci_conf, base_seed = seed)

  dir.create(dirname(out_tsv), recursive = TRUE, showWarnings = FALSE)
  readr::write_tsv(tbl, out_tsv)
  hash <- digest::digest(file = out_tsv, algo = "sha256")
  writeLines(sprintf("%s  %s", hash, basename(out_tsv)), out_sha256)

  message(sprintf("OK  stats_bootstrap_ci  %d assemblers  R=%d  seed=%d",
                  nrow(tbl), R, seed))
  print(tbl)
}


if (exists("snakemake")) {
  run(
    accuracy_manifest = as.character(snakemake@input[["accuracy_manifest"]]),
    out_tsv           = as.character(snakemake@output[["table1"]]),
    out_sha256        = as.character(snakemake@output[["sha256"]]),
    R                 = as.integer(snakemake@params[["R"]]),
    ci_conf           = as.numeric(snakemake@params[["ci_conf"]]),
    seed              = as.integer(snakemake@params[["seed"]])
  )
} else {
  suppressPackageStartupMessages(library(optparse))
  opt <- optparse::parse_args(optparse::OptionParser(option_list = list(
    optparse::make_option("--accuracy_manifest", type = "character"),
    optparse::make_option("--out",               type = "character"),
    optparse::make_option("--sha256",            type = "character"),
    optparse::make_option("--R",                 type = "integer",  default = 10000L),
    optparse::make_option("--ci_conf",           type = "numeric",  default = 0.95),
    optparse::make_option("--seed",              type = "integer",  default = 20260717L)
  )))
  run(opt$accuracy_manifest, opt$out, opt$sha256,
      opt$R, opt$ci_conf, opt$seed)
}
