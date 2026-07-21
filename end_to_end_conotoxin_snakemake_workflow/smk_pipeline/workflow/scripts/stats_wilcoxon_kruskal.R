# ====================================================================
# stats_wilcoxon_kruskal.R
#
# Stage 6 - non-parametric between-strategy comparison and global
# assembler-effect tests on F1 (headline metric, 90% ref cov, Behera 2022).
#
# TESTS EMITTED
# -------------
# (1) table_wilcoxon_pairwise.tsv
#     For each (strategy_pair) x (assembler) cell we try a paired
#     Wilcoxon signed-rank on F1 matched by fold_id. Strategies in
#     this benchmark have DISJOINT fold_id spaces by design (S0 uses
#     Fold01..Fold12, S1 uses <SF>_superfamily, S3 uses thr_<x.xx>);
#     pairs therefore always fall back to Mann-Whitney U. The `test`
#     column records which was actually run. Holm correction is
#     applied across all rows in the table (config.stats.wilcoxon.p_adjust_method).
#
# (2) table_kruskal_wallis.tsv
#     Global effect of assembler on F1 across all 120 rows. If p < 0.05
#     and config.stats.kruskal_wallis.posthoc == "dunn", Dunn's test is
#     appended as additional rows with the assembler pair identified
#     in the `contrast` column.
#
# Snakemake invocation:
#   input.accuracy_manifest
#   output.wilcoxon
#   output.kruskal
#   output.sha256_wilcoxon
#   output.sha256_kruskal
#   params.pairs, p_adjust_method, kw_posthoc, kw_posthoc_p_adjust
# ====================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(digest)
})


# -----------------------------------------------------------------
# dunn_test_inline(x, g, p_adjust_method)
#
# Vendored Dunn's test (Dunn 1964; tie correction per Dinno 2015 and
# Elliott & Hynan 2011). Zero external dependency: the CRAN
# `dunn.test` package is not on conda-forge for osx-arm64 and pulling
# in a heavier alternative (r-pmcmrplus / r-rstatix / r-fsa) just to
# get this ~25-line algorithm was not worth the env-solve time.
#
# Algorithm:
#   1. Rank all N observations across groups (ties averaged).
#   2. Per group i, compute mean_rank R_i = mean(ranks_i).
#   3. Tie correction  C = sum(t^3 - t) / (N - 1) where t are tie sizes.
#   4. For every ordered pair (i, j), i < j:
#        sigma_ij = sqrt( ((N*(N+1) - C) / 12) * (1/n_i + 1/n_j) )
#        z_ij     = |R_i - R_j| / sigma_ij
#        p_ij     = 2 * (1 - pnorm(z_ij))          (two-sided)
#   5. Apply `p_adjust_method` across all K*(K-1)/2 comparisons.
#
# Returns a tibble with one row per pair (columns: contrast, statistic,
# p_value, p_adj). Matches what the removed dunn.test::dunn.test used
# to feed into the aggregator.
# -----------------------------------------------------------------
dunn_test_inline <- function(x, g, p_adjust_method = "holm") {
  ok       <- !is.na(x) & !is.na(g)
  x        <- x[ok]
  g        <- factor(g[ok])
  groups   <- levels(g)
  K        <- length(groups)
  N        <- length(x)
  stopifnot(K >= 2L, N >= K)

  r        <- rank(x, ties.method = "average")
  n_i      <- tapply(r, g, length)
  R_i      <- tapply(r, g, mean)

  # Tie correction (Dinno 2015 eq 3): 0 when no ties.
  tab      <- table(x)
  ties     <- as.numeric(tab[tab > 1])
  C        <- if (length(ties) > 0) sum(ties^3 - ties) / (N - 1) else 0

  pair_ix  <- combn(K, 2)
  rows     <- lapply(seq_len(ncol(pair_ix)), function(k) {
    i <- pair_ix[1, k]; j <- pair_ix[2, k]
    var_ij  <- ((N * (N + 1) - C) / 12) * (1 / n_i[i] + 1 / n_i[j])
    sigma   <- sqrt(var_ij)
    z       <- abs(R_i[i] - R_i[j]) / sigma
    p       <- 2 * (1 - pnorm(z))
    tibble::tibble(
      contrast  = paste(groups[i], "vs", groups[j]),
      statistic = unname(z),
      p_value   = unname(p)
    )
  })
  out <- dplyr::bind_rows(rows)
  out$p_adj <- p.adjust(out$p_value, method = p_adjust_method)
  out
}


# -----------------------------------------------------------------
# Wilcoxon per (pair, assembler).
# Attempts paired; falls back to Mann-Whitney U with `alternative =
# "two.sided"` when no fold_id overlap exists. Records which test ran.
# -----------------------------------------------------------------
one_wilcoxon <- function(f1_a, f1_b, ids_a, ids_b) {
  common <- intersect(ids_a, ids_b)
  if (length(common) >= 2L) {
    # paired branch (present for future pipelines that share fold_ids)
    xa <- f1_a[match(common, ids_a)]
    xb <- f1_b[match(common, ids_b)]
    res <- suppressWarnings(wilcox.test(xa, xb, paired = TRUE))
    return(list(test = "wilcoxon_paired",
                statistic = unname(res$statistic),
                p_value   = res$p.value,
                n_common  = length(common),
                n_a       = length(f1_a),
                n_b       = length(f1_b)))
  }
  # unpaired MWU branch (the actual case for S0/S1/S3)
  res <- suppressWarnings(wilcox.test(f1_a, f1_b,
                                      paired = FALSE, exact = FALSE))
  list(test = "mann_whitney_u",
       statistic = unname(res$statistic),
       p_value   = res$p.value,
       n_common  = 0L,
       n_a       = length(f1_a),
       n_b       = length(f1_b))
}


run_wilcoxon <- function(am, pairs, p_adjust_method) {

  stopifnot(all(c("strategy", "assembler", "fold_id", "F1") %in% colnames(am)))
  assemblers <- sort(unique(am$assembler))

  rows <- list()
  for (p in pairs) {
    s_a <- p[[1]]; s_b <- p[[2]]
    for (a in assemblers) {
      df_a <- am %>% dplyr::filter(strategy == s_a, assembler == a)
      df_b <- am %>% dplyr::filter(strategy == s_b, assembler == a)
      if (nrow(df_a) == 0L || nrow(df_b) == 0L) {
        rows[[length(rows) + 1L]] <- tibble::tibble(
          strategy_a = s_a, strategy_b = s_b, assembler = a,
          test = "skipped_empty", statistic = NA_real_,
          p_value = NA_real_, p_adj = NA_real_,
          n_common = NA_integer_, n_a = nrow(df_a), n_b = nrow(df_b),
          mean_F1_a = NA_real_, mean_F1_b = NA_real_, delta_mean_F1 = NA_real_
        )
        next
      }
      r <- one_wilcoxon(df_a$F1, df_b$F1, df_a$fold_id, df_b$fold_id)
      rows[[length(rows) + 1L]] <- tibble::tibble(
        strategy_a    = s_a,
        strategy_b    = s_b,
        assembler     = a,
        test          = r$test,
        statistic     = r$statistic,
        p_value       = r$p_value,
        p_adj         = NA_real_,      # filled below
        n_common      = r$n_common,
        n_a           = r$n_a,
        n_b           = r$n_b,
        mean_F1_a     = mean(df_a$F1, na.rm = TRUE),
        mean_F1_b     = mean(df_b$F1, na.rm = TRUE),
        delta_mean_F1 = mean(df_a$F1, na.rm = TRUE) - mean(df_b$F1, na.rm = TRUE)
      )
    }
  }
  out <- dplyr::bind_rows(rows)
  # Holm-adjust across the whole table (skipped rows carry NA and are
  # ignored by p.adjust's default n = length(p_value)). Only adjust
  # non-NA cells.
  mask <- !is.na(out$p_value)
  out$p_adj[mask] <- p.adjust(out$p_value[mask], method = p_adjust_method)
  out
}


# -----------------------------------------------------------------
# Kruskal-Wallis (global assembler effect) + optional Dunn post-hoc.
# -----------------------------------------------------------------
run_kruskal <- function(am, posthoc, posthoc_p_adjust) {

  stopifnot(all(c("assembler", "F1") %in% colnames(am)))

  am_defined <- am %>% dplyr::filter(!is.na(F1))
  kw <- kruskal.test(F1 ~ factor(assembler), data = am_defined)

  rows <- list(
    tibble::tibble(
      contrast   = "GLOBAL: F1 ~ assembler",
      test       = "kruskal_wallis",
      statistic  = unname(kw$statistic),
      df         = unname(kw$parameter),
      p_value    = kw$p.value,
      p_adj      = kw$p.value,
      n_groups   = length(unique(am_defined$assembler)),
      n_obs      = nrow(am_defined),
      note       = ""
    )
  )

  if (kw$p.value < 0.05 && identical(posthoc, "dunn")) {
    dunn <- dunn_test_inline(am_defined$F1,
                             am_defined$assembler,
                             p_adjust_method = posthoc_p_adjust)
    for (i in seq_len(nrow(dunn))) {
      rows[[length(rows) + 1L]] <- tibble::tibble(
        contrast   = dunn$contrast[i],
        test       = paste0("dunn_", posthoc_p_adjust),
        statistic  = dunn$statistic[i],
        df         = NA_real_,
        p_value    = dunn$p_value[i],
        p_adj      = dunn$p_adj[i],
        n_groups   = 2L,
        n_obs      = nrow(am_defined),
        note       = "post-hoc; global KW p < 0.05"
      )
    }
  }
  dplyr::bind_rows(rows)
}


run <- function(accuracy_manifest,
                out_wilcoxon,   out_kruskal,
                sha_wilcoxon,   sha_kruskal,
                pairs,          p_adjust_method,
                kw_posthoc,     kw_posthoc_p_adjust) {

  am <- readr::read_tsv(accuracy_manifest, show_col_types = FALSE)

  # ---- Wilcoxon ---------------------------------------------------
  w <- run_wilcoxon(am, pairs = pairs, p_adjust_method = p_adjust_method)
  dir.create(dirname(out_wilcoxon), recursive = TRUE, showWarnings = FALSE)
  readr::write_tsv(w, out_wilcoxon)
  writeLines(sprintf("%s  %s",
                     digest::digest(file = out_wilcoxon, algo = "sha256"),
                     basename(out_wilcoxon)),
             sha_wilcoxon)
  message(sprintf("OK  wilcoxon  %d rows  p_adjust=%s",
                  nrow(w), p_adjust_method))

  # ---- Kruskal-Wallis ---------------------------------------------
  k <- run_kruskal(am, posthoc = kw_posthoc,
                   posthoc_p_adjust = kw_posthoc_p_adjust)
  readr::write_tsv(k, out_kruskal)
  writeLines(sprintf("%s  %s",
                     digest::digest(file = out_kruskal, algo = "sha256"),
                     basename(out_kruskal)),
             sha_kruskal)
  message(sprintf("OK  kruskal_wallis  global_p=%.4g  n_rows=%d",
                  k$p_value[1], nrow(k)))
}


if (exists("snakemake")) {
  pairs_raw <- snakemake@params[["pairs"]]
  # Snakemake YAML lists arrive as nested lists (list of length-2 char vecs).
  pairs <- if (is.list(pairs_raw)) lapply(pairs_raw, as.character) else pairs_raw
  run(
    accuracy_manifest    = as.character(snakemake@input[["accuracy_manifest"]]),
    out_wilcoxon         = as.character(snakemake@output[["wilcoxon"]]),
    out_kruskal          = as.character(snakemake@output[["kruskal"]]),
    sha_wilcoxon         = as.character(snakemake@output[["sha256_wilcoxon"]]),
    sha_kruskal          = as.character(snakemake@output[["sha256_kruskal"]]),
    pairs                = pairs,
    p_adjust_method      = as.character(snakemake@params[["p_adjust_method"]]),
    kw_posthoc           = as.character(snakemake@params[["kw_posthoc"]]),
    kw_posthoc_p_adjust  = as.character(snakemake@params[["kw_posthoc_p_adjust"]])
  )
} else {
  suppressPackageStartupMessages(library(optparse))
  opt <- optparse::parse_args(optparse::OptionParser(option_list = list(
    optparse::make_option("--accuracy_manifest",  type = "character"),
    optparse::make_option("--wilcoxon_out",       type = "character"),
    optparse::make_option("--kruskal_out",        type = "character"),
    optparse::make_option("--sha_wilcoxon",       type = "character"),
    optparse::make_option("--sha_kruskal",        type = "character"),
    optparse::make_option("--pairs",              type = "character",
      default = "s0_vfold_random,s1_loso;s0_vfold_random,s3_nri;s1_loso,s3_nri",
      help    = "Semicolon-separated pairs of comma-separated strategy names"),
    optparse::make_option("--p_adjust_method",    type = "character", default = "holm"),
    optparse::make_option("--kw_posthoc",         type = "character", default = "dunn"),
    optparse::make_option("--kw_posthoc_p_adjust", type = "character", default = "holm")
  )))
  pairs <- lapply(strsplit(opt$pairs, ";", fixed = TRUE)[[1]],
                  function(p) strsplit(p, ",", fixed = TRUE)[[1]])
  run(opt$accuracy_manifest,
      opt$wilcoxon_out, opt$kruskal_out,
      opt$sha_wilcoxon, opt$sha_kruskal,
      pairs, opt$p_adjust_method,
      opt$kw_posthoc, opt$kw_posthoc_p_adjust)
}
