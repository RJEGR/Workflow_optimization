# ====================================================================
# summary_by_strategy_assembler.R
#
# Stage 5 - collapse the 120-row accuracy_manifest.tsv into a reporting
# table of at most 16 rows for the manuscript:
#
#   Base 9              -> each (strategy x assembler) cell
#   Assembler-marginal 3 -> overall_across_strategies x assembler
#   Strategy-marginal 3  -> strategy x pooled_across_assemblers
#   Grand-pool 1        -> overall x overall  (Ronda 3 F: include_grand_pool = true)
#
# Toggles from config["accuracy"]["aggregation"]:
#   include_assembler_marginal  (default true)
#   include_strategy_marginal   (default true)
#   include_grand_pool          (default true)
#
# Aggregation function: mean +/- sd across the folds in the cell, plus
# median CIF (per Ronda 2 sign-off B), plus Grimm flag counts.
#
# Snakemake invocation:
#     input.accuracy_manifest
#     output.summary
#     output.sha256
#     params.include_assembler_marginal
#     params.include_strategy_marginal
#     params.include_grand_pool
# ====================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(purrr)
  library(digest)
})


# Sentinel labels used for the marginal rows. Distinct from any real
# strategy/assembler label to survive downstream joins unambiguously.
POOL_STRATEGY <- "__pooled_across_strategies__"
POOL_ASSEMBLER <- "__pooled_across_assemblers__"


summarise_group <- function(df, strategy_label, assembler_label) {
  # Aggregation applies to the raw 120-row cross section; each cell is
  # `mean +/- sd` over its `n_folds` observations. NAs (e.g. rawcontigs==0
  # -> undefined precision) are excluded with na.rm=TRUE so a bad fold
  # does not zero-out the cell.
  tibble::tibble(
    strategy               = strategy_label,
    assembler              = assembler_label,
    n_folds                = nrow(df),
    mean_precision         = mean(df$precision,          na.rm = TRUE),
    sd_precision           = sd(df$precision,            na.rm = TRUE),
    mean_sensitivity       = mean(df$sensitivity,        na.rm = TRUE),
    sd_sensitivity         = sd(df$sensitivity,          na.rm = TRUE),
    mean_F1                = mean(df$F1,                 na.rm = TRUE),
    sd_F1                  = sd(df$F1,                   na.rm = TRUE),
    mean_precision_ood     = mean(df$precision_ood,      na.rm = TRUE),
    sd_precision_ood       = sd(df$precision_ood,        na.rm = TRUE),
    mean_precision_combined= mean(df$precision_combined, na.rm = TRUE),
    sd_precision_combined  = sd(df$precision_combined,   na.rm = TRUE),
    mean_CIF               = mean(df$CIF_assembly,       na.rm = TRUE),
    sd_CIF                 = sd(df$CIF_assembly,         na.rm = TRUE),
    median_CIF             = median(df$CIF_assembly,     na.rm = TRUE),
    mean_FP_paralog        = mean(df$FP_paralog,         na.rm = TRUE),
    mean_FP_spurious       = mean(df$FP_spurious,        na.rm = TRUE),
    n_grimm_type_1         = sum(df$grimm_type_1_flag == 1L, na.rm = TRUE),
    n_grimm_type_2         = sum(df$grimm_type_2_flag == 1L, na.rm = TRUE)
  )
}


run <- function(accuracy_manifest,
                out_summary,
                out_sha256,
                include_assembler_marginal = TRUE,
                include_strategy_marginal  = TRUE,
                include_grand_pool         = TRUE) {

  am <- readr::read_tsv(accuracy_manifest, show_col_types = FALSE)
  required <- c("strategy", "assembler", "precision", "sensitivity", "F1",
                "precision_ood", "precision_combined", "CIF_assembly",
                "FP_paralog", "FP_spurious",
                "grimm_type_1_flag", "grimm_type_2_flag")
  missing <- setdiff(required, colnames(am))
  if (length(missing) > 0)
    stop("accuracy_manifest.tsv missing required columns: ",
         paste(missing, collapse = ", "))

  # -----------------------------------------------------------------
  # Base 3 x 3 cells
  # -----------------------------------------------------------------
  base_cells <- am %>%
    dplyr::group_by(strategy, assembler) %>%
    dplyr::group_split() %>%
    purrr::map_dfr(function(g) {
      summarise_group(g, g$strategy[1], g$assembler[1])
    })

  out_parts <- list(base_cells)

  # -----------------------------------------------------------------
  # Assembler-marginal: pool across strategies, keep assembler
  # -----------------------------------------------------------------
  if (isTRUE(include_assembler_marginal)) {
    marg_asm <- am %>%
      dplyr::group_by(assembler) %>%
      dplyr::group_split() %>%
      purrr::map_dfr(function(g) {
        summarise_group(g, POOL_STRATEGY, g$assembler[1])
      })
    out_parts <- c(out_parts, list(marg_asm))
  }

  # -----------------------------------------------------------------
  # Strategy-marginal: pool across assemblers, keep strategy
  # -----------------------------------------------------------------
  if (isTRUE(include_strategy_marginal)) {
    marg_strat <- am %>%
      dplyr::group_by(strategy) %>%
      dplyr::group_split() %>%
      purrr::map_dfr(function(g) {
        summarise_group(g, g$strategy[1], POOL_ASSEMBLER)
      })
    out_parts <- c(out_parts, list(marg_strat))
  }

  # -----------------------------------------------------------------
  # Grand pool: all rows (Ronda 3 F, default true)
  # -----------------------------------------------------------------
  if (isTRUE(include_grand_pool)) {
    grand <- summarise_group(am, POOL_STRATEGY, POOL_ASSEMBLER)
    out_parts <- c(out_parts, list(grand))
  }

  out <- dplyr::bind_rows(out_parts)

  # Consistent, publication-ready ordering: strategy asc, assembler asc,
  # with pooled sentinels at the bottom of their group.
  strat_order <- c(sort(setdiff(unique(am$strategy), POOL_STRATEGY)),
                   POOL_STRATEGY)
  asm_order   <- c(sort(setdiff(unique(am$assembler), POOL_ASSEMBLER)),
                   POOL_ASSEMBLER)
  out <- out %>%
    dplyr::mutate(
      strategy  = factor(strategy,  levels = strat_order),
      assembler = factor(assembler, levels = asm_order)
    ) %>%
    dplyr::arrange(strategy, assembler) %>%
    dplyr::mutate(
      strategy  = as.character(strategy),
      assembler = as.character(assembler)
    )

  dir.create(dirname(out_summary), recursive = TRUE, showWarnings = FALSE)
  readr::write_tsv(out, out_summary)

  hash <- digest::digest(file = out_summary, algo = "sha256")
  writeLines(sprintf("%s  %s", hash, basename(out_summary)), out_sha256)

  message(sprintf(
    "OK  summary_by_strategy_assembler  n_rows=%d  ",
    nrow(out)),
    "(base=", nrow(base_cells),
    ", asm_marginal=", ifelse(include_assembler_marginal, 3, 0),
    ", strat_marginal=", ifelse(include_strategy_marginal, 3, 0),
    ", grand_pool=", ifelse(include_grand_pool, 1, 0), ")")
}


if (exists("snakemake")) {
  run(
    accuracy_manifest = as.character(snakemake@input[["accuracy_manifest"]]),
    out_summary       = as.character(snakemake@output[["summary"]]),
    out_sha256        = as.character(snakemake@output[["sha256"]]),
    include_assembler_marginal =
      as.logical(snakemake@params[["include_assembler_marginal"]]),
    include_strategy_marginal  =
      as.logical(snakemake@params[["include_strategy_marginal"]]),
    include_grand_pool         =
      as.logical(snakemake@params[["include_grand_pool"]])
  )
} else {
  suppressPackageStartupMessages(library(optparse))
  opt <- optparse::parse_args(optparse::OptionParser(option_list = list(
    optparse::make_option("--accuracy_manifest", type = "character"),
    optparse::make_option("--out",               type = "character"),
    optparse::make_option("--sha256",            type = "character"),
    optparse::make_option("--assembler_marginal", action = "store_true",
                          default = TRUE),
    optparse::make_option("--strategy_marginal",  action = "store_true",
                          default = TRUE),
    optparse::make_option("--grand_pool",         action = "store_true",
                          default = TRUE)
  )))
  run(opt$accuracy_manifest, opt$out, opt$sha256,
      opt$assembler_marginal, opt$strategy_marginal, opt$grand_pool)
}
