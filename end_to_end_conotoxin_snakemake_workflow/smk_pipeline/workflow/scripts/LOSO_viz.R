# ====================================================================
# LOSO_viz.R  -  Stage 6 fork (workflow/scripts/)
#
# Fork of context/legacy_stage6/LOSO_viz.R.
#
# CHANGES vs. legacy (documented for auditability):
#   1. .TOOL_RECODE extended with lowercase keys `trinity`, `rnaspades`,
#      `rnabloom` that match config.assembly.assemblers.*.enabled in the
#      current Snakemake benchmark. Legacy uppercase keys retained for
#      back-compat with the older manual pipeline.
#   2. .TOOL_COLOURS reads config["analysis"]["figures"]["palette"] when
#      called from a Snakemake context (via a small helper) so palette
#      changes only need to happen in config.yaml. When sourced outside
#      Snakemake, falls back to the legacy Wes-Anderson-style palette.
#   3. Legacy plot functions (plot_precision_vs_sensitivity,
#      plot_f1_by_superfamily, plot_cif_per_tool, plot_three_way_stack,
#      plot_leakage_distribution) preserved VERBATIM in shape/style;
#      manuscript numbers depend on them.
#   4. New: plot_grimm_flag_heatmap() for Fig 6 (Ronda 3 Q10) -- 3x3
#      strategy x assembler heatmap with two panels for Type-1 and
#      Type-2 flags, viridis scale, k/N annotations.
#
# Public API:
#   theme_loso(...)
#   recode_tool_factor(tbl, col = tool)
#   tool_palette(config = NULL)                 -- named palette resolver
#   plot_precision_vs_sensitivity(per_sf_tbl)   -- S1-only (Ronda 3 Q9)
#   plot_f1_by_superfamily(per_sf_tbl)          -- S1-only (Ronda 3 Q9)
#   plot_cif_per_tool(cif_per_tool_tbl)
#   plot_three_way_stack(three_way_tbl)
#   plot_leakage_distribution(leak_tbl)
#   plot_grimm_flag_heatmap(accuracy_manifest_tbl, config = NULL)  [NEW]
#
# The original file is preserved intact under context/legacy_stage6/.
# ====================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(forcats)
  library(ggplot2)
  library(scales)
})


# -----------------------------------------------------------------
# Display recode. Uppercase keys = legacy pipeline; lowercase keys =
# Snakemake benchmark. Both map to the same paper-ready pretty labels.
# Add new assemblers here AND in config.analysis.figures.palette.
# -----------------------------------------------------------------
.TOOL_RECODE <- c(
  # -- lowercase (Snakemake benchmark; primary) ---------------------
  trinity     = "Trinity",
  rnaspades   = "rnaSPAdes",
  rnabloom    = "RNA-Bloom",
  # -- uppercase (legacy manual pipeline; for back-compat) ----------
  STRINGTIE   = "StringTie",
  SPADES      = "rnaSPAdes",
  TRINITY     = "Trinity",
  IDBA        = "IDBA",
  MEGAHIT     = "MEGAHIT",
  RNABLOOM    = "RNA-Bloom",
  BRIDGER     = "Bridger",
  TRANSABBYS  = "Trans-ABySS",
  BINPACKER   = "BinPacker",
  SOAPDENOVO  = "SOAP-denovo",
  CSTONE      = "Cstone",
  TRANSLIG    = "TransLiG",
  Baseline    = "Baseline",
  PLASS       = "PinguiN (nuclassemble)"
)


# Fallback palette from the legacy viz — used when config is unavailable
# (CLI standalone, ad-hoc plotting).
.LEGACY_PALETTE <- c(
  "Trinity"                = "#5B1A18",
  "rnaSPAdes"              = "#FD6467",
  "RNA-Bloom"              = "#F1BB7B",
  "StringTie"              = "#D67236",
  "IDBA"                   = "#7294D4",
  "MEGAHIT"                = "#E69F00",
  "Bridger"                = "#56B4E9",
  "Trans-ABySS"            = "#009E73",
  "BinPacker"              = "#F0E442",
  "SOAP-denovo"            = "#0072B2",
  "Cstone"                 = "#D55E00",
  "TransLiG"               = "#CC79A7",
  "Baseline"               = "#999999",
  "PinguiN (nuclassemble)" = "#000000"
)


# -----------------------------------------------------------------
# tool_palette(config = NULL)
#
# Return a named colour palette keyed by the PRETTY labels emitted by
# `recode_tool_factor()`. When a config list is provided (e.g. from
# Snakemake's `snakemake@config`) the palette in
# config$analysis$figures$palette is preferred: entries there use the
# raw assembler key (trinity/rnaspades/rnabloom) and are mapped through
# .TOOL_RECODE to the pretty label before returning. Unknown tools
# render in the legacy palette or fall back to grey60.
# -----------------------------------------------------------------
tool_palette <- function(config = NULL) {
  pal <- .LEGACY_PALETTE
  if (!is.null(config) &&
      !is.null(config$analysis$figures$palette)) {
    user_pal <- config$analysis$figures$palette
    for (k in names(user_pal)) {
      pretty <- .TOOL_RECODE[[k]]
      if (!is.null(pretty)) pal[[pretty]] <- user_pal[[k]]
    }
  }
  pal
}


theme_loso <- function(base_size = 10, legend_pos = "top", ...) {
  ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(
      legend.position    = legend_pos,
      strip.background   = ggplot2::element_rect(fill = "gray90",
                                                 color = "white"),
      strip.text         = ggplot2::element_text(hjust = 0),
      axis.text          = ggplot2::element_text(color = "black"),
      panel.grid.minor   = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_blank(),
      ...
    )
}


# Recode a `tool` column (any case) into pretty labels, lock the factor
# levels to the .TOOL_RECODE display order.
recode_tool_factor <- function(tbl, col = "tool") {
  tbl[[col]] <- dplyr::recode(tbl[[col]], !!!.TOOL_RECODE)
  # Unique pretty labels in the order they first appear in .TOOL_RECODE
  ordered_levels <- unique(unname(.TOOL_RECODE))
  tbl[[col]] <- factor(tbl[[col]], levels = ordered_levels)
  tbl
}


# =================================================================
# LEGACY VERBATIM PLOTS
# =================================================================

# -----------------------------------------------------------------
# plot_precision_vs_sensitivity(per_sf_tbl)   -- S1-only by contract
# Expects columns: tool, superfamily, mean_precision, mean_sensitivity.
# -----------------------------------------------------------------
plot_precision_vs_sensitivity <- function(per_sf_tbl, config = NULL) {

  d <- recode_tool_factor(per_sf_tbl)
  pal <- tool_palette(config)

  ggplot2::ggplot(d, ggplot2::aes(x = mean_sensitivity,
                                   y = mean_precision,
                                   color = tool)) +
    ggplot2::facet_wrap(~tool, nrow = 1) +
    ggplot2::geom_point(alpha = 0.85, size = 2.4) +
    ggplot2::scale_color_manual("", values = pal, na.value = "grey60") +
    ggplot2::xlim(0, 1) + ggplot2::ylim(0, 1) +
    ggplot2::labs(
      x     = "Mean sensitivity (TP / InputNsequences)",
      y     = "Mean precision (TP / (TP + FP))",
      title = paste("LOSO precision vs sensitivity at 90% ref. coverage,",
                    "per held-out superfamily")
    ) +
    theme_loso(legend_pos = "none")
}


# -----------------------------------------------------------------
# plot_f1_by_superfamily(per_sf_tbl)   -- S1-only by contract
# Expects: tool, superfamily, mean_F1.
# -----------------------------------------------------------------
plot_f1_by_superfamily <- function(per_sf_tbl, config = NULL) {

  d <- recode_tool_factor(per_sf_tbl) %>%
    dplyr::mutate(
      superfamily = forcats::fct_reorder(superfamily, mean_F1, .desc = TRUE)
    )
  pal <- tool_palette(config)

  ggplot2::ggplot(d, ggplot2::aes(x = superfamily, y = mean_F1,
                                   color = tool, group = tool)) +
    ggplot2::geom_point(size = 2.5, alpha = 0.85) +
    ggplot2::geom_line(alpha = 0.45) +
    ggplot2::scale_color_manual("", values = pal, na.value = "grey60") +
    ggplot2::labs(
      x     = "Held-out conotoxin superfamily",
      y     = expression(F[1] ~ "at 90% ref. coverage"),
      title = "LOSO F1 by held-out superfamily, all assemblers"
    ) +
    theme_loso() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)
    )
}


# -----------------------------------------------------------------
# plot_cif_per_tool(cif_per_tool_tbl)
# Expects: tool, median_CIF.  (Table 1 headline figure.)
# -----------------------------------------------------------------
plot_cif_per_tool <- function(cif_per_tool_tbl, config = NULL) {

  d <- recode_tool_factor(cif_per_tool_tbl) %>%
    dplyr::mutate(
      tool = forcats::fct_reorder(tool, median_CIF, .desc = TRUE)
    )
  pal <- tool_palette(config)

  ggplot2::ggplot(d, ggplot2::aes(x = tool, y = median_CIF, fill = tool)) +
    ggplot2::geom_col(width = 0.65) +
    ggplot2::geom_hline(yintercept = 1, linetype = "dashed",
                        color = "grey30") +
    ggplot2::scale_fill_manual("", values = pal, na.value = "grey60") +
    ggplot2::labs(
      x     = "Assembler",
      y     = "Median Circularity Inflation Factor",
      title = "CIF per assembler (precision_combined / precision_OOD)",
      subtitle = paste("CIF = 1 means random-CV would have given the",
                       "same precision as LOSO")
    ) +
    theme_loso(legend_pos = "none") +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30,
                                                       hjust = 1))
}


# -----------------------------------------------------------------
# plot_three_way_stack(three_way_tbl)
# Expects: sample_id, tool, TP, FP_paralog, FP_spurious.
# -----------------------------------------------------------------
plot_three_way_stack <- function(three_way_tbl) {

  d <- three_way_tbl %>%
    dplyr::select(sample_id, tool, TP, FP_paralog, FP_spurious) %>%
    tidyr::pivot_longer(c(TP, FP_paralog, FP_spurious),
                        names_to = "class", values_to = "n")
  d <- recode_tool_factor(d)
  d$class <- factor(d$class,
                    levels = c("TP", "FP_paralog", "FP_spurious"))

  ggplot2::ggplot(d, ggplot2::aes(x = sample_id, y = n, fill = class)) +
    ggplot2::facet_wrap(~tool, scales = "free", nrow = 2) +
    ggplot2::geom_col(position = "fill", width = 0.85) +
    ggplot2::scale_fill_manual(
      values = c(TP          = "#0072B2",
                 FP_paralog  = "#E69F00",
                 FP_spurious = "grey60"),
      labels = c(TP          = "TP (test SF)",
                 FP_paralog  = "FP-paralog (train-only)",
                 FP_spurious = "FP-spurious (neither)")
    ) +
    ggplot2::labs(
      x     = "Held-out fold (sample_id)",
      y     = "Proportion of contigs",
      title = "Three-way classification of LOSO contigs",
      fill  = NULL
    ) +
    theme_loso() +
    ggplot2::theme(axis.text.x  = ggplot2::element_blank(),
                   axis.ticks.x = ggplot2::element_blank())
}


# -----------------------------------------------------------------
# plot_leakage_distribution(leak_tbl)
# Expects: held_out_sf, hits_pident90_qcov80.
# -----------------------------------------------------------------
plot_leakage_distribution <- function(leak_tbl) {

  d <- leak_tbl %>%
    dplyr::mutate(
      held_out_sf = forcats::fct_reorder(held_out_sf,
                                          hits_pident90_qcov80, median)
    )

  ggplot2::ggplot(d, ggplot2::aes(x = held_out_sf,
                                   y = hits_pident90_qcov80)) +
    ggplot2::geom_boxplot(fill = "grey85", outlier.size = 1) +
    ggplot2::labs(
      x     = "Held-out superfamily",
      y     = "Contigs with high-identity hit to TRAINING reference",
      title = "Leakage audit: BLAST against train_<sf>.fasta",
      subtitle = paste("pident >= 90, qcov >= 80; non-zero values usually",
                       "indicate genuine paralog overlap")
    ) +
    theme_loso() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45,
                                                       hjust = 1))
}


# =================================================================
# NEW -- Fig 6: Grimm flag heatmap (Ronda 3 Q10)
# =================================================================

# -----------------------------------------------------------------
# plot_grimm_flag_heatmap(accuracy_manifest_tbl, config = NULL)
#
# Two-panel heatmap of Grimm flag prevalence across (strategy, assembler).
# Cells encode the fraction of folds with flag == 1 for the panel's flag,
# annotated as "k/N" strings for legibility.
#
# Axes (from config.analysis.figures.grimm_heatmap; overridable):
#   x   assembler   (default: config.figures.grimm_heatmap.x_axis)
#   y   strategy    (default: config.figures.grimm_heatmap.y_axis)
#   panels          Type-1 and Type-2 side-by-side
#
# Expected input columns:
#   strategy, assembler, grimm_type_1_flag, grimm_type_2_flag
# Any 0/1 flag columns are accepted.
# -----------------------------------------------------------------
plot_grimm_flag_heatmap <- function(accuracy_manifest_tbl,
                                    config = NULL) {

  # Resolve axes + panels from config, with sane defaults.
  cfg <- config$analysis$figures$grimm_heatmap
  x_col   <- if (!is.null(cfg$x_axis)) cfg$x_axis else "assembler"
  y_col   <- if (!is.null(cfg$y_axis)) cfg$y_axis else "strategy"
  panels  <- if (!is.null(cfg$panels))
                cfg$panels
             else c("grimm_type_1_flag", "grimm_type_2_flag")
  annotate_kN <- if (!is.null(cfg$annotate_kN)) cfg$annotate_kN else TRUE

  stopifnot(
    all(c(x_col, y_col, panels) %in% colnames(accuracy_manifest_tbl))
  )

  # Long-format aggregation: one row per (strategy, assembler, panel).
  d <- accuracy_manifest_tbl %>%
    dplyr::select(dplyr::all_of(c(x_col, y_col, panels))) %>%
    tidyr::pivot_longer(dplyr::all_of(panels),
                        names_to = "flag",
                        values_to = "value") %>%
    dplyr::mutate(value = as.integer(value)) %>%
    dplyr::group_by(!!!rlang::syms(c(y_col, x_col, "flag"))) %>%
    dplyr::summarise(
      n_flag_true = sum(value == 1L, na.rm = TRUE),
      n_total     = dplyr::n(),
      fraction    = n_flag_true / n_total,
      label       = sprintf("%d/%d", n_flag_true, n_total),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      flag = dplyr::recode(flag,
                           grimm_type_1_flag = "Type 1 (leakage-detectable)",
                           grimm_type_2_flag = "Type 2 (CIF-inflated)")
    )

  # Recode assembler pretty labels (if the axis is `assembler`).
  if (x_col == "assembler")
    d <- recode_tool_factor(d, col = x_col)
  if (y_col == "assembler")
    d <- recode_tool_factor(d, col = y_col)

  p <- ggplot2::ggplot(d,
        ggplot2::aes(x = .data[[x_col]],
                     y = .data[[y_col]],
                     fill = fraction)) +
    ggplot2::facet_wrap(~flag, nrow = 1) +
    ggplot2::geom_tile(color = "white", linewidth = 0.6) +
    ggplot2::scale_fill_viridis_c(
      "fraction of folds with flag = 1",
      option = "viridis",
      limits = c(0, 1),
      labels = scales::percent_format(accuracy = 1)
    ) +
    ggplot2::labs(
      x     = tools::toTitleCase(x_col),
      y     = tools::toTitleCase(y_col),
      title = "Grimm circularity flag prevalence per (strategy, assembler)"
    ) +
    theme_loso() +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 30, hjust = 1)
    )

  if (isTRUE(annotate_kN)) {
    p <- p + ggplot2::geom_text(
      ggplot2::aes(label = label),
      color = "white",
      fontface = "bold",
      size = 3.4
    )
  }
  p
}
