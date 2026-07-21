# ====================================================================
# figures_from_manifest.R
#
# Stage 6 - emit all publication figures from Stage 5 outputs.
#
# 6 figures x 2 formats (PNG raster @ 300 dpi + PDF vector) = 12 files.
#
# Contract per figure (Ronda 3 Q9 + Q10):
#   Fig02_precision_vs_sensitivity   (S1-only; 60 rows aggregated per SF)
#   FigF1_by_superfamily             (S1-only)
#   FigCIF_per_assembler             (all 120 rows via strategy_summary marginals)
#   Fig_three_way_stack              (all 120 rows)
#   Fig_leakage_distribution         (leakage_summary.tsv)
#   Fig06_grimm_flag_heatmap         (all 120 rows; 3x3 with 2 panels)
#
# The plot functions live in LOSO_viz.R (fork under workflow/scripts/).
# Use snakemake@scriptdir per snakemake_script_gotchas item 3 to source
# it from the correct location.
#
# Snakemake invocation:
#   input.accuracy_manifest, input.strategy_summary, input.leakage_summary
#   output.fig02_png/pdf, output.figf1_png/pdf, output.figcif_png/pdf,
#   output.figtw_png/pdf, output.figleak_png/pdf, output.fig06_png/pdf
#   params.dpi, palette (passed as list to LOSO_viz via `config`)
# ====================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
  library(ggplot2)
  library(patchwork)
})

# Snakemake-aware script directory resolution (gotcha #3).
if (exists("snakemake")) {
  .SCRIPT_DIR <- snakemake@scriptdir
} else {
  .SCRIPT_DIR <- tryCatch(
    dirname(sys.frame(1)$ofile),
    error = function(e) {
      args <- commandArgs(trailingOnly = FALSE)
      fa   <- grep("^--file=", args, value = TRUE)
      if (length(fa) > 0) dirname(sub("^--file=", "", fa[1])) else "."
    }
  )
}
source(file.path(.SCRIPT_DIR, "LOSO_viz.R"))


# -----------------------------------------------------------------
# Adapters -- rename Stage 5 columns to the shapes LOSO_viz.R expects.
# The metric core stays untouched; only the I/O layer moves.
# -----------------------------------------------------------------

# S1-only per-superfamily table for Fig 2 + FigF1.
adapter_per_sf_s1 <- function(am) {
  s1 <- am %>%
    dplyr::filter(strategy == "s1_loso") %>%
    # Legacy `held_out_label` for S1 is "<SF> superfamily"; strip the
    # trailing " superfamily" so labels match the legacy convention.
    dplyr::mutate(
      superfamily = stringr::str_replace(held_out_label,
                                          "\\s*superfamily\\s*$", "")
    ) %>%
    dplyr::rename(tool = assembler)

  s1 %>%
    dplyr::group_by(tool, superfamily) %>%
    dplyr::summarise(
      mean_precision   = mean(precision,   na.rm = TRUE),
      mean_sensitivity = mean(sensitivity, na.rm = TRUE),
      mean_F1          = mean(F1,          na.rm = TRUE),
      n_folds          = dplyr::n(),
      .groups = "drop"
    )
}

# Per-tool CIF for the headline bar plot.
adapter_cif_per_tool <- function(am) {
  am %>%
    dplyr::rename(tool = assembler) %>%
    dplyr::group_by(tool) %>%
    dplyr::summarise(
      median_CIF = median(CIF_assembly, na.rm = TRUE),
      mean_CIF   = mean(CIF_assembly,   na.rm = TRUE),
      n_folds    = dplyr::n(),
      .groups = "drop"
    )
}

# Three-way stack: renames only.
adapter_three_way <- function(am) {
  am %>%
    dplyr::rename(tool = assembler, sample_id = fold_id) %>%
    dplyr::select(sample_id, tool, TP, FP_paralog, FP_spurious)
}

# Leakage distribution: use `held_out_label` as the SF axis when
# strategy == s1_loso (biological SFs); pool the rest under
# "s0_baseline" / "s3_nri:<thr>" so the boxplot still renders informative
# groups per assembler-agnostic diagnostic.
adapter_leakage <- function(am) {
  am %>%
    dplyr::mutate(
      held_out_sf = dplyr::case_when(
        strategy == "s1_loso"         ~ stringr::str_replace(held_out_label,
                                                  "\\s*superfamily\\s*$", ""),
        strategy == "s0_vfold_random" ~ paste0("S0:", held_out_label),
        strategy == "s3_nri"          ~ paste0("S3:", held_out_label),
        TRUE                          ~ as.character(held_out_label)
      ),
      hits_pident90_qcov80 = n_train_hits_high
    ) %>%
    dplyr::select(held_out_sf, hits_pident90_qcov80)
}


# -----------------------------------------------------------------
# ggsave helper - emit PNG (300 dpi) AND PDF from one plot object.
#
# PDF device selection: we deliberately do NOT force `cairo_pdf` here.
# Cairo requires X11/XQuartz on macOS, which is not installed on modern
# Apple Silicon dev hosts by default. ggsave's default `pdf()` device is
# PostScript-based, ships with base R, and produces vector output that
# is more than adequate for publication (GigaScience accepts PostScript-
# style PDFs). If a downstream contributor needs cairo-quality UTF-8
# glyphs or transparency effects, install XQuartz + `r-cairo` locally
# and set device = grDevices::cairo_pdf on this call site.
# -----------------------------------------------------------------
save_both <- function(plot, png_path, pdf_path,
                      width, height, dpi) {
  dir.create(dirname(png_path), recursive = TRUE, showWarnings = FALSE)
  dir.create(dirname(pdf_path), recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(png_path, plot, width = width, height = height, dpi = dpi,
                  units = "in", bg = "white")
  ggplot2::ggsave(pdf_path, plot, width = width, height = height,
                  units = "in", bg = "white")
}


# -----------------------------------------------------------------
# Entrypoint
# -----------------------------------------------------------------
run <- function(accuracy_manifest, strategy_summary, leakage_summary,
                out_paths,     # named list of {png, pdf} per figure
                dpi, config) {

  am   <- readr::read_tsv(accuracy_manifest,  show_col_types = FALSE)
  # strategy_summary is loaded for future use (per-strategy overlays); not
  # currently referenced by any of the 6 figures but the input dependency
  # is declared so Snakemake will re-fire figures if the summary changes.
  ss   <- readr::read_tsv(strategy_summary,   show_col_types = FALSE)
  leak <- readr::read_tsv(leakage_summary,    show_col_types = FALSE)

  per_sf   <- adapter_per_sf_s1(am)
  cif_tbl  <- adapter_cif_per_tool(am)
  three_w  <- adapter_three_way(am)
  # Use leakage_summary.tsv's canonical schema for the audit plot when
  # we can (it has `held_out_sf` and `hits_pident90_qcov80` verbatim);
  # fall back to a manifest-derived version otherwise.
  leak_for_plot <- if (all(c("held_out_sf", "hits_pident90_qcov80")
                           %in% colnames(leak)))
                     leak
                   else
                     adapter_leakage(am)

  # ---- Fig 02: precision vs sensitivity (S1-only) ----------------
  p1 <- plot_precision_vs_sensitivity(per_sf, config = config)
  save_both(p1, out_paths$fig02$png, out_paths$fig02$pdf,
            width = 13, height = 4.5, dpi = dpi)

  # ---- Fig F1: F1 by superfamily (S1-only) -----------------------
  p2 <- plot_f1_by_superfamily(per_sf, config = config)
  save_both(p2, out_paths$figf1$png, out_paths$figf1$pdf,
            width = 11, height = 5.5, dpi = dpi)

  # ---- Fig CIF: median CIF per assembler -------------------------
  p3 <- plot_cif_per_tool(cif_tbl, config = config)
  save_both(p3, out_paths$figcif$png, out_paths$figcif$pdf,
            width = 8, height = 5, dpi = dpi)

  # ---- Fig three-way stack ---------------------------------------
  p4 <- plot_three_way_stack(three_w)
  save_both(p4, out_paths$figtw$png, out_paths$figtw$pdf,
            width = 13, height = 6, dpi = dpi)

  # ---- Fig leakage distribution ----------------------------------
  p5 <- plot_leakage_distribution(leak_for_plot)
  save_both(p5, out_paths$figleak$png, out_paths$figleak$pdf,
            width = 10, height = 5, dpi = dpi)

  # ---- Fig 06: Grimm flag heatmap (Q10) --------------------------
  p6 <- plot_grimm_flag_heatmap(am, config = config)
  save_both(p6, out_paths$fig06$png, out_paths$fig06$pdf,
            width = 8, height = 3.8, dpi = dpi)

  message("OK  figures_from_manifest  6 figures x 2 formats = 12 files")
}


if (exists("snakemake")) {
  out_paths <- list(
    fig02   = list(png = as.character(snakemake@output[["fig02_png"]]),
                   pdf = as.character(snakemake@output[["fig02_pdf"]])),
    figf1   = list(png = as.character(snakemake@output[["figf1_png"]]),
                   pdf = as.character(snakemake@output[["figf1_pdf"]])),
    figcif  = list(png = as.character(snakemake@output[["figcif_png"]]),
                   pdf = as.character(snakemake@output[["figcif_pdf"]])),
    figtw   = list(png = as.character(snakemake@output[["figtw_png"]]),
                   pdf = as.character(snakemake@output[["figtw_pdf"]])),
    figleak = list(png = as.character(snakemake@output[["figleak_png"]]),
                   pdf = as.character(snakemake@output[["figleak_pdf"]])),
    fig06   = list(png = as.character(snakemake@output[["fig06_png"]]),
                   pdf = as.character(snakemake@output[["fig06_pdf"]]))
  )
  run(
    accuracy_manifest = as.character(snakemake@input[["accuracy_manifest"]]),
    strategy_summary  = as.character(snakemake@input[["strategy_summary"]]),
    leakage_summary   = as.character(snakemake@input[["leakage_summary"]]),
    out_paths         = out_paths,
    dpi               = as.numeric(snakemake@params[["dpi"]]),
    config            = snakemake@config
  )
} else {
  stop("figures_from_manifest.R is Snakemake-only (many outputs); ",
       "invoke via `snakemake --cores N figures_from_manifest`.")
}
