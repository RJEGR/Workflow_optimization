#!/usr/bin/env Rscript
# =============================================================================
# 14_plot_titration_curve.R — Stage 3 opt-in titration figure.
#
# Ports the legacy Effort.R analysis into the Snakemake workflow, driven by
# `snakemake@input$depths`, `snakemake@input$index`, and `snakemake@output`.
# Produces the coverage-saturation curve (Figure S1 of the manuscript in
# preparation) plus a tidy summary TSV.
#
# The legacy Effort.R hardcoded Windows paths and a specific coverage-level
# factor; here both come from config.yaml via the checkpoint.
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
})

s        <- snakemake
depths_v <- as.character(s@input$depths)
index_tsv<- s@input$index
out_pdf  <- s@output$pdf
out_tsv  <- s@output$tsv
log_path <- s@log[[1]]

dir.create(dirname(log_path), recursive = TRUE, showWarnings = FALSE)
sink(log_path, append = TRUE, split = TRUE)

if (length(depths_v) == 0) {
  cat("[info] titration disabled or no depth files; emitting empty artefacts.\n")
  file.create(out_pdf); file.create(out_tsv); quit(status = 0)
}

cat(sprintf("[info] reading %d depth files\n", length(depths_v)))

# Parse the path pattern:
#   results/03_simulation/{version}/titration/depth/{strategy}/{fold_id}/cov{coverage}.depth.tsv.gz
parse_meta <- function(p) {
  m <- regmatches(
    p,
    regexec("depth/([^/]+)/([^/]+)/cov([0-9]+)\\.depth\\.tsv\\.gz$", p)
  )[[1]]
  list(strategy = m[2], fold_id = m[3], coverage = as.integer(m[4]))
}

summarise_one <- function(p) {
  meta <- parse_meta(p)
  df   <- read_tsv(
    p,
    col_names = c("chrom", "pos", "depth"),
    col_types = cols(chrom = "c", pos = "i", depth = "i")
  )
  df %>%
    group_by(chrom) %>%
    summarise(
      total_bases   = n(),
      covered_bases = sum(depth > 0),
      pct_coverage  = covered_bases / total_bases,
      mean_depth    = mean(depth),
      sd_depth      = sd(depth),
      .groups       = "drop"
    ) %>%
    mutate(
      strategy = meta$strategy,
      fold_id  = meta$fold_id,
      coverage = meta$coverage
    )
}

per_ref <- map_dfr(depths_v, summarise_one)
write_tsv(per_ref, out_tsv)
cat(sprintf("[info] wrote %d rows to %s\n", nrow(per_ref), out_tsv))

# ---- Figure S1 -------------------------------------------------------------
cov_levels <- per_ref %>% distinct(coverage) %>% arrange(coverage) %>% pull(coverage)

p_saturation <- per_ref %>%
  mutate(coverage = factor(coverage, levels = cov_levels)) %>%
  ggplot(aes(x = coverage, y = pct_coverage)) +
  geom_boxplot(alpha = .35, outlier.size = .8) +
  stat_summary(fun = mean, geom = "point", shape = 18, size = 3, color = "firebrick") +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     limits = c(NA, 1.001)) +
  labs(x = "Nominal fold coverage (fcov)",
       y = "Reference bases covered (%)",
       title = "Coverage saturation across simulated titration",
       subtitle = "Boxes = per-reference distribution; red diamonds = mean") +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold"))

# Fraction of references that reach >= 95% coverage per coverage bin.
p_fullcov <- per_ref %>%
  group_by(coverage) %>%
  summarise(
    n_refs       = n(),
    n_full       = sum(pct_coverage >= 0.95),
    frac_full    = n_full / n_refs,
    .groups      = "drop"
  ) %>%
  mutate(coverage = factor(coverage, levels = cov_levels)) %>%
  ggplot(aes(x = coverage, y = frac_full, group = 1)) +
  geom_line(color = "steelblue", linewidth = .8) +
  geom_point(color = "steelblue", size = 2) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     limits = c(0, 1.02)) +
  labs(x = "Nominal fold coverage (fcov)",
       y = "% of references with >=95% coverage") +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank())

fig <- p_saturation / p_fullcov + plot_layout(heights = c(2, 1))

ggsave(out_pdf, fig, width = 9, height = 8, device = cairo_pdf)
cat(sprintf("[done] wrote %s\n", out_pdf))
sink()
