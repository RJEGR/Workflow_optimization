# =============================================================================
# 06_analysis.smk  -  Stage 6: Statistical analysis, figures & manuscript snippets
# Owner: Agent 6 (Analysis & Reporting)
# Snakemake >= 9.0
# =============================================================================
# INPUT contract (from Stage 5, closed 2026-07-17):
#   results/05_accuracy/{version}/accuracy_manifest.tsv    (46 cols x 120 rows)
#   results/05_accuracy/{version}/strategy_summary.tsv     (16 rows)
#   results/05_accuracy/{version}/leakage_summary.tsv
#   results/05_accuracy/{version}/accuracy_manifest.tsv.sha256
#
# OUTPUT contract (publication-ready; user copy-pastes to manuscript.docx):
#   results/06_analysis/{version}/tables/  x 5 TSVs
#   results/06_analysis/{version}/figures/ x 12 files (6 x PNG+PDF)
#   results/06_analysis/{version}/manuscript_snippets/ x 2 MD
#   results/06_analysis/{version}/qc/analysis_invariants.txt
#   results/06_analysis/{version}/qc/analysis_verdict.ok  (sentinel)
#
# DAG (10 rules, no checkpoints):
#   0. stage6_capture_stage5_sha256  (localrule)
#   1. stage6_stats_bootstrap_ci             -> table1
#   2. stage6_stats_wilcoxon_kruskal         -> wilcoxon + kruskal
#   3. stage6_tables_publication             -> marginals + subgroup
#   4. stage6_figures_from_manifest          -> 12 files
#   5. stage6_manuscript_snippets            -> data_availability + availability
#   6. stage6_check_analysis_invariants      (localrule; always rc=0)
#   7. stage6_verdict_gate                   (localrule; halts on FAIL)
#
# GATE ARCHITECTURE reused from Stage 5 (snakemake_script_gotchas item 5):
#   check_analysis_invariants ALWAYS exits rc=0 -> report survives failure.
#   verdict_gate greps the report and returns rc=1 on FAIL, without any
#   output to be auto-deleted by Snakemake.
#
# 22 real transcriptomes are OUT OF SCOPE (Ronda 3 Q12 = C). Fig 5 + Table 2
# of the manuscript are deferred to a future Stage 7.
# =============================================================================

import os
from pathlib import Path


# ---- Config shortcuts ------------------------------------------------------
ANA_CFG        = config["analysis"]
ANA_CFG_STATS  = ANA_CFG["stats"]
ANA_CFG_BS     = ANA_CFG_STATS["bootstrap"]
ANA_CFG_WX     = ANA_CFG_STATS["wilcoxon"]
ANA_CFG_KW     = ANA_CFG_STATS["kruskal_wallis"]
ANA_CFG_SG     = ANA_CFG["subgroup_by_sf"]
ANA_CFG_FIG    = ANA_CFG["figures"]
ANA_CFG_MS     = ANA_CFG["manuscript_snippets"]
ANA_CFG_RS     = ANA_CFG["resources"]


# ---- Public targets --------------------------------------------------------
def stage6_targets():
    """Files that satisfy the `stage6` alias / `rule all`.

    Ordered so the verdict sentinel is last -- Snakemake will refuse to
    close the stage until every table + figure + snippet exists AND the
    invariants gate emits PASS.
    """
    v = config["conoserver"]["version"]
    base = f"results/06_analysis/{v}"
    return [
        # tables ------------------------------------------------------------
        f"{base}/tables/table1_cif_per_assembler.tsv",
        f"{base}/tables/table_wilcoxon_pairwise.tsv",
        f"{base}/tables/table_kruskal_wallis.tsv",
        f"{base}/tables/table_marginals_by_strategy_assembler.tsv",
        f"{base}/tables/table_subgroup_by_superfamily.tsv",
        # figures (6 x png + pdf = 12) --------------------------------------
        *[f"{base}/figures/{name}.{ext}"
          for name in ("Fig02_precision_vs_sensitivity",
                       "FigF1_by_superfamily",
                       "FigCIF_per_assembler",
                       "Fig_three_way_stack",
                       "Fig_leakage_distribution",
                       "Fig06_grimm_flag_heatmap")
          for ext in ANA_CFG_FIG["formats"]],
        # manuscript snippets -----------------------------------------------
        f"{base}/manuscript_snippets/data_availability.md",
        f"{base}/manuscript_snippets/availability_and_requirements.md",
        # qc + verdict ------------------------------------------------------
        f"{base}/qc/analysis_invariants.txt",
        f"{base}/qc/analysis_verdict.ok",
    ]


def _fig_paths(v):
    """Return a dict of dicts: figure_key -> {png, pdf} for figures_from_manifest."""
    base = f"results/06_analysis/{v}/figures"
    return {
        "fig02":   dict(png=f"{base}/Fig02_precision_vs_sensitivity.png",
                        pdf=f"{base}/Fig02_precision_vs_sensitivity.pdf"),
        "figf1":   dict(png=f"{base}/FigF1_by_superfamily.png",
                        pdf=f"{base}/FigF1_by_superfamily.pdf"),
        "figcif":  dict(png=f"{base}/FigCIF_per_assembler.png",
                        pdf=f"{base}/FigCIF_per_assembler.pdf"),
        "figtw":   dict(png=f"{base}/Fig_three_way_stack.png",
                        pdf=f"{base}/Fig_three_way_stack.pdf"),
        "figleak": dict(png=f"{base}/Fig_leakage_distribution.png",
                        pdf=f"{base}/Fig_leakage_distribution.pdf"),
        "fig06":   dict(png=f"{base}/Fig06_grimm_flag_heatmap.png",
                        pdf=f"{base}/Fig06_grimm_flag_heatmap.pdf"),
    }


# =============================================================================
# LOCALRULE 0 -- capture immutable sha256 of Stage 5 handoff
# =============================================================================
rule stage6_capture_stage5_sha256:
    """Snapshot the Stage 5 accuracy_manifest checksum for invariant I08.

    Same pattern as stage5_capture_stage4_sha256. Freezing the checksum
    at the start of Stage 6 lets the gate detect any mid-run mutation
    of the handoff (which would silently invalidate every downstream
    table + figure).
    """
    input:
        manifest = "results/05_accuracy/{version}/accuracy_manifest.tsv",
    output:
        sha = "results/06_analysis/{version}/inputs/accuracy_manifest.tsv.sha256",
    log:
        "logs/06_analysis/{version}/capture_stage5_sha256.log",
    shell:
        r"""
        mkdir -p $(dirname {output.sha}) $(dirname {log})
        {{
          echo "== stage6_capture_stage5_sha256 =="
          date -u +'%Y-%m-%dT%H:%M:%SZ'
          sha256sum {input.manifest}
        }} > {log} 2>&1
        sha256sum {input.manifest} > {output.sha}
        """


# =============================================================================
# RULE 1 -- Table 1: bootstrap CI + median CIF per assembler
# =============================================================================
rule stage6_stats_bootstrap_ci:
    input:
        accuracy_manifest = "results/05_accuracy/{version}/accuracy_manifest.tsv",
    output:
        table1 = "results/06_analysis/{version}/tables/table1_cif_per_assembler.tsv",
        sha256 = "results/06_analysis/{version}/tables/table1_cif_per_assembler.tsv.sha256",
    params:
        R       = ANA_CFG_BS["R"],
        ci_conf = ANA_CFG_BS["ci_conf"],
        seed    = ANA_CFG_BS["seed"],
    log:
        "logs/06_analysis/{version}/stats_bootstrap_ci.log",
    threads: ANA_CFG_RS["r_threads"]
    resources:
        mem_mb  = ANA_CFG_RS["r_mem_mb"],
        runtime = 15,
    conda:
        "../envs/r_analysis.yaml"
    script:
        "../scripts/stats_bootstrap_ci.R"


# =============================================================================
# RULE 2 -- Wilcoxon pairwise + Kruskal-Wallis (+ Dunn post-hoc)
# =============================================================================
rule stage6_stats_wilcoxon_kruskal:
    input:
        accuracy_manifest = "results/05_accuracy/{version}/accuracy_manifest.tsv",
    output:
        wilcoxon        = "results/06_analysis/{version}/tables/table_wilcoxon_pairwise.tsv",
        kruskal         = "results/06_analysis/{version}/tables/table_kruskal_wallis.tsv",
        sha256_wilcoxon = "results/06_analysis/{version}/tables/table_wilcoxon_pairwise.tsv.sha256",
        sha256_kruskal  = "results/06_analysis/{version}/tables/table_kruskal_wallis.tsv.sha256",
    params:
        pairs                = ANA_CFG_WX["pairs"],
        p_adjust_method      = ANA_CFG_WX["p_adjust_method"],
        kw_posthoc           = ANA_CFG_KW["posthoc"],
        kw_posthoc_p_adjust  = ANA_CFG_KW["posthoc_p_adjust"],
    log:
        "logs/06_analysis/{version}/stats_wilcoxon_kruskal.log",
    threads: ANA_CFG_RS["r_threads"]
    resources:
        mem_mb  = ANA_CFG_RS["r_mem_mb"],
        runtime = 15,
    conda:
        "../envs/r_analysis.yaml"
    script:
        "../scripts/stats_wilcoxon_kruskal.R"


# =============================================================================
# RULE 3 -- publication tables: marginals reformat + S1 subgroup by SF
# =============================================================================
rule stage6_tables_publication:
    input:
        strategy_summary   = "results/05_accuracy/{version}/strategy_summary.tsv",
        accuracy_manifest  = "results/05_accuracy/{version}/accuracy_manifest.tsv",
    output:
        marginals     = "results/06_analysis/{version}/tables/table_marginals_by_strategy_assembler.tsv",
        subgroup      = "results/06_analysis/{version}/tables/table_subgroup_by_superfamily.tsv",
        sha_marginals = "results/06_analysis/{version}/tables/table_marginals_by_strategy_assembler.tsv.sha256",
        sha_subgroup  = "results/06_analysis/{version}/tables/table_subgroup_by_superfamily.tsv.sha256",
    params:
        min_folds = ANA_CFG_SG["min_folds"],
    log:
        "logs/06_analysis/{version}/tables_publication.log",
    threads: ANA_CFG_RS["py_threads"]
    resources:
        mem_mb  = ANA_CFG_RS["py_mem_mb"],
        runtime = 10,
    conda:
        "../envs/python_analysis.yaml"
    script:
        "../scripts/tables_publication.py"


# =============================================================================
# RULE 4 -- 6 figures x 2 formats = 12 files, all in one shot
# =============================================================================
rule stage6_figures_from_manifest:
    input:
        accuracy_manifest = "results/05_accuracy/{version}/accuracy_manifest.tsv",
        strategy_summary  = "results/05_accuracy/{version}/strategy_summary.tsv",
        leakage_summary   = "results/05_accuracy/{version}/leakage_summary.tsv",
    output:
        # Named outputs keyed to `out_paths` in figures_from_manifest.R
        fig02_png   = "results/06_analysis/{version}/figures/Fig02_precision_vs_sensitivity.png",
        fig02_pdf   = "results/06_analysis/{version}/figures/Fig02_precision_vs_sensitivity.pdf",
        figf1_png   = "results/06_analysis/{version}/figures/FigF1_by_superfamily.png",
        figf1_pdf   = "results/06_analysis/{version}/figures/FigF1_by_superfamily.pdf",
        figcif_png  = "results/06_analysis/{version}/figures/FigCIF_per_assembler.png",
        figcif_pdf  = "results/06_analysis/{version}/figures/FigCIF_per_assembler.pdf",
        figtw_png   = "results/06_analysis/{version}/figures/Fig_three_way_stack.png",
        figtw_pdf   = "results/06_analysis/{version}/figures/Fig_three_way_stack.pdf",
        figleak_png = "results/06_analysis/{version}/figures/Fig_leakage_distribution.png",
        figleak_pdf = "results/06_analysis/{version}/figures/Fig_leakage_distribution.pdf",
        fig06_png   = "results/06_analysis/{version}/figures/Fig06_grimm_flag_heatmap.png",
        fig06_pdf   = "results/06_analysis/{version}/figures/Fig06_grimm_flag_heatmap.pdf",
    params:
        dpi = ANA_CFG_FIG["dpi"],
    log:
        "logs/06_analysis/{version}/figures_from_manifest.log",
    threads: ANA_CFG_RS["r_threads"]
    resources:
        mem_mb  = ANA_CFG_RS["r_mem_mb"],
        runtime = 20,
    conda:
        "../envs/r_analysis.yaml"
    script:
        "../scripts/figures_from_manifest.R"


# =============================================================================
# RULE 5 -- manuscript snippets (data_availability + availability_and_requirements)
# =============================================================================
rule stage6_manuscript_snippets:
    input:
        # sha256 sources so a mid-run mutation of any lineage manifest
        # forces this rule to re-fire and produces a fresh snippet.
        assembly_manifest_sha256 = "results/05_accuracy/{version}/inputs/assembly_manifest.tsv.sha256",
        accuracy_manifest_sha256 = "results/06_analysis/{version}/inputs/accuracy_manifest.tsv.sha256",
        strategy_summary_sha256  = "results/05_accuracy/{version}/strategy_summary.tsv.sha256",
        leakage_summary_sha256   = "results/05_accuracy/{version}/leakage_summary.tsv.sha256",
    output:
        data_availability = "results/06_analysis/{version}/manuscript_snippets/data_availability.md",
        availability      = "results/06_analysis/{version}/manuscript_snippets/availability_and_requirements.md",
    log:
        "logs/06_analysis/{version}/manuscript_snippets.log",
    threads: ANA_CFG_RS["py_threads"]
    resources:
        mem_mb  = ANA_CFG_RS["py_mem_mb"],
        runtime = 5,
    conda:
        "../envs/python_analysis.yaml"
    script:
        "../scripts/manuscript_data_availability.py"


# =============================================================================
# LOCALRULE 6 -- invariants gate. Always rc=0; verdict in report header.
# =============================================================================
rule stage6_check_analysis_invariants:
    input:
        # tables
        table1     = "results/06_analysis/{version}/tables/table1_cif_per_assembler.tsv",
        marginals  = "results/06_analysis/{version}/tables/table_marginals_by_strategy_assembler.tsv",
        wilcoxon   = "results/06_analysis/{version}/tables/table_wilcoxon_pairwise.tsv",
        kruskal    = "results/06_analysis/{version}/tables/table_kruskal_wallis.tsv",
        subgroup   = "results/06_analysis/{version}/tables/table_subgroup_by_superfamily.tsv",
        # 12 figure files
        figures = lambda w: [p for f in _fig_paths(w.version).values()
                                for p in (f["png"], f["pdf"])],
        # manuscript snippets
        data_availability = "results/06_analysis/{version}/manuscript_snippets/data_availability.md",
        availability      = "results/06_analysis/{version}/manuscript_snippets/availability_and_requirements.md",
        # lineage
        stage5_accuracy_manifest = "results/05_accuracy/{version}/accuracy_manifest.tsv",
        stage5_accuracy_sha256   = "results/06_analysis/{version}/inputs/accuracy_manifest.tsv.sha256",
    output:
        report = "results/06_analysis/{version}/qc/analysis_invariants.txt",
    params:
        expected_marginals_rows = 16,     # base 9 + 3 asm-marg + 3 strat-marg + 1 grand-pool
        expected_wilcoxon_rows  = lambda w: len(ANA_CFG_WX["pairs"]) * 3,
    log:
        "logs/06_analysis/{version}/check_analysis_invariants.log",
    threads: 1
    resources:
        mem_mb  = 512,
        runtime = 5,
    conda:
        "../envs/python_analysis.yaml"
    script:
        "../scripts/qc_analysis_invariants.py"


# =============================================================================
# LOCALRULE 7 -- verdict gate. Halts on FAIL; report survives.
# =============================================================================
rule stage6_verdict_gate:
    """Read the invariants report and halt on FAIL.

    Same pattern as Stage 5 (see snakemake_script_gotchas item 5): split
    from the QC emitter so the report survives a FAIL verdict. On PASS,
    touches the sentinel; on FAIL, exits 1 without any output.
    """
    input:
        report = "results/06_analysis/{version}/qc/analysis_invariants.txt",
    output:
        ok = "results/06_analysis/{version}/qc/analysis_verdict.ok",
    log:
        "logs/06_analysis/{version}/verdict_gate.log",
    shell:
        r"""
        mkdir -p $(dirname {log}) $(dirname {output.ok})
        if grep -qE '^# verdict: PASS' {input.report}; then
            touch {output.ok}
            {{
              echo "== stage6_verdict_gate =="
              date -u +'%Y-%m-%dT%H:%M:%SZ'
              echo "PASS  Stage 6 CLOSED"
              echo "report: {input.report}"
            }} > {log}
        else
            {{
              echo "== stage6_verdict_gate =="
              date -u +'%Y-%m-%dT%H:%M:%SZ'
              echo "FAIL  Stage 6 blocked"
              echo "report: {input.report}"
              echo "-- failing checks --"
              grep -E '^FAIL' {input.report} || true
            }} > {log}
            cat {log} >&2
            exit 1
        fi
        """
