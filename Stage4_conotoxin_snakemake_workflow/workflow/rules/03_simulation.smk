# =============================================================================
# 03_simulation.smk  -  Stage 3: NGS read simulation with ART (Illumina)
# Owner: Agent 3 (Genomic Simulation & NGS)
# Snakemake >= 9.0
# =============================================================================
# INPUT contract (from Stage 2):
#   results/02_sampling/{version}/{strategy}/sampling_manifest.tsv
#     columns: strategy fold_id fold_index held_out_label seed n_train n_test
#              train_nuc train_prot test_nuc test_prot is_baseline notes
#
# OUTPUT contract (to Stage 4):
#   results/03_simulation/{version}/simulation_manifest.tsv
#     columns (18):
#       strategy fold_id fold_index held_out_label sampling_seed
#       coverage art_seed art_profile read_length fragment_mean fragment_sd
#       n_test_seqs n_reads_expected reads_r1 reads_r2 train_ref
#       is_baseline notes
#   results/03_simulation/{version}/qc/simulation_invariants.txt
#   results/03_simulation/{version}/qc/multiqc_report.html
#
# ARCHITECTURE:
#   1. A single Snakemake `checkpoint` reads all Stage 2 manifests and emits a
#      normalised `sim_index.tsv`. This decouples the DAG from the concrete
#      fold_ids (which are data-dependent for S1/S3).
#   2. Rule `simulate_reads` runs one ART invocation per (strategy, fold_id,
#      coverage) triple. Coverage is fixed at `canonical` for the main DAG;
#      the OPT-IN titration sub-workflow sweeps it over `titration.coverages`.
#   3. Aggregation rule pools all simulated pairs into the unified manifest.
#   4. Invariants rule enforces Q4 checks; FastQC + MultiQC produce the gate.
# =============================================================================

import csv
import os
from pathlib import Path

# ---- Helpers ---------------------------------------------------------------
S0_ENABLED = config["sampling"]["s0_vfold"]["enabled"]
S1_ENABLED = config["sampling"]["s1_loso"]["enabled"]
S3_ENABLED = config["sampling"]["s3_nri"]["enabled"]

SIM_CFG           = config["simulation"]
SIM_CANONICAL_COV = SIM_CFG["coverage"]["canonical"]
SIM_TITRATION     = SIM_CFG["titration"]
SIM_SEED_BASE     = SIM_CFG["seed"]["base"]
SIM_SEED_OFFSET   = SIM_CFG["seed"]["strategy_offset"]


def enabled_strategies():
    """Return the list of Stage-2 strategies switched on in config."""
    out = []
    if S0_ENABLED: out.append("s0_vfold_random")
    if S1_ENABLED: out.append("s1_loso")
    if S3_ENABLED: out.append("s3_nri")
    return out


def canonical_coverages(strategy):
    """Coverages to simulate for `strategy` under the CANONICAL DAG.

    The canonical DAG always runs at PE{canonical}x (typically 200x). The
    titration sub-workflow (opt-in) sweeps the full vector, but only for the
    strategies listed under config.simulation.titration.strategies.
    """
    covs = [SIM_CANONICAL_COV]
    if SIM_TITRATION["enabled"] and strategy in SIM_TITRATION["strategies"]:
        covs = sorted(set(SIM_TITRATION["coverages"]) | {SIM_CANONICAL_COV})
    return covs


def art_seed_for(strategy, fold_index, coverage):
    """Deterministic ART seed per (strategy, fold, coverage) triplet.

    Formula (Ronda 3, Q2 refined):
        art_seed = base + strategy_offset[strategy] + fold_index + coverage
    Prevents error-string collisions across strategies (fold 1 of S0 and
    fold 1 of S1 at the same coverage would otherwise share a seed).
    """
    return int(SIM_SEED_BASE + SIM_SEED_OFFSET[strategy] + int(fold_index) + int(coverage))


def stage3_targets():
    """Files activated by Stage 3 (consumed by `rule all` and CI)."""
    version = config["conoserver"]["version"]
    return [
        f"results/03_simulation/{version}/simulation_manifest.tsv",
        f"results/03_simulation/{version}/qc/simulation_invariants.txt",
        f"results/03_simulation/{version}/qc/multiqc_report.html",
    ]


def stage3_smoke_targets():
    """Minimal smoke-test target: only S0-Fold01 at the canonical coverage.

    Invoked via `snakemake -n --cores 1 -s workflow/Snakefile stage3_smoke`.
    Verifies the whole per-job pipeline (ART -> pigz -> summary) without
    fanning out to the ~35 folds of the full canonical DAG.
    """
    version = config["conoserver"]["version"]
    cov     = config["simulation"]["coverage"]["canonical"]
    return [
        f"results/03_simulation/{version}/s0_vfold_random/Fold01/cov{cov}/reads/Fold01_R1.fq.gz",
        f"results/03_simulation/{version}/s0_vfold_random/Fold01/cov{cov}/reads/Fold01_R2.fq.gz",
        f"results/03_simulation/{version}/s0_vfold_random/Fold01/cov{cov}/art_run.summary.tsv",
    ]


def _read_sim_index(index_path):
    """Read the sim_index.tsv emitted by checkpoint `stage3_sim_index`.

    Returns a list of dicts, one per (strategy, fold_id, coverage) triple.
    Only called from rule input functions that already trigger the checkpoint.
    """
    with open(index_path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


# =============================================================================
# CHECKPOINT: read Stage-2 manifests and emit a normalised per-fold index
# =============================================================================
checkpoint stage3_sim_index:
    """Materialise the (strategy, fold_id, coverage) universe.

    Input: whichever Stage-2 manifests are enabled.
    Output: a flat sim_index.tsv listing every simulation job to run.

    Columns of sim_index.tsv:
        strategy fold_id fold_index held_out_label sampling_seed
        n_test coverage train_ref test_nuc reads_dir is_baseline notes
    """
    input:
        s0 = (f"results/02_sampling/{{version}}/s0_vfold_random/sampling_manifest.tsv"
              if S0_ENABLED else []),
        s1 = (f"results/02_sampling/{{version}}/s1_loso/sampling_manifest.tsv"
              if S1_ENABLED else []),
        s3 = (f"results/02_sampling/{{version}}/s3_nri/sampling_manifest.tsv"
              if S3_ENABLED else []),
    output:
        index = "results/03_simulation/{version}/sim_index.tsv",
    params:
        canonical_cov = SIM_CANONICAL_COV,
        titration_on  = SIM_TITRATION["enabled"],
        titration_cov = SIM_TITRATION["coverages"],
        titration_str = SIM_TITRATION["strategies"],
    log:
        "logs/03_simulation/{version}/sim_index.log",
    threads: 1
    conda:
        "../envs/simulation.yaml"
    script:
        "../scripts/10_build_sim_index.py"


# =============================================================================
# PER-JOB SIMULATION: one art_illumina invocation
# =============================================================================
rule simulate_reads:
    """Simulate PE reads with ART for a single (strategy, fold_id, coverage).

    The test FASTA path is resolved dynamically from the Stage-2 manifest via
    the checkpoint above. The `art_seed` is deterministically derived so a
    re-run of this rule produces bit-identical reads.
    """
    input:
        test_nuc = "results/02_sampling/{version}/{strategy}/splits/{fold_id}/test_nuc.fasta",
    output:
        r1 = "results/03_simulation/{version}/{strategy}/{fold_id}/cov{coverage}/reads/{fold_id}_R1.fq.gz",
        r2 = "results/03_simulation/{version}/{strategy}/{fold_id}/cov{coverage}/reads/{fold_id}_R2.fq.gz",
        summary = "results/03_simulation/{version}/{strategy}/{fold_id}/cov{coverage}/art_run.summary.tsv",
    params:
        seq_sys        = SIM_CFG["art"]["seq_sys"],
        read_length    = SIM_CFG["art"]["read_length"],
        mean_frag      = SIM_CFG["art"]["mean_fragment"],
        sd_frag        = SIM_CFG["art"]["sd_fragment"],
        ir1            = SIM_CFG["art"]["insertion_rate_r1"],
        ir2            = SIM_CFG["art"]["insertion_rate_r2"],
        dr1            = SIM_CFG["art"]["deletion_rate_r1"],
        dr2            = SIM_CFG["art"]["deletion_rate_r2"],
        mask_n         = SIM_CFG["art"]["mask_n_freq"],
        no_aln         = SIM_CFG["art"]["no_aln"],
        emit_sam       = SIM_CFG["art"]["emit_sam"],
        art_seed       = lambda w: art_seed_for(w.strategy, _fold_index_of(w), int(w.coverage)),
        # Downstream aggregation reads these from art_run.summary.tsv, keeping
        # them out of the rule's Python namespace at DAG-build time.
    log:
        "logs/03_simulation/{version}/{strategy}/{fold_id}/cov{coverage}.log",
    threads: 1
    resources:
        mem_mb  = 4096,
        runtime = 60,
    conda:
        "../envs/simulation.yaml"
    script:
        "../scripts/11_simulate_reads.sh"


def _fold_index_of(w):
    """Look up the fold_index from the Stage-2 manifest for a given fold_id.

    The seed formula needs `fold_index` (an integer), but the wildcard system
    carries `fold_id` (a string). We resolve one to the other via the manifest.
    """
    manifest_path = f"results/02_sampling/{w.version}/{w.strategy}/sampling_manifest.tsv"
    with open(manifest_path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["fold_id"] == w.fold_id:
                return int(row["fold_index"])
    raise ValueError(f"fold_id {w.fold_id!r} not found in {manifest_path}")


# =============================================================================
# AGGREGATION: pool all simulated pairs into the unified manifest
# =============================================================================
def _all_simulation_outputs(wildcards):
    """Expand to every R1/R2 file the DAG needs to produce.

    Consumes the checkpoint output; Snakemake re-evaluates this function once
    the checkpoint has run and sim_index.tsv exists on disk.
    """
    idx_path = checkpoints.stage3_sim_index.get(version=wildcards.version).output.index
    outs = []
    for row in _read_sim_index(idx_path):
        outs.append(
            f"results/03_simulation/{wildcards.version}/{row['strategy']}/"
            f"{row['fold_id']}/cov{row['coverage']}/reads/{row['fold_id']}_R1.fq.gz"
        )
        outs.append(
            f"results/03_simulation/{wildcards.version}/{row['strategy']}/"
            f"{row['fold_id']}/cov{row['coverage']}/reads/{row['fold_id']}_R2.fq.gz"
        )
        outs.append(
            f"results/03_simulation/{wildcards.version}/{row['strategy']}/"
            f"{row['fold_id']}/cov{row['coverage']}/art_run.summary.tsv"
        )
    return outs


rule build_simulation_manifest:
    """Join sim_index.tsv with per-run summaries to emit simulation_manifest.tsv."""
    input:
        # Trigger every per-job rule; forces evaluation of the checkpoint.
        _simjobs = _all_simulation_outputs,
        index    = "results/03_simulation/{version}/sim_index.tsv",
    output:
        manifest = "results/03_simulation/{version}/simulation_manifest.tsv",
    log:
        "logs/03_simulation/{version}/build_manifest.log",
    threads: 1
    conda:
        "../envs/simulation.yaml"
    script:
        "../scripts/12_build_simulation_manifest.py"


# =============================================================================
# INVARIANTS (Q4): mandatory gate before Stage 4
# =============================================================================
rule check_simulation_invariants:
    """Enforce Q4 invariants over the emitted reads and the manifest.

    (a) every manifest row has a matching R1 + R2 file;
    (b) R1 read count (via Python gzip) within tolerance of n_reads_expected;
    (c) wc -l R1 == wc -l R2 (paired-end parity);
    (d) seqkit stats aggregate report.
    """
    input:
        manifest = "results/03_simulation/{version}/simulation_manifest.tsv",
    output:
        report = "results/03_simulation/{version}/qc/simulation_invariants.txt",
        stats  = "results/03_simulation/{version}/qc/read_stats.tsv",
    params:
        lower_slack_pct = SIM_CFG["invariants"]["read_count_lower_slack_pct"],
        upper_slack_pct = SIM_CFG["invariants"]["read_count_upper_slack_pct"],
    log:
        "logs/03_simulation/{version}/invariants.log",
    threads: 2
    conda:
        "../envs/simulation.yaml"
    script:
        "../scripts/13_check_simulation_invariants.py"


# =============================================================================
# FastQC + MultiQC gate
# =============================================================================
rule fastqc_per_dataset:
    """Run FastQC on each simulated R1 (R2 QC pattern is identical)."""
    input:
        r1 = "results/03_simulation/{version}/{strategy}/{fold_id}/cov{coverage}/reads/{fold_id}_R1.fq.gz",
        r2 = "results/03_simulation/{version}/{strategy}/{fold_id}/cov{coverage}/reads/{fold_id}_R2.fq.gz",
    output:
        r1_html = "results/03_simulation/{version}/qc/fastqc/{strategy}/{fold_id}/cov{coverage}/{fold_id}_R1_fastqc.html",
        r2_html = "results/03_simulation/{version}/qc/fastqc/{strategy}/{fold_id}/cov{coverage}/{fold_id}_R2_fastqc.html",
    log:
        "logs/03_simulation/{version}/fastqc/{strategy}_{fold_id}_cov{coverage}.log",
    threads: 2
    resources:
        mem_mb = 2048,
    conda:
        "../envs/simulation.yaml"
    shell:
        r"""
        outdir=$(dirname {output.r1_html})
        mkdir -p "$outdir"
        fastqc -t {threads} -o "$outdir" {input.r1} {input.r2} > {log} 2>&1
        """


def _all_fastqc_outputs(wildcards):
    idx_path = checkpoints.stage3_sim_index.get(version=wildcards.version).output.index
    outs = []
    for row in _read_sim_index(idx_path):
        base = (f"results/03_simulation/{wildcards.version}/qc/fastqc/"
                f"{row['strategy']}/{row['fold_id']}/cov{row['coverage']}/{row['fold_id']}")
        outs.append(f"{base}_R1_fastqc.html")
        outs.append(f"{base}_R2_fastqc.html")
    return outs


rule simulation_multiqc:
    """Roll up FastQC per-dataset reports into a single MultiQC HTML gate."""
    input:
        fastqc = _all_fastqc_outputs,
    output:
        html = "results/03_simulation/{version}/qc/multiqc_report.html",
    log:
        "logs/03_simulation/{version}/multiqc.log",
    threads: 1
    conda:
        "../envs/simulation.yaml"
    shell:
        r"""
        outdir=$(dirname {output.html})
        mkdir -p "$outdir"
        multiqc -f -o "$outdir" -n multiqc_report.html \
                results/03_simulation/{wildcards.version}/qc/fastqc \
                > {log} 2>&1
        """


# =============================================================================
# OPT-IN: titration sub-workflow (Figure S1 of the manuscript)
# Only wired if config.simulation.titration.enabled == true. The rules below
# depend on samtools depth files, which in turn require re-running simulate_reads
# with `-sam` on. That toggle is done via config, not here.
# =============================================================================
rule titration_depth_from_sam:
    """samtools view/sort/depth over the SAM emitted by ART during titration."""
    input:
        sam = "results/03_simulation/{version}/{strategy}/{fold_id}/cov{coverage}/reads/{fold_id}.sam",
        ref = "results/02_sampling/{version}/{strategy}/splits/{fold_id}/test_nuc.fasta",
    output:
        depth   = "results/03_simulation/{version}/titration/depth/{strategy}/{fold_id}/cov{coverage}.depth.tsv.gz",
        flagsts = "results/03_simulation/{version}/titration/depth/{strategy}/{fold_id}/cov{coverage}.flagstats.txt",
    log:
        "logs/03_simulation/{version}/titration/{strategy}_{fold_id}_cov{coverage}.log",
    threads: 2
    resources:
        mem_mb = 2048,
    conda:
        "../envs/simulation.yaml"
    shell:
        r"""
        set -euo pipefail
        tmp=$(mktemp -d)
        trap 'rm -rf "$tmp"' EXIT
        samtools view -@ {threads} -b -S {input.sam} \
            | samtools sort -@ {threads} -o "$tmp/aln.bam" -
        samtools flagstat "$tmp/aln.bam" > {output.flagsts}
        samtools depth -a --reference {input.ref} "$tmp/aln.bam" \
            | pigz -p {threads} -c > {output.depth}
        """


def _titration_depth_inputs(wildcards):
    """Return only the rows of sim_index.tsv that belong to titration jobs."""
    if not SIM_TITRATION["enabled"]:
        return []
    idx_path = checkpoints.stage3_sim_index.get(version=wildcards.version).output.index
    outs = []
    for row in _read_sim_index(idx_path):
        if row["strategy"] not in SIM_TITRATION["strategies"]:
            continue
        outs.append(
            f"results/03_simulation/{wildcards.version}/titration/depth/"
            f"{row['strategy']}/{row['fold_id']}/cov{row['coverage']}.depth.tsv.gz"
        )
    return outs


rule titration_figure_s1:
    """Reproduce Figure S1 (coverage saturation curve) from titration depth."""
    input:
        depths = _titration_depth_inputs,
        index  = "results/03_simulation/{version}/sim_index.tsv",
    output:
        pdf = "results/03_simulation/{version}/titration/figure_s1_coverage_saturation.pdf",
        tsv = "results/03_simulation/{version}/titration/titration_summary.tsv",
    log:
        "logs/03_simulation/{version}/titration_figure.log",
    threads: 2
    conda:
        "../envs/simulation.yaml"
    script:
        "../scripts/14_plot_titration_curve.R"
