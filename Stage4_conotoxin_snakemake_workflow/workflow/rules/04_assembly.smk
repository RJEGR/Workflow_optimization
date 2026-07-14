# =============================================================================
# 04_assembly.smk  -  Stage 4: De novo assembly + TransRate scoring
# Owner: Agent 4 (Assembly & Quality)
# Snakemake >= 9.0
# =============================================================================
# INPUT contract (from Stage 3):
#   results/03_simulation/{version}/simulation_manifest.tsv
#     columns (20; see stage3_manifest_schema): reads_r1, reads_r2, train_ref,
#     test_nuc[via strategy path], held_out_label, ...
#
# OUTPUT contract (to Stage 5):
#   results/04_assembly/{version}/assembly_manifest.tsv (25 cols)
#   results/04_assembly/{version}/qc/assembly_invariants.txt
#
# ARCHITECTURE:
#   1. A single Snakemake `checkpoint` reads simulation_manifest.tsv and emits
#      an assembly_index.tsv listing every (strategy, fold_id, coverage,
#      assembler) job. Enabled assemblers are read from config.
#   2. Per-assembler rules (assemble_trinity, assemble_rnaspades, assemble_rnabloom)
#      each run their tool's canonical CLI on the fold's R1/R2 pair. All three
#      write a canonicalised `contigs.fasta` and a per-run summary TSV.
#   3. `transrate_score` runs TransRate in mode `both` per (assembly, fold) —
#      reference metric against test_nuc.fasta AND read metric against R1/R2.
#      Produces contigs.csv / assemblies.csv / *.blast.
#   4. `build_assembly_manifest` joins the assembly_index with per-run
#      summaries + TransRate outputs.
#   5. `check_assembly_invariants` enforces the Stage 4 gate (non-empty
#      contigs; per-config min_contigs_per_assembly).
#
# TARGET PLATFORM: Apple M4 + 16 GB unified memory. All tools via
# workflow/envs/*.yaml conda envs. NO SLURM, NO containers, NO module load.
# =============================================================================

import csv
import os
from pathlib import Path

# ---- Helpers ---------------------------------------------------------------
ASM_CFG    = config["assembly"]
ASM_CFG_A  = ASM_CFG["assemblers"]
ASM_CFG_TR = ASM_CFG["transrate"]
ASM_CFG_IV = ASM_CFG["invariants"]


def enabled_assemblers():
    """Return a list of assembler keys with `enabled: true` in config."""
    return [k for k, v in ASM_CFG_A.items() if v.get("enabled", False)]


def stage4_targets():
    """Files activated by Stage 4 (consumed by `rule all` and CI)."""
    version = config["conoserver"]["version"]
    return [
        f"results/04_assembly/{version}/assembly_manifest.tsv",
        f"results/04_assembly/{version}/qc/assembly_invariants.txt",
    ]


def stage4_smoke_targets():
    """Minimal smoke-test target: S0-Fold01 at canonical coverage for every
    enabled assembler. Runs each assembler + TransRate `both`, but stops before
    the full-DAG aggregator + invariants gate.
    """
    version = config["conoserver"]["version"]
    cov     = config["simulation"]["coverage"]["canonical"]
    outs = []
    for asm in enabled_assemblers():
        prefix = (f"results/04_assembly/{version}/s0_vfold_random/Fold01/"
                  f"cov{cov}/{asm}")
        outs += [
            f"{prefix}/contigs.fasta",
            f"{prefix}/run.summary.tsv",
            f"{prefix}/transrate/contigs.csv",
            f"{prefix}/transrate/assemblies.csv",
            f"{prefix}/transrate/run.summary.tsv",
        ]
    return outs


def _read_asm_index(index_path):
    with open(index_path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


# =============================================================================
# CHECKPOINT: enumerate every (strategy, fold_id, coverage, assembler) job
# =============================================================================
checkpoint stage4_assembly_index:
    """Read simulation_manifest.tsv and expand to per-assembler jobs.

    Columns of assembly_index.tsv:
        strategy fold_id fold_index held_out_label coverage
        assembler reads_r1 reads_r2 test_nuc train_ref is_baseline notes
    """
    input:
        sim_manifest = "results/03_simulation/{version}/simulation_manifest.tsv",
    output:
        index = "results/04_assembly/{version}/assembly_index.tsv",
    params:
        assemblers = enabled_assemblers(),
    log:
        "logs/04_assembly/{version}/assembly_index.log",
    threads: 1
    conda:
        "../envs/simulation.yaml"    # reuse — only pandas/pyyaml needed here
    script:
        "../scripts/15_build_assembly_index.py"


# =============================================================================
# PER-ASSEMBLER RULES — one Snakemake rule per tool
# =============================================================================
rule assemble_trinity:
    input:
        r1 = "results/03_simulation/{version}/{strategy}/{fold_id}/cov{coverage}/reads/{fold_id}_R1.fq.gz",
        r2 = "results/03_simulation/{version}/{strategy}/{fold_id}/cov{coverage}/reads/{fold_id}_R2.fq.gz",
    output:
        contigs = "results/04_assembly/{version}/{strategy}/{fold_id}/cov{coverage}/trinity/contigs.fasta",
        summary = "results/04_assembly/{version}/{strategy}/{fold_id}/cov{coverage}/trinity/run.summary.tsv",
    params:
        max_memory_gb   = ASM_CFG_A["trinity"]["max_memory_gb"],
        docker_image    = ASM_CFG_A["trinity"]["docker_image"],
        docker_platform = ASM_CFG_A["trinity"]["docker_platform"],
    log:
        "logs/04_assembly/{version}/{strategy}/{fold_id}/cov{coverage}/trinity.log",
    threads: ASM_CFG_A["trinity"]["threads"]
    resources:
        mem_mb  = lambda w: ASM_CFG_A["trinity"]["max_memory_gb"] * 1024,
        runtime = 720,
    conda:
        "../envs/assembly_trinity.yaml"
    script:
        "../scripts/16_run_trinity.sh"


rule assemble_rnaspades:
    input:
        r1 = "results/03_simulation/{version}/{strategy}/{fold_id}/cov{coverage}/reads/{fold_id}_R1.fq.gz",
        r2 = "results/03_simulation/{version}/{strategy}/{fold_id}/cov{coverage}/reads/{fold_id}_R2.fq.gz",
    output:
        contigs = "results/04_assembly/{version}/{strategy}/{fold_id}/cov{coverage}/rnaspades/contigs.fasta",
        summary = "results/04_assembly/{version}/{strategy}/{fold_id}/cov{coverage}/rnaspades/run.summary.tsv",
    params:
        max_memory_gb = ASM_CFG_A["rnaspades"]["max_memory_gb"],
    log:
        "logs/04_assembly/{version}/{strategy}/{fold_id}/cov{coverage}/rnaspades.log",
    threads: ASM_CFG_A["rnaspades"]["threads"]
    resources:
        mem_mb  = lambda w: ASM_CFG_A["rnaspades"]["max_memory_gb"] * 1024,
        runtime = 240,
    conda:
        "../envs/assembly_rnaspades.yaml"
    script:
        "../scripts/17_run_rnaspades.sh"


rule assemble_rnabloom:
    input:
        r1 = "results/03_simulation/{version}/{strategy}/{fold_id}/cov{coverage}/reads/{fold_id}_R1.fq.gz",
        r2 = "results/03_simulation/{version}/{strategy}/{fold_id}/cov{coverage}/reads/{fold_id}_R2.fq.gz",
    output:
        contigs = "results/04_assembly/{version}/{strategy}/{fold_id}/cov{coverage}/rnabloom/contigs.fasta",
        summary = "results/04_assembly/{version}/{strategy}/{fold_id}/cov{coverage}/rnabloom/run.summary.tsv",
    params:
        max_memory_gb = ASM_CFG_A["rnabloom"]["max_memory_gb"],
    log:
        "logs/04_assembly/{version}/{strategy}/{fold_id}/cov{coverage}/rnabloom.log",
    threads: ASM_CFG_A["rnabloom"]["threads"]
    resources:
        mem_mb  = lambda w: ASM_CFG_A["rnabloom"]["max_memory_gb"] * 1024,
        runtime = 120,
    conda:
        "../envs/assembly_rnabloom.yaml"
    script:
        "../scripts/18_run_rnabloom.sh"


# =============================================================================
# TransRate scoring — mode 'both'
# =============================================================================
rule transrate_score:
    """Reference + reads metrics in one TransRate pass per (assembly, fold).

    TransRate is invoked via `docker run` from inside 19_transrate_score.sh —
    the Bioconda package was dropped and the arnaudmeng fork lives on Docker
    Hub. The `conda:` env here still exists for auxiliary helpers (pigz, seqkit,
    pandas) used by the wrapper before/after the docker call.
    """
    input:
        contigs  = "results/04_assembly/{version}/{strategy}/{fold_id}/cov{coverage}/{assembler}/contigs.fasta",
        r1       = "results/03_simulation/{version}/{strategy}/{fold_id}/cov{coverage}/reads/{fold_id}_R1.fq.gz",
        r2       = "results/03_simulation/{version}/{strategy}/{fold_id}/cov{coverage}/reads/{fold_id}_R2.fq.gz",
        test_nuc = "results/02_sampling/{version}/{strategy}/splits/{fold_id}/test_nuc.fasta",
    output:
        contigs_csv    = "results/04_assembly/{version}/{strategy}/{fold_id}/cov{coverage}/{assembler}/transrate/contigs.csv",
        assemblies_csv = "results/04_assembly/{version}/{strategy}/{fold_id}/cov{coverage}/{assembler}/transrate/assemblies.csv",
        summary        = "results/04_assembly/{version}/{strategy}/{fold_id}/cov{coverage}/{assembler}/transrate/run.summary.tsv",
    params:
        mode            = ASM_CFG_TR["mode"],
        sanitize_reads  = ASM_CFG_TR["sanitize_reads"],
        docker_image    = ASM_CFG_TR["docker_image"],
        docker_platform = ASM_CFG_TR["docker_platform"],
    log:
        "logs/04_assembly/{version}/{strategy}/{fold_id}/cov{coverage}/{assembler}_transrate.log",
    threads: ASM_CFG_TR["threads"]
    resources:
        mem_mb  = ASM_CFG_TR["mem_mb"],
        runtime = 360,
    conda:
        "../envs/transrate.yaml"
    script:
        "../scripts/19_transrate_score.sh"


# =============================================================================
# AGGREGATION: pool all TransRate outputs into the unified assembly_manifest
# =============================================================================
def _all_assembly_outputs(wildcards):
    """Expand to every contigs.fasta + assemblies.csv the DAG needs."""
    idx_path = checkpoints.stage4_assembly_index.get(version=wildcards.version).output.index
    outs = []
    for row in _read_asm_index(idx_path):
        prefix = (
            f"results/04_assembly/{wildcards.version}/{row['strategy']}/"
            f"{row['fold_id']}/cov{row['coverage']}/{row['assembler']}"
        )
        outs.append(f"{prefix}/contigs.fasta")
        outs.append(f"{prefix}/run.summary.tsv")
        outs.append(f"{prefix}/transrate/assemblies.csv")
        outs.append(f"{prefix}/transrate/run.summary.tsv")
    return outs


rule build_assembly_manifest:
    """Join assembly_index.tsv with per-run summaries + TransRate outputs."""
    input:
        _asmjobs = _all_assembly_outputs,
        index    = "results/04_assembly/{version}/assembly_index.tsv",
    output:
        manifest = "results/04_assembly/{version}/assembly_manifest.tsv",
    log:
        "logs/04_assembly/{version}/build_manifest.log",
    threads: 1
    conda:
        "../envs/simulation.yaml"
    script:
        "../scripts/20_build_assembly_manifest.py"


# =============================================================================
# INVARIANTS: mandatory gate before Stage 5
# =============================================================================
rule check_assembly_invariants:
    """Enforce Stage-4 invariants over the emitted assemblies and manifest.

    (a) every manifest row has a matching contigs.fasta on disk;
    (b) contigs.fasta is non-empty (if config.assembly.invariants.require_non_empty_contigs);
    (c) n_contigs >= min_contigs_per_assembly;
    (d) TransRate contigs.csv present and non-empty for every row.
    """
    input:
        manifest = "results/04_assembly/{version}/assembly_manifest.tsv",
    output:
        report = "results/04_assembly/{version}/qc/assembly_invariants.txt",
    params:
        require_non_empty       = ASM_CFG_IV["require_non_empty_contigs"],
        min_contigs_per_assembly = ASM_CFG_IV["min_contigs_per_assembly"],
    log:
        "logs/04_assembly/{version}/invariants.log",
    threads: 1
    conda:
        "../envs/simulation.yaml"
    script:
        "../scripts/21_check_assembly_invariants.py"
