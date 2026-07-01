# =============================================================================
# 02_sampling.smk  -  Stage 2: Sampling / circularity controls
# Owner: Agent 2 (Experimental Designs & ML-Leakage)
# Snakemake >= 9.0
# =============================================================================
# Three strategies feed a unified manifest schema:
#   S0  random v-fold       -> baseline (leak-positive control)
#   S1  Leave-One-SF-Out    -> Grimm Type-2 at the family level
#   S3  NRI-stratified      -> Grimm Type-2 continuous via MMseqs2 + NRI
#
# CONTRACT exposed to Stage 3 (one per enabled strategy):
#   results/02_sampling/{version}/{strategy}/sampling_manifest.tsv
#     columns:
#       strategy fold_id fold_index held_out_label seed n_train n_test
#       train_nuc train_prot test_nuc test_prot is_baseline notes
#   results/02_sampling/{version}/{strategy}/split_invariants.txt
#
# Cross-strategy verification:
#   results/02_sampling/{version}/cross_strategy_invariants.txt
# =============================================================================

# ---- Helpers ---------------------------------------------------------------
S0_ENABLED = config["sampling"]["s0_vfold"]["enabled"]
S1_ENABLED = config["sampling"]["s1_loso"]["enabled"]
S3_ENABLED = config["sampling"]["s3_nri"]["enabled"]
S3_THRESHOLDS = [f"{t:.2f}" for t in config["sampling"]["s3_nri"]["thresholds"]]


def stage2_targets():
    """Targets activated by Stage 2 (consumed by `rule all` and CI)."""
    t = []
    if S0_ENABLED:
        t += [
            f"results/02_sampling/{{version}}/s0_vfold_random/sampling_manifest.tsv",
            f"results/02_sampling/{{version}}/s0_vfold_random/split_invariants.txt",
        ]
    if S1_ENABLED:
        t += [
            f"results/02_sampling/{{version}}/s1_loso/sampling_manifest.tsv",
            f"results/02_sampling/{{version}}/s1_loso/split_invariants.txt",
            f"results/02_sampling/{{version}}/s1_loso/loso_power_diagnostics.tsv",
            f"results/02_sampling/{{version}}/s1_loso/superfamily_distribution.tsv",
        ]
    if S3_ENABLED:
        t += [
            f"results/02_sampling/{{version}}/s3_nri/sampling_manifest.tsv",
            f"results/02_sampling/{{version}}/s3_nri/split_invariants.txt",
            f"results/02_sampling/{{version}}/s3_nri/nearest_reference_identity.tsv",
        ]
    t += [f"results/02_sampling/{{version}}/cross_strategy_invariants.txt"]
    return t


# =============================================================================
# S0 - V-fold random (baseline, leak-positive control)
# =============================================================================
rule s0_vfold_random_split:
    input:
        nuc_fa  = "results/01_curation/{version}/curated_nuc.fasta",
        prot_fa = "results/01_curation/{version}/curated_prot.fasta",
        meta    = "results/01_curation/{version}/curated_metadata.tsv",
    output:
        manifest   = "results/02_sampling/{version}/s0_vfold_random/sampling_manifest.tsv",
        invariants = "results/02_sampling/{version}/s0_vfold_random/split_invariants.txt",
    params:
        v       = config["sampling"]["s0_vfold"]["v"],
        seed    = config["sampling"]["s0_vfold"]["seed"],
        out_dir = "results/02_sampling/{version}/s0_vfold_random",
    log:
        "logs/02_sampling/{version}/s0_vfold_random.log",
    threads: 2
    resources:
        mem_mb = 2000,
    conda:
        "../envs/sampling.yaml"
    script:
        "../scripts/04_s0_vfold.R"


# =============================================================================
# S1 - Leave-One-Superfamily-Out (LOSO)
# =============================================================================
rule s1_loso_split:
    input:
        nuc_fa     = "results/01_curation/{version}/curated_nuc.fasta",
        prot_fa    = "results/01_curation/{version}/curated_prot.fasta",
        meta       = "results/01_curation/{version}/curated_metadata.tsv",
        aliases    = config["sampling"]["s1_loso"]["aliases_tsv"],
    output:
        manifest    = "results/02_sampling/{version}/s1_loso/sampling_manifest.tsv",
        diagnostics = "results/02_sampling/{version}/s1_loso/loso_power_diagnostics.tsv",
        sf_dist     = "results/02_sampling/{version}/s1_loso/superfamily_distribution.tsv",
        invariants  = "results/02_sampling/{version}/s1_loso/split_invariants.txt",
    params:
        min_sf_size    = config["sampling"]["s1_loso"]["min_sf_size"],
        min_train_size = config["sampling"]["s1_loso"]["min_train_size"],
        seed           = config["sampling"]["s1_loso"]["seed"],
        out_dir        = "results/02_sampling/{version}/s1_loso",
    log:
        "logs/02_sampling/{version}/s1_loso.log",
    threads: 2
    resources:
        mem_mb = 3000,
    conda:
        "../envs/sampling.yaml"
    script:
        "../scripts/05_s1_loso.R"


# =============================================================================
# S3 - NRI-stratified hold-out (3 chained rules per threshold + 1 aggregator)
# =============================================================================
rule s3_mmseqs_cluster_per_threshold:
    """MMseqs2 nucleotide clustering at a single identity threshold."""
    input:
        nuc_fa = "results/01_curation/{version}/curated_nuc.fasta",
    output:
        clu_tsv = temp("results/02_sampling/{version}/s3_nri/_work/clu_{threshold}.tsv"),
    params:
        cov  = config["sampling"]["s3_nri"]["coverage"],
        eval = config["sampling"]["s3_nri"]["evalue"],
    log:
        "logs/02_sampling/{version}/s3_cluster_{threshold}.log",
    threads: 8
    resources:
        mem_mb = 8000,
    conda:
        "../envs/sampling.yaml"
    shell:
        # BUG-H fix (2026-06-29): --dbtype 2 = Nucleotide in MMseqs2 (verified
        # empirically against mmseqs 15.6f452 / from the error message of
        # mmseqs search). The legacy cluster_toxins_mmseqs.sh used --dbtype 1
        # which is Aminoacid - that made mmseqs cluster the nucleotide FASTA
        # using the BLOSUM62 protein substitution matrix, silently producing
        # semantically wrong clusters. We pin --dbtype 2 here so identity
        # thresholds in config.yaml reflect actual nucleotide identity.
        r"""
        set -euo pipefail
        tmp=$(mktemp -d)
        trap 'rm -rf "$tmp"' EXIT
        db="$tmp/db"
        clu="$tmp/clu"
        mmseqs createdb {input.nuc_fa} "$db" --dbtype 2 > {log} 2>&1
        mmseqs cluster "$db" "$clu" "$tmp" \
               --min-seq-id {wildcards.threshold} --threads {threads} \
               --cluster-mode 0 --cov-mode 0 -c {params.cov} -e {params.eval} \
               >> {log} 2>&1
        mmseqs createtsv "$db" "$db" "$clu" {output.clu_tsv} >> {log} 2>&1
        """


rule s3_pick_held_out_member:
    """Deterministically pick one held-out member per multi-member cluster."""
    input:
        clu_tsv = "results/02_sampling/{version}/s3_nri/_work/clu_{threshold}.tsv",
    output:
        ref_ids       = temp("results/02_sampling/{version}/s3_nri/_work/ref_ids_{threshold}.txt"),
        test_ids      = temp("results/02_sampling/{version}/s3_nri/_work/test_ids_{threshold}.txt"),
        cluster_split = "results/02_sampling/{version}/s3_nri/cluster_split_{threshold}.tsv",
    params:
        seed = config["sampling"]["s3_nri"]["seed"],
    log:
        "logs/02_sampling/{version}/s3_pick_{threshold}.log",
    threads: 1
    conda:
        "../envs/sampling.yaml"
    script:
        "../scripts/06_s3_pick_held_out.py"


rule s3_emit_split_and_nri:
    """Emit paired (train/test) nuc+prot FASTAs and compute per-axis NRI."""
    input:
        nuc_fa        = "results/01_curation/{version}/curated_nuc.fasta",
        prot_fa       = "results/01_curation/{version}/curated_prot.fasta",
        ref_ids       = "results/02_sampling/{version}/s3_nri/_work/ref_ids_{threshold}.txt",
        test_ids      = "results/02_sampling/{version}/s3_nri/_work/test_ids_{threshold}.txt",
        cluster_split = "results/02_sampling/{version}/s3_nri/cluster_split_{threshold}.tsv",
    output:
        train_nuc  = "results/02_sampling/{version}/s3_nri/splits/thr_{threshold}/train_nuc.fasta",
        train_prot = "results/02_sampling/{version}/s3_nri/splits/thr_{threshold}/train_prot.fasta",
        test_nuc   = "results/02_sampling/{version}/s3_nri/splits/thr_{threshold}/test_nuc.fasta",
        test_prot  = "results/02_sampling/{version}/s3_nri/splits/thr_{threshold}/test_prot.fasta",
        nri_nuc    = "results/02_sampling/{version}/s3_nri/splits/thr_{threshold}/nri_nucleotide.tsv",
        nri_prot   = "results/02_sampling/{version}/s3_nri/splits/thr_{threshold}/nri_protein.tsv",
    log:
        "logs/02_sampling/{version}/s3_emit_{threshold}.log",
    threads: 4
    resources:
        mem_mb = 6000,
    conda:
        "../envs/sampling.yaml"
    script:
        "../scripts/07_s3_emit_split_and_nri.py"


rule s3_aggregate_manifest:
    """Pool per-threshold outputs into the unified S3 manifest + NRI table."""
    input:
        nri_nuc  = expand(
            "results/02_sampling/{{version}}/s3_nri/splits/thr_{thr}/nri_nucleotide.tsv",
            thr=S3_THRESHOLDS,
        ),
        nri_prot = expand(
            "results/02_sampling/{{version}}/s3_nri/splits/thr_{thr}/nri_protein.tsv",
            thr=S3_THRESHOLDS,
        ),
        cluster_splits = expand(
            "results/02_sampling/{{version}}/s3_nri/cluster_split_{thr}.tsv",
            thr=S3_THRESHOLDS,
        ),
    output:
        manifest   = "results/02_sampling/{version}/s3_nri/sampling_manifest.tsv",
        nri_pooled = "results/02_sampling/{version}/s3_nri/nearest_reference_identity.tsv",
        invariants = "results/02_sampling/{version}/s3_nri/split_invariants.txt",
    params:
        thresholds   = S3_THRESHOLDS,
        primary_axis = config["sampling"]["s3_nri"]["primary_axis"],
        seed         = config["sampling"]["s3_nri"]["seed"],
        version      = lambda w: w.version,
    log:
        "logs/02_sampling/{version}/s3_aggregate.log",
    threads: 1
    conda:
        "../envs/sampling.yaml"
    script:
        "../scripts/08_s3_aggregate_manifest.R"


# =============================================================================
# Cross-strategy invariants (required for CI gate)
# =============================================================================
rule check_sampling_invariants:
    input:
        s0 = "results/02_sampling/{version}/s0_vfold_random/sampling_manifest.tsv" if S0_ENABLED else [],
        s1 = "results/02_sampling/{version}/s1_loso/sampling_manifest.tsv"          if S1_ENABLED else [],
        s3 = "results/02_sampling/{version}/s3_nri/sampling_manifest.tsv"           if S3_ENABLED else [],
        nuc_fa  = "results/01_curation/{version}/curated_nuc.fasta",
        prot_fa = "results/01_curation/{version}/curated_prot.fasta",
    output:
        report = "results/02_sampling/{version}/cross_strategy_invariants.txt",
    log:
        "logs/02_sampling/{version}/cross_strategy.log",
    threads: 1
    conda:
        "../envs/sampling.yaml"
    script:
        "../scripts/09_check_sampling_invariants.R"
