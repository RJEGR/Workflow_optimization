# =============================================================================
# 05_accuracy.smk  -  Stage 5: Precision, sensitivity, F1, leakage & CIF
# Owner: Agent 5 (Accuracy & Leakage-check)
# Snakemake >= 9.0
# =============================================================================
# INPUT contract (from Stage 4, closed 2026-07-14):
#   results/04_assembly/{version}/assembly_manifest.tsv  (25 cols x 120 rows)
#   results/04_assembly/{version}/{strategy}/{fold_id}/cov{cov}/{assembler}/
#       transrate/contigs.csv                  <- test-side BLAST evidence
#                                                 (reference_coverage CRBB)
#
# OUTPUT contract (to Stage 6):
#   results/05_accuracy/{version}/accuracy_manifest.tsv (44 cols x 120 rows)
#   results/05_accuracy/{version}/strategy_summary.tsv  (up to 16 rows)
#   results/05_accuracy/{version}/leakage_summary.tsv   (legacy schema)
#   results/05_accuracy/{version}/qc/accuracy_invariants.txt
#
# ARCHITECTURE (11 rules):
#   0. stage5_capture_stage4_sha256  -- immutable checksum of Stage-4 manifest
#      (feeds invariant I03; blocks silent tampering between runs).
#   1. checkpoint stage5_accuracy_index -- projects Stage 4 manifest to the 9
#      columns we consume; enumerated by all row-level rules downstream.
#   2. stage5_makeblastdb_train      -- one nucleotide BLAST DB per fold (40x)
#      built from train_nuc.fasta emitted by Stage 2.
#   3. stage5_blast_contigs_vs_train -- blastn 120x (per fold x assembler).
#   4. stage5_parse_leakage_row      -- 120x per-row {total_hits, hits_p90q80}.
#   5. stage5_build_leakage_summary  -- 120x rows -> leakage_summary.tsv (legacy).
#   6. stage5_count_test_denominator -- 40x per-fold InputNsequences with
#      config["filters"]["min_nucleotide_length"] (canonical 100 bp).
#   7. stage5_accuracy_row           -- 120x R wrapper: read_contigs ->
#      calculate_metrics -> three_way_classify -> compute_cif -> Grimm flags.
#   8. stage5_aggregate_accuracy_manifest -- merges 120 rows + 25 Stage 4 cols
#      into 44-col accuracy_manifest.tsv.
#   9. stage5_summary_by_strategy_assembler -- up to 16-row reporting table
#      (base 9 + optional 3 asm-marginal + optional 3 strat-marginal + optional
#      grand pool per config["accuracy"]["aggregation"] toggles).
#  10. stage5_check_accuracy_invariants -- final PASS/FAIL QC gate (12 required
#      invariants + 2 advisory) reading accuracy_manifest + strategy_summary +
#      leakage_summary + Stage 4 checksum.
#
# TARGET PLATFORM: Apple M4 + 16 GB unified memory. All tools via
# workflow/envs/{blast,r_loso,simulation}.yaml conda envs. No SLURM,
# no containers (BLAST + R via bioconda).
# =============================================================================

import csv
import os
from pathlib import Path


# ---- Config shortcuts ------------------------------------------------------
ACC_CFG    = config["accuracy"]
ACC_CFG_BL = ACC_CFG["blast"]
ACC_CFG_LK = ACC_CFG["leakage"]
ACC_CFG_GR = ACC_CFG["grimm"]
ACC_CFG_AG = ACC_CFG["aggregation"]
ACC_CFG_RS = ACC_CFG["resources"]

CANONICAL_COVERAGE = config["simulation"]["coverage"]["canonical"]
MIN_LEN            = int(config["filters"]["min_nucleotide_length"])


# ---- Public targets --------------------------------------------------------
def stage5_targets():
    """Files that must exist for Stage 5 to be considered closed.

    Consumed by workflow/Snakefile in the `rule all` and `rule stage5`
    aggregators. Ordered so the verdict sentinel is last — Snakemake will
    refuse to satisfy the alias until every prior artefact exists AND the
    invariants gate emits PASS.
    """
    version = config["conoserver"]["version"]
    return [
        f"results/05_accuracy/{version}/accuracy_manifest.tsv",
        f"results/05_accuracy/{version}/strategy_summary.tsv",
        f"results/05_accuracy/{version}/leakage_summary.tsv",
        f"results/05_accuracy/{version}/qc/accuracy_invariants.txt",
        f"results/05_accuracy/{version}/qc/accuracy_verdict.ok",
    ]


# ---- Internal helpers ------------------------------------------------------
def _read_acc_index(idx_path):
    with open(idx_path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _unique_folds(rows):
    """Reduce a per-assembly index to per-fold rows (drops assembler col)."""
    seen = set()
    unique = []
    for r in rows:
        key = (r["strategy"], r["fold_id"], r["coverage"])
        if key not in seen:
            seen.add(key)
            unique.append(r)
    return unique


def _held_out_lookup(strategy, fold_id, version):
    """Return the Stage 2 held_out_label for a (strategy, fold_id) pair.

    Read lazily from the checkpoint index so we don't force snakemake to
    open the assembly_manifest at parse time.
    """
    idx = checkpoints.stage5_accuracy_index.get(version=version).output.index
    for r in _read_acc_index(idx):
        if r["strategy"] == strategy and r["fold_id"] == fold_id:
            return r["held_out_label"]
    return "unknown"


def _stage5_row_outs(wildcards, kind):
    """kind in {'accuracy_row', 'leakage_row'} -- expand to 120 paths."""
    idx = checkpoints.stage5_accuracy_index.get(version=wildcards.version).output.index
    return [
        (f"results/05_accuracy/{wildcards.version}/{r['strategy']}/"
         f"{r['fold_id']}/cov{r['coverage']}/{r['assembler']}/{kind}.tsv")
        for r in _read_acc_index(idx)
    ]


def _expected_row_count(wildcards):
    idx = checkpoints.stage5_accuracy_index.get(version=wildcards.version).output.index
    return len(_read_acc_index(idx))


# =============================================================================
# LOCALRULE: capture immutable sha256 of Stage 4 manifest for invariant I03
# =============================================================================
rule stage5_capture_stage4_sha256:
    """Snapshot the Stage 4 manifest checksum before Stage 5 mutates the tree.

    The invariants gate uses this to detect any silent modification of the
    Stage 4 handoff between the moment Stage 5 started and finished. Never
    delete the emitted .sha256 file manually -- re-run this rule instead.
    """
    input:
        manifest = "results/04_assembly/{version}/assembly_manifest.tsv",
    output:
        sha = "results/05_accuracy/{version}/inputs/assembly_manifest.tsv.sha256",
    log:
        "logs/05_accuracy/{version}/capture_stage4_sha256.log",
    shell:
        r"""
        mkdir -p $(dirname {output.sha}) $(dirname {log})
        {{
          echo "== stage5_capture_stage4_sha256 =="
          date -u +'%Y-%m-%dT%H:%M:%SZ'
          sha256sum {input.manifest}
        }} > {log} 2>&1
        sha256sum {input.manifest} > {output.sha}
        """


# =============================================================================
# CHECKPOINT: enumerate the 120 (strategy, fold_id, coverage, assembler) rows
# =============================================================================
checkpoint stage5_accuracy_index:
    """Project the Stage 4 manifest to the 9 columns Stage 5 rules consume.

    We use a checkpoint (not a plain rule) because downstream rules need to
    know the row set at DAG-expansion time, and it changes only when Stage 4
    finishes.
    """
    input:
        assembly_manifest = "results/04_assembly/{version}/assembly_manifest.tsv",
    output:
        index = "results/05_accuracy/{version}/accuracy_index.tsv",
    log:
        "logs/05_accuracy/{version}/accuracy_index.log",
    run:
        os.makedirs(os.path.dirname(output.index), exist_ok=True)
        os.makedirs(os.path.dirname(str(log)), exist_ok=True)
        cols = ["strategy", "fold_id", "fold_index", "held_out_label",
                "coverage", "assembler", "contigs_fasta", "transrate_dir",
                "train_ref"]
        n = 0
        with open(input.assembly_manifest) as ih, \
             open(output.index, "w", newline="") as oh, \
             open(str(log), "w") as lh:
            reader = csv.DictReader(ih, delimiter="\t")
            missing = [c for c in cols if c not in (reader.fieldnames or [])]
            if missing:
                raise ValueError(
                    "assembly_manifest.tsv missing required cols for Stage 5: "
                    + ", ".join(missing)
                )
            writer = csv.DictWriter(oh, delimiter="\t", lineterminator="\n",
                                    fieldnames=cols, extrasaction="ignore")
            writer.writeheader()
            for row in reader:
                writer.writerow({c: row[c] for c in cols})
                n += 1
            lh.write(f"stage5_accuracy_index: wrote {n} rows\n")


# =============================================================================
# PER-FOLD: BLAST DB from train_nuc.fasta (40 invocations)
# =============================================================================
rule stage5_makeblastdb_train:
    """One BLAST DB per fold, shared by the 3 assemblers of that fold."""
    input:
        train_ref = "results/02_sampling/{version}/{strategy}/splits/{fold_id}/train_nuc.fasta",
    output:
        nhr = "results/05_accuracy/{version}/blastdb/{strategy}/{fold_id}/train.nhr",
        nin = "results/05_accuracy/{version}/blastdb/{strategy}/{fold_id}/train.nin",
        nsq = "results/05_accuracy/{version}/blastdb/{strategy}/{fold_id}/train.nsq",
        sha = "results/05_accuracy/{version}/blastdb/{strategy}/{fold_id}/train.sha256",
    params:
        prefix = "results/05_accuracy/{version}/blastdb/{strategy}/{fold_id}/train",
    log:
        "logs/05_accuracy/{version}/{strategy}/{fold_id}/makeblastdb_train.log",
    threads: 1
    resources:
        mem_mb  = 512,
        runtime = 15,
    conda:
        "../envs/blast.yaml"
    shell:
        "workflow/scripts/blast_makeblastdb_train.sh "
        "{input.train_ref} {params.prefix} {log}"


# =============================================================================
# PER-ROW: blastn contigs vs train (120 invocations)
# =============================================================================
rule stage5_blast_contigs_vs_train:
    """Leakage BLAST -- contigs of one assembly against the fold's train DB."""
    input:
        contigs = ("results/04_assembly/{version}/{strategy}/{fold_id}/"
                   "cov{coverage}/{assembler}/contigs.fasta"),
        nhr = "results/05_accuracy/{version}/blastdb/{strategy}/{fold_id}/train.nhr",
        nin = "results/05_accuracy/{version}/blastdb/{strategy}/{fold_id}/train.nin",
        nsq = "results/05_accuracy/{version}/blastdb/{strategy}/{fold_id}/train.nsq",
    output:
        hit_tsv = ("results/05_accuracy/{version}/{strategy}/{fold_id}/"
                   "cov{coverage}/{assembler}/vs_train.blast.tsv"),
    params:
        db_prefix = "results/05_accuracy/{version}/blastdb/{strategy}/{fold_id}/train",
        evalue    = ACC_CFG_BL["evalue"],
        max_target_seqs = ACC_CFG_BL["max_target_seqs"],
    log:
        ("logs/05_accuracy/{version}/{strategy}/{fold_id}/"
         "cov{coverage}/{assembler}_blast.log"),
    threads: ACC_CFG_RS["blast_threads"]
    resources:
        mem_mb  = ACC_CFG_RS["blast_mem_mb"],
        runtime = 60,
    conda:
        "../envs/blast.yaml"
    shell:
        "workflow/scripts/blast_contigs_vs_train.sh "
        "{input.contigs} {params.db_prefix} {output.hit_tsv} {log} "
        "{threads} {params.evalue} {params.max_target_seqs}"


# =============================================================================
# PER-ROW: parse BLAST hits into a 1-row leakage TSV (120 invocations)
# =============================================================================
rule stage5_parse_leakage_row:
    """Reduce the BLAST TSV to (total_hits, hits_pident>=90 AND qcov>=80)."""
    input:
        hit_tsv = ("results/05_accuracy/{version}/{strategy}/{fold_id}/"
                   "cov{coverage}/{assembler}/vs_train.blast.tsv"),
    output:
        leakage_row = ("results/05_accuracy/{version}/{strategy}/{fold_id}/"
                       "cov{coverage}/{assembler}/leakage_row.tsv"),
    params:
        assembly_key   = "{fold_id}_{assembler}",
        held_out_label = lambda w: _held_out_lookup(w.strategy, w.fold_id, w.version),
        pident_min     = ACC_CFG_LK["pident_min"],
        qcov_min       = ACC_CFG_LK["qcov_min"],
    log:
        ("logs/05_accuracy/{version}/{strategy}/{fold_id}/"
         "cov{coverage}/{assembler}_parse_leakage.log"),
    threads: 1
    resources:
        mem_mb  = 256,
        runtime = 5,
    conda:
        "../envs/simulation.yaml"      # base python 3.11
    script:
        "../scripts/blast_parse_leakage_row.py"


# =============================================================================
# GLOBAL: concatenate 120 leakage rows -> leakage_summary.tsv (legacy schema)
# =============================================================================
rule stage5_build_leakage_summary:
    input:
        rows = lambda w: _stage5_row_outs(w, "leakage_row"),
    output:
        summary = "results/05_accuracy/{version}/leakage_summary.tsv",
        sha256  = "results/05_accuracy/{version}/leakage_summary.tsv.sha256",
    log:
        "logs/05_accuracy/{version}/build_leakage_summary.log",
    threads: 1
    resources:
        mem_mb  = 512,
        runtime = 5,
    conda:
        "../envs/simulation.yaml"
    script:
        "../scripts/blast_build_leakage_summary.py"


# =============================================================================
# PER-FOLD: sensitivity denominator (40 invocations)
# =============================================================================
rule stage5_count_test_denominator:
    """InputNsequences filtered by config.filters.min_nucleotide_length."""
    input:
        test_fasta = ("results/02_sampling/{version}/{strategy}/splits/"
                      "{fold_id}/test_nuc.fasta"),
    output:
        input_n_seq = ("results/05_accuracy/{version}/{strategy}/{fold_id}/"
                       "cov{coverage}/input_n_seq.tsv"),
    params:
        fold_id = "{fold_id}",
        min_len = MIN_LEN,
    log:
        ("logs/05_accuracy/{version}/{strategy}/{fold_id}/"
         "cov{coverage}/count_test_denominator.log"),
    threads: 1
    resources:
        mem_mb  = 512,
        runtime = 5,
    conda:
        "../envs/r_loso.yaml"
    script:
        "../scripts/accuracy_count_test_denominator.R"


# =============================================================================
# PER-ROW: accuracy row (120 invocations) -- the metric core
# =============================================================================
rule stage5_accuracy_row:
    """R wrapper composing read_contigs, calculate_metrics, three_way_classify,
    compute_cif, plus the two Grimm flags."""
    input:
        contigs_csv = ("results/04_assembly/{version}/{strategy}/{fold_id}/"
                       "cov{coverage}/{assembler}/transrate/contigs.csv"),
        input_n_seq = ("results/05_accuracy/{version}/{strategy}/{fold_id}/"
                       "cov{coverage}/input_n_seq.tsv"),
        leakage_row = ("results/05_accuracy/{version}/{strategy}/{fold_id}/"
                       "cov{coverage}/{assembler}/leakage_row.tsv"),
    output:
        accuracy_row = ("results/05_accuracy/{version}/{strategy}/{fold_id}/"
                        "cov{coverage}/{assembler}/accuracy_row.tsv"),
        row_sha256   = ("results/05_accuracy/{version}/{strategy}/{fold_id}/"
                        "cov{coverage}/{assembler}/accuracy_row.tsv.sha256"),
    params:
        fold_id           = "{fold_id}",
        assembler         = "{assembler}",
        strategy          = "{strategy}",
        ref_cov_threshold = ACC_CFG["reference_coverage_threshold"],
        type2_tau         = ACC_CFG_GR["type2_cif_delta_tau"],
        type1_scope       = ACC_CFG_GR["type1_scope"],
    log:
        ("logs/05_accuracy/{version}/{strategy}/{fold_id}/"
         "cov{coverage}/{assembler}_accuracy_row.log"),
    threads: ACC_CFG_RS["r_threads"]
    resources:
        mem_mb  = ACC_CFG_RS["r_mem_mb"],
        runtime = 10,
    conda:
        "../envs/r_loso.yaml"
    script:
        "../scripts/accuracy_row.R"


# =============================================================================
# GLOBAL: aggregate 120 rows + 25 Stage-4 cols -> accuracy_manifest.tsv (44 cols)
# =============================================================================
rule stage5_aggregate_accuracy_manifest:
    input:
        assembly_manifest = "results/04_assembly/{version}/assembly_manifest.tsv",
        rows = lambda w: _stage5_row_outs(w, "accuracy_row"),
    output:
        accuracy_manifest = "results/05_accuracy/{version}/accuracy_manifest.tsv",
        sha256 = "results/05_accuracy/{version}/accuracy_manifest.tsv.sha256",
    log:
        "logs/05_accuracy/{version}/aggregate_accuracy_manifest.log",
    threads: 1
    resources:
        mem_mb  = 1024,
        runtime = 10,
    conda:
        "../envs/simulation.yaml"
    script:
        "../scripts/accuracy_aggregate_manifest.py"


# =============================================================================
# GLOBAL: strategy summary (base 9 + up to 7 marginals)
# =============================================================================
rule stage5_summary_by_strategy_assembler:
    input:
        accuracy_manifest = "results/05_accuracy/{version}/accuracy_manifest.tsv",
    output:
        summary = "results/05_accuracy/{version}/strategy_summary.tsv",
        sha256  = "results/05_accuracy/{version}/strategy_summary.tsv.sha256",
    params:
        include_assembler_marginal = ACC_CFG_AG["include_assembler_marginal"],
        include_strategy_marginal  = ACC_CFG_AG["include_strategy_marginal"],
        include_grand_pool         = ACC_CFG_AG["include_grand_pool"],
    log:
        "logs/05_accuracy/{version}/summary_by_strategy_assembler.log",
    threads: ACC_CFG_RS["r_threads"]
    resources:
        mem_mb  = 1024,
        runtime = 10,
    conda:
        "../envs/r_loso.yaml"
    script:
        "../scripts/summary_by_strategy_assembler.R"


# =============================================================================
# LOCALRULE: final PASS/FAIL invariants gate
# =============================================================================
rule stage5_check_accuracy_invariants:
    """Mandatory gate before Stage 5 is considered closed.

    Runs 12 required invariants (any fail -> rc=2, verdict FAIL) plus 2
    advisory checks recorded in the report. See qc_accuracy_invariants.py
    docstring for the full list (I01..I12 + A01..A02).

    Note on `input.accuracy_index`: Snakemake 9 requires any rule whose
    params/inputs depend transitively on a checkpoint output to declare
    that output as an explicit input, even when the wrapped script never
    reads it. Here it's used by `params.expected_row_count` to derive the
    expected 120-row cardinality from the actual checkpoint content
    (instead of hardcoding 120 and risking silent drift if Stage 4 ever
    changes fold count).
    """
    input:
        accuracy_manifest = "results/05_accuracy/{version}/accuracy_manifest.tsv",
        strategy_summary  = "results/05_accuracy/{version}/strategy_summary.tsv",
        leakage_summary   = "results/05_accuracy/{version}/leakage_summary.tsv",
        assembly_manifest = "results/04_assembly/{version}/assembly_manifest.tsv",
        assembly_manifest_sha256 = (
            "results/05_accuracy/{version}/inputs/assembly_manifest.tsv.sha256"
        ),
        # Checkpoint dependency (Snakemake 9 requires it explicitly whenever
        # params reads from a checkpoint). Not consumed by the script.
        accuracy_index = "results/05_accuracy/{version}/accuracy_index.tsv",
    output:
        report = "results/05_accuracy/{version}/qc/accuracy_invariants.txt",
    params:
        expected_row_count = _expected_row_count,
        # 46 = 26 Stage 4 cols + 20 Stage 5 additions.
        # Historical drift note: the Ronda 1 sign-off used a 44 = 25+19 count
        # inherited from stage4_manifest_schema memory, which itself was
        # self-inconsistent (said "25 cols" but listed 26). Verified 2026-07-15
        # against the actual Stage 4 assembly_manifest.tsv on disk: 26 cols.
        # Stage 5 additions include a diagnostic `rawcontigs` column that
        # duplicates Stage 4 `n_contigs`, enabling invariant I10 to catch
        # any silent divergence between the two counting paths.
        expected_col_count = 46,
        include_assembler_marginal = ACC_CFG_AG["include_assembler_marginal"],
        include_strategy_marginal  = ACC_CFG_AG["include_strategy_marginal"],
        include_grand_pool         = ACC_CFG_AG["include_grand_pool"],
    log:
        "logs/05_accuracy/{version}/check_accuracy_invariants.log",
    threads: 1
    resources:
        mem_mb  = 512,
        runtime = 5,
    conda:
        "../envs/simulation.yaml"
    script:
        "../scripts/qc_accuracy_invariants.py"


# =============================================================================
# LOCALRULE: verdict gate -- halts the pipeline if the report says FAIL
# =============================================================================
rule stage5_verdict_gate:
    """Read the invariants report and halt on FAIL.

    Splitting the verdict enforcement from the report emission ensures the
    report survives failed runs. If we merged them, a non-zero exit code from
    the QC script would cause Snakemake to delete the report as a "possibly
    corrupted" output, hiding the exact information the user needs to debug
    the failed invariants.

    Contract:
      * PASS -> touch {output.ok} + rc=0. Pipeline proceeds to stage5 alias.
      * FAIL -> no {output.ok} + rc=1. Pipeline halts. Report ({input.report})
        is untouched and inspectable.
    """
    input:
        report = "results/05_accuracy/{version}/qc/accuracy_invariants.txt",
    output:
        ok = "results/05_accuracy/{version}/qc/accuracy_verdict.ok",
    log:
        "logs/05_accuracy/{version}/verdict_gate.log",
    shell:
        r"""
        mkdir -p $(dirname {log}) $(dirname {output.ok})
        if grep -qE '^# verdict: PASS' {input.report}; then
            touch {output.ok}
            {{
              echo "== stage5_verdict_gate =="
              date -u +'%Y-%m-%dT%H:%M:%SZ'
              echo "PASS  Stage 5 CLOSED"
              echo "report: {input.report}"
            }} > {log}
        else
            {{
              echo "== stage5_verdict_gate =="
              date -u +'%Y-%m-%dT%H:%M:%SZ'
              echo "FAIL  Stage 5 blocked"
              echo "report: {input.report}"
              echo "-- failing checks --"
              grep -E '^FAIL' {input.report} || true
            }} > {log}
            cat {log} >&2
            exit 1
        fi
        """
