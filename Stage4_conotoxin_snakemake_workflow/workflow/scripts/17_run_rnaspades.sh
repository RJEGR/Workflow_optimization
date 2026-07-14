#!/usr/bin/env bash
# =============================================================================
# 17_run_rnaspades.sh — Stage 4 wrapper for rnaSPAdes de novo assembly.
#
# Canonical CLI (adapted from legacy Run_spades.sh; already used $CPU / $MEM
# correctly, so no bug fix beyond removing the LUSTRE-hardcoded PATH):
#
#     rnaspades.py -1 R1.fq.gz -2 R2.fq.gz \
#                  -o <OUTDIR> \
#                  -t ${THREADS} \
#                  -m ${MEM_GB}
#
# Snakemake bindings expected:
#   snakemake_input[r1, r2]
#   snakemake_output[contigs, summary]
#   snakemake_params[max_memory_gb]
#   snakemake[threads]
#   snakemake_log[0]
#   snakemake_wildcards[strategy, fold_id, coverage]
# =============================================================================
set -euo pipefail

LOG="${snakemake_log[0]}"
mkdir -p "$(dirname "$LOG")"
exec > >(tee -a "$LOG") 2>&1

R1="${snakemake_input[r1]}"
R2="${snakemake_input[r2]}"
CONTIGS_OUT="${snakemake_output[contigs]}"
SUMMARY="${snakemake_output[summary]}"
MEM_GB="${snakemake_params[max_memory_gb]}"
THREADS="${snakemake[threads]}"

OUTDIR="$(dirname "$CONTIGS_OUT")"
# rnaSPAdes wants a clean directory or it complains about "restart". Snakemake
# guarantees this by removing outputs of a failed job, but we defensively
# mkdir the target for retry-after-manual-cleanup scenarios.
mkdir -p "$OUTDIR"

echo "[$(date -u +%FT%TZ)] rnaSPAdes wrapper"
echo "  R1        : $R1"
echo "  R2        : $R2"
echo "  OUTDIR    : $OUTDIR"
echo "  threads   : $THREADS"
echo "  max_mem   : ${MEM_GB} GB"
echo "  rnaspades : $(which rnaspades.py || echo 'NOT ON PATH')"
rnaspades.py --version 2>&1 | head -1 || true

CALL=(
    rnaspades.py
      -1 "$R1"
      -2 "$R2"
      -o "$OUTDIR"
      -t "$THREADS"
      -m "$MEM_GB"
)
echo "  cmd       : ${CALL[*]}"

t_start=$(date +%s)
"${CALL[@]}"
t_end=$(date +%s)
elapsed=$(( t_end - t_start ))

# Locate the output fasta.
# Normal mode: rnaSPAdes emits `transcripts.fasta`.
# Edge case (observed on tiny LOSO folds like s1_loso/M_superfamily): the
# pipeline warns "None of paired reads aligned properly" / "Insert size was
# not estimated" and degrades to genome-mode, emitting only `scaffolds.fasta`.
# We accept both and log which was used for provenance/manifest audit.
NATIVE_OUT=""
FALLBACK_KIND=""
for candidate in transcripts.fasta scaffolds.fasta; do
    if [[ -s "${OUTDIR}/${candidate}" ]]; then
        NATIVE_OUT="${OUTDIR}/${candidate}"
        FALLBACK_KIND="$candidate"
        break
    fi
done
if [[ -z "$NATIVE_OUT" ]]; then
    # Last-resort: shallow find of any .fasta under the outdir. Never traverse
    # into the K-mer subdirs which contain per-iteration debug fastas.
    NATIVE_OUT=$( { find "$OUTDIR" -maxdepth 1 -type f -name '*.fasta' \
                     -print -quit; } 2>/dev/null || true )
    FALLBACK_KIND="found-by-scan"
fi
[[ -s "${NATIVE_OUT:-}" ]] || { echo "ERROR: rnaSPAdes produced no fasta output"; exit 3; }

echo "  Using rnaSPAdes output: $NATIVE_OUT  (source: $FALLBACK_KIND)"
mv "$NATIVE_OUT" "$CONTIGS_OUT"
# Clean up rnaSPAdes intermediates to reclaim disk (K-mer graphs are large).
# We keep params.txt and dataset.info alongside contigs.fasta for provenance.
find "$OUTDIR" -mindepth 1 -maxdepth 1 \
    ! -name 'contigs.fasta' \
    ! -name 'run.summary.tsv' \
    ! -name 'params.txt' \
    ! -name 'dataset.info' \
    -exec rm -rf {} +

# ---- Emit run summary --------------------------------------------------------
N_CONTIGS=$(grep -c '^>' "$CONTIGS_OUT" || true)
N_BASES=$(awk 'BEGIN{s=0} !/^>/{s += length($0)} END{print s+0}' "$CONTIGS_OUT")

{
    printf "key\tvalue\n"
    printf "assembler\t%s\n"           "rnaspades"
    printf "assembler_version\t%s\n"   "$(rnaspades.py --version 2>&1 | sed -n 's/^SPAdes.*v//p' | head -1)"
    printf "strategy\t%s\n"            "${snakemake_wildcards[strategy]}"
    printf "fold_id\t%s\n"             "${snakemake_wildcards[fold_id]}"
    printf "coverage\t%s\n"            "${snakemake_wildcards[coverage]}"
    printf "threads\t%s\n"             "$THREADS"
    printf "max_memory_gb\t%s\n"       "$MEM_GB"
    printf "elapsed_seconds\t%s\n"     "$elapsed"
    printf "n_contigs\t%s\n"           "$N_CONTIGS"
    printf "n_bases\t%s\n"             "$N_BASES"
    printf "contigs_fasta\t%s\n"       "$CONTIGS_OUT"
    printf "source_fasta\t%s\n"        "$FALLBACK_KIND"
} > "$SUMMARY"

echo "[$(date -u +%FT%TZ)] done.  contigs=$N_CONTIGS  bases=$N_BASES  elapsed=${elapsed}s"
