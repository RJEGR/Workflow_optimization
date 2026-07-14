#!/usr/bin/env bash
# =============================================================================
# 18_run_rnabloom.sh — Stage 4 wrapper for RNA-Bloom de novo assembly.
#
# Canonical CLI (adapted from legacy Run_rnabloom.sh; already used $CPU /
# $MEM correctly, only fix is removing the `module load conda-2025` /
# `conda activate rnabloom` calls — conda env is now provided by Snakemake):
#
#     rnabloom -l R1.fq.gz -r R2.fq.gz \
#              -t ${THREADS} \
#              -mem ${MEM_GB} \
#              -outdir <OUTDIR>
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
mkdir -p "$OUTDIR"

echo "[$(date -u +%FT%TZ)] RNA-Bloom wrapper"
echo "  R1        : $R1"
echo "  R2        : $R2"
echo "  OUTDIR    : $OUTDIR"
echo "  threads   : $THREADS"
echo "  max_mem   : ${MEM_GB} GB"
echo "  rnabloom  : $(which rnabloom || echo 'NOT ON PATH')"
rnabloom --version 2>&1 | head -1 || rnabloom -v 2>&1 | head -1 || true

CALL=(
    rnabloom
      -l "$R1"
      -r "$R2"
      -t "$THREADS"
      -mem "$MEM_GB"
      -outdir "$OUTDIR"
)
echo "  cmd       : ${CALL[*]}"

t_start=$(date +%s)
"${CALL[@]}"
t_end=$(date +%s)
elapsed=$(( t_end - t_start ))

# RNA-Bloom emits <OUTDIR>/rnabloom.transcripts.fa
NATIVE_OUT="${OUTDIR}/rnabloom.transcripts.fa"
if [[ ! -s "$NATIVE_OUT" ]]; then
    # RNA-Bloom versions vary in whether they name it .fa or .fasta and
    # whether they add a prefix. Fall back to a shallow find.
    NATIVE_OUT=$(find "$OUTDIR" -maxdepth 1 -type f \
        \( -name 'rnabloom.transcripts.fa' -o -name '*transcripts*.fa' -o -name '*transcripts*.fasta' \) \
        | head -1)
fi
[[ -s "${NATIVE_OUT:-}" ]] || { echo "ERROR: RNA-Bloom produced no output fasta"; exit 3; }

mv "$NATIVE_OUT" "$CONTIGS_OUT"

# ---- Emit run summary --------------------------------------------------------
N_CONTIGS=$(grep -c '^>' "$CONTIGS_OUT" || true)
N_BASES=$(awk 'BEGIN{s=0} !/^>/{s += length($0)} END{print s+0}' "$CONTIGS_OUT")

VERSION_STR=$(rnabloom --version 2>&1 | head -1)
[[ -z "$VERSION_STR" ]] && VERSION_STR=$(rnabloom -v 2>&1 | head -1)

{
    printf "key\tvalue\n"
    printf "assembler\t%s\n"           "rnabloom"
    printf "assembler_version\t%s\n"   "$VERSION_STR"
    printf "strategy\t%s\n"            "${snakemake_wildcards[strategy]}"
    printf "fold_id\t%s\n"             "${snakemake_wildcards[fold_id]}"
    printf "coverage\t%s\n"            "${snakemake_wildcards[coverage]}"
    printf "threads\t%s\n"             "$THREADS"
    printf "max_memory_gb\t%s\n"       "$MEM_GB"
    printf "elapsed_seconds\t%s\n"     "$elapsed"
    printf "n_contigs\t%s\n"           "$N_CONTIGS"
    printf "n_bases\t%s\n"             "$N_BASES"
    printf "contigs_fasta\t%s\n"       "$CONTIGS_OUT"
} > "$SUMMARY"

echo "[$(date -u +%FT%TZ)] done.  contigs=$N_CONTIGS  bases=$N_BASES  elapsed=${elapsed}s"
