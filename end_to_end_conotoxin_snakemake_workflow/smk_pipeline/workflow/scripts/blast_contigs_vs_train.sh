#!/usr/bin/env bash
# =============================================================================
# blast_contigs_vs_train.sh
#
# Stage 5 rule wrapper. Runs blastn of an assembly's contigs against the
# per-fold train_ref BLAST DB (built by blast_makeblastdb_train.sh).
# One invocation per (fold_id, assembler) row of assembly_manifest.tsv
# (120 total: 40 folds x 3 assemblers).
#
# CONTRACT
#   Inputs:
#     $1  contigs_fasta
#     $2  db_prefix       (matches the -out of makeblastdb; not a file path)
#     $3  hit_tsv         (output; outfmt 6 with 7 columns, see below)
#     $4  log_file
#     $5  threads
#     $6  evalue          (from config.accuracy.blast.evalue)
#     $7  max_target_seqs (from config.accuracy.blast.max_target_seqs)
#
# BLAST parameters are verbatim from Train_LOSO_pipeline.sh L131-137.
# outfmt "6 qseqid sseqid pident length qcovs evalue bitscore"  -- 7 cols.
# This exact schema is consumed by blast_parse_leakage_row.py; do not add,
# remove or reorder columns without updating the parser in the same commit.
# =============================================================================

set -eo pipefail

if (( $# != 7 )); then
    echo "Usage: $(basename "$0") <contigs_fasta> <db_prefix> <hit_tsv> \\" >&2
    echo "                        <log_file> <threads> <evalue> <max_target_seqs>" >&2
    exit 1
fi

CONTIGS="$1"
DB_PREFIX="$2"
HIT_TSV="$3"
LOG_FILE="$4"
THREADS="$5"
EVALUE="$6"
MAX_TARGET_SEQS="$7"

[[ -s "$CONTIGS"       ]] || { echo "Error: contigs empty/missing: $CONTIGS" >&2; exit 1; }
[[ -f "${DB_PREFIX}.nhr" ]] || { echo "Error: BLAST DB not found at prefix $DB_PREFIX" >&2; exit 1; }

mkdir -p "$(dirname "$HIT_TSV")" "$(dirname "$LOG_FILE")"

{
    echo "== blast_contigs_vs_train.sh =="
    date -u +"%Y-%m-%dT%H:%M:%SZ"
    echo "contigs         = $CONTIGS"
    echo "db_prefix       = $DB_PREFIX"
    echo "hit_tsv         = $HIT_TSV"
    echo "threads         = $THREADS"
    echo "evalue          = $EVALUE"
    echo "max_target_seqs = $MAX_TARGET_SEQS"
    echo "-- blastn --"

    # Legacy invocation (Train_LOSO_pipeline.sh L131-137):
    #   blastn -query {asm} -db {db_prefix}
    #          -outfmt "6 qseqid sseqid pident length qcovs evalue bitscore"
    #          -max_target_seqs 1 -evalue 1e-10 -out {hit_tsv}
    # threads added here because Snakemake schedules them; harmless if =1.
    blastn \
        -query           "$CONTIGS" \
        -db              "$DB_PREFIX" \
        -outfmt          "6 qseqid sseqid pident length qcovs evalue bitscore" \
        -max_target_seqs "$MAX_TARGET_SEQS" \
        -evalue          "$EVALUE" \
        -num_threads     "$THREADS" \
        -out             "$HIT_TSV"
} > "$LOG_FILE" 2>&1

# blastn writes an empty file (rc=0) when there are no hits - that is valid
# output. Verify the FILE exists; do not require non-empty.
[[ -f "$HIT_TSV" ]] \
    || { echo "Error: blastn produced no output file (see $LOG_FILE)" >&2; exit 2; }

n_lines=$(wc -l < "$HIT_TSV")
echo "OK  blastn   $(basename "$HIT_TSV")  hits=${n_lines}" >&2
