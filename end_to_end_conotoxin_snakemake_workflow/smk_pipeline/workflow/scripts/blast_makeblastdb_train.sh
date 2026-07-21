#!/usr/bin/env bash
# =============================================================================
# blast_makeblastdb_train.sh
#
# Stage 5 rule wrapper. Builds a nucleotide BLAST DB from the per-fold
# train_ref FASTA (emitted by Stage 2). One DB per fold_id, shared across
# the 3 assemblers of that fold in the downstream blast_contigs_vs_train
# invocations.
#
# CONTRACT
#   Inputs:
#     $1  train_ref (path to .../splits/{fold_id}/train_nuc.fasta)
#     $2  db_prefix (target path prefix; the tool writes .nhr/.nin/.nsq)
#     $3  log_file  (redirected stdout+stderr)
#
#   Output side-effects:
#     ${db_prefix}.nhr
#     ${db_prefix}.nin
#     ${db_prefix}.nsq
#     ${db_prefix}.sha256   (concatenated sha256 of the three above)
#     ${log_file}
#
# Verbatim BLAST invocation from Train_LOSO_pipeline.sh L122-124 (production
# leakage-check script). Do NOT introduce extra flags without an audit trail.
# =============================================================================

set -eo pipefail

if (( $# != 3 )); then
    echo "Usage: $(basename "$0") <train_ref> <db_prefix> <log_file>" >&2
    exit 1
fi

TRAIN_REF="$1"
DB_PREFIX="$2"
LOG_FILE="$3"

[[ -f "$TRAIN_REF" ]] || { echo "Error: train_ref not found: $TRAIN_REF" >&2; exit 1; }

mkdir -p "$(dirname "$DB_PREFIX")" "$(dirname "$LOG_FILE")"

{
    echo "== blast_makeblastdb_train.sh =="
    date -u +"%Y-%m-%dT%H:%M:%SZ"
    echo "train_ref = $TRAIN_REF"
    echo "db_prefix = $DB_PREFIX"
    echo "-- makeblastdb --"
    makeblastdb -in "$TRAIN_REF" -dbtype nucl -out "$DB_PREFIX"
} > "$LOG_FILE" 2>&1

# Verify the 3 index artefacts were emitted (BLAST returns rc=0 even if it
# silently produced nothing when the input FASTA is empty; the size check
# is our safety net).
for ext in nhr nin nsq; do
    [[ -s "${DB_PREFIX}.${ext}" ]] \
        || { echo "Error: ${DB_PREFIX}.${ext} missing or empty (see $LOG_FILE)" >&2; exit 2; }
done

# Emit a single sha256 file covering the three DB artefacts, for the invariants
# gate to detect silent tampering between rule executions.
sha256sum "${DB_PREFIX}.nhr" "${DB_PREFIX}.nin" "${DB_PREFIX}.nsq" \
    > "${DB_PREFIX}.sha256"

echo "OK  makeblastdb  $(basename "$DB_PREFIX")" >&2
