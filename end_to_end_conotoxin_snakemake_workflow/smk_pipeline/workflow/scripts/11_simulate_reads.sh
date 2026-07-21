#!/usr/bin/env bash
# =============================================================================
# 11_simulate_reads.sh — Stage 3 per-job ART invocation.
#
# Runs a single art_illumina PE simulation for one (strategy, fold_id,
# coverage) triple. Compresses the two output FASTQs with pigz, writes a
# tab-separated per-run summary that the aggregator consumes, and (if
# `params.emit_sam` is true) preserves the SAM for the titration sub-workflow.
#
# Snakemake bindings expected (via `script:` directive):
#   snakemake_input[test_nuc]
#   snakemake_output[r1], snakemake_output[r2], snakemake_output[summary]
#   snakemake_params[seq_sys, read_length, mean_frag, sd_frag,
#                    ir1, ir2, dr1, dr2, mask_n, no_aln, emit_sam, art_seed]
#   snakemake_log[0]
#   snakemake[threads]  (unused; ART is single-threaded)
#
# Note: because Snakemake runs `.sh` scripts with the bash wrapper, all
# bindings are available as `$snakemake_*` scalars/arrays.
# =============================================================================
set -euo pipefail

LOG="${snakemake_log[0]}"
mkdir -p "$(dirname "$LOG")"
exec > >(tee -a "$LOG") 2>&1

TEST_NUC="${snakemake_input[test_nuc]}"
R1_OUT="${snakemake_output[r1]}"
R2_OUT="${snakemake_output[r2]}"
SUMMARY="${snakemake_output[summary]}"

SEQ_SYS="${snakemake_params[seq_sys]}"
READ_LEN="${snakemake_params[read_length]}"
MEAN_FRAG="${snakemake_params[mean_frag]}"
SD_FRAG="${snakemake_params[sd_frag]}"
IR1="${snakemake_params[ir1]}"
IR2="${snakemake_params[ir2]}"
DR1="${snakemake_params[dr1]}"
DR2="${snakemake_params[dr2]}"
MASK_N="${snakemake_params[mask_n]}"
NO_ALN="${snakemake_params[no_aln]}"
EMIT_SAM="${snakemake_params[emit_sam]}"
ART_SEED="${snakemake_params[art_seed]}"

WILDCARDS_FOLD_ID="${snakemake_wildcards[fold_id]}"
WILDCARDS_COVERAGE="${snakemake_wildcards[coverage]}"

READS_DIR="$(dirname "$R1_OUT")"
mkdir -p "$READS_DIR"

# ART writes '<prefix>1.fq' and '<prefix>2.fq'. Emit into a scratch prefix so
# we can compress in-place and preserve deterministic output paths.
SCRATCH="$(mktemp -d)"
trap 'rm -rf "$SCRATCH"' EXIT
PREFIX="${SCRATCH}/${WILDCARDS_FOLD_ID}_"

# Build the ART command line. Every parameter is explicit; nothing left to
# ART defaults so the produced reads are immune to future ART changes.
ART_CMD=(
    art_illumina
    -i "$TEST_NUC"
    -o "$PREFIX"
    -p
    -ss "$SEQ_SYS"
    -l "$READ_LEN"
    -f "$WILDCARDS_COVERAGE"
    -m "$MEAN_FRAG"
    -s "$SD_FRAG"
    -ir  "$IR1"
    -ir2 "$IR2"
    -dr  "$DR1"
    -dr2 "$DR2"
    -nf  "$MASK_N"
    -rs  "$ART_SEED"
)
[[ "$NO_ALN"   == "True" || "$NO_ALN"   == "true" ]] && ART_CMD+=(-na)
[[ "$EMIT_SAM" == "True" || "$EMIT_SAM" == "true" ]] && ART_CMD+=(-sam)

echo "[$(date -u +%FT%TZ)] ART command:"
printf '  %q ' "${ART_CMD[@]}"
echo

"${ART_CMD[@]}"

# ART emits <prefix>1.fq and <prefix>2.fq
R1_RAW="${PREFIX}1.fq"
R2_RAW="${PREFIX}2.fq"
[[ -s "$R1_RAW" ]] || { echo "ERROR: R1 not produced ($R1_RAW)"; exit 3; }
[[ -s "$R2_RAW" ]] || { echo "ERROR: R2 not produced ($R2_RAW)"; exit 3; }

# pigz flags for bit-deterministic output:
#   -n : do NOT store the source file name or mtime in the gzip header.
#        Without this, two identical ART runs at different wall-clock times
#        produce .gz files with different sha256 (headers differ, payload
#        is identical). Essential for reproducibility checksums (e.g. Zenodo).
#   -p 1 : single-threaded compression. pigz with multiple threads can produce
#          non-deterministic block boundaries. Cost is ~1 s per PE dataset.
pigz -n -p 1 -c "$R1_RAW" > "$R1_OUT"
pigz -n -p 1 -c "$R2_RAW" > "$R2_OUT"
[[ -s "$R1_OUT" ]] || { echo "ERROR: pigz produced empty $R1_OUT"; exit 4; }
[[ -s "$R2_OUT" ]] || { echo "ERROR: pigz produced empty $R2_OUT"; exit 4; }

# If SAM was requested, keep it alongside the reads so titration_depth_from_sam
# can pick it up. Snakemake did not list it as an output because it's optional.
if [[ "$EMIT_SAM" == "True" || "$EMIT_SAM" == "true" ]]; then
    SAM_RAW="${PREFIX}.sam"
    if [[ -s "$SAM_RAW" ]]; then
        SAM_OUT="${READS_DIR}/${WILDCARDS_FOLD_ID}.sam"
        cp "$SAM_RAW" "$SAM_OUT"
        echo "[info] SAM preserved at $SAM_OUT"
    fi
fi

# ---- Per-run summary consumed by 12_build_simulation_manifest.py ------------
# Portability note: we intentionally use `pigz -dc` (from our conda env) instead
# of `zcat`. macOS /usr/bin/zcat is BSD-traditional and only understands .Z
# (compress), not .gz — so `zcat foo.fq.gz` on macOS errors with
# "can't stat: foo.fq.gz (foo.fq.gz.Z): No such file or directory".
# `pigz -dc` behaves identically on Linux and macOS.
N_R1_READS=$(( $(pigz -dc "$R1_OUT" | wc -l) / 4 ))
N_R2_READS=$(( $(pigz -dc "$R2_OUT" | wc -l) / 4 ))

# ---- Theoretical read-count bounds (Option β, upper + lower) ---------------
# ART's actual output for PE simulation over transcripts of variable length
# cannot be predicted by a single closed-form formula, because ART re-samples
# rejected fragments to hit the target coverage rather than dropping them
# proportionally. So we emit TWO theoretical anchors and require the empirical
# count to lie between them (with small slack for stochasticity and ceilings).
#
#   UPPER BOUND — "naive ideal PE":
#       n_upper = ceil( fcov * total_len / (2 * read_length) )
#   Assumes every base is coverable; ART cannot exceed this except by rounding.
#
#   LOWER BOUND — "Normal-CDF-weighted per-transcript":
#       n_lower = SUM_i ceil( fcov * L_i / (2 * rlen) * Phi((L_i - mu)/sigma) )
#   Assumes ART strictly rejects fragments that don't fit under N(mu, sigma).
#   Real ART re-samples, so real output > this lower bound.
#
# Empirical calibration (S0-Fold01, 2026-06-30):
#   total_len=52998, empirical R1=47300, upper=52998, lower=32871
#   empirical lies at 71% of the way from lower to upper -- consistent with
#   ART's re-sampling behaviour on libraries with many short transcripts.
#
# Downstream invariant (13_check_simulation_invariants.py):
#   n_lower * (1 - lower_slack) <= n_r1 <= n_upper * (1 + upper_slack)
#
# Phi implemented via Abramowitz & Stegun 26.2.17 (|error| < 7.5e-8).
LENS_TSV="${SCRATCH}/test_lens.tsv"
seqkit fx2tab -nil "$TEST_NUC" > "$LENS_TSV"

N_TEST_SEQS=$(wc -l < "$LENS_TSV" | awk '{print $1}')

read -r TOTAL_LEN N_ELIGIBLE N_READS_UPPER N_READS_LOWER < <(
    awk -v fcov="$WILDCARDS_COVERAGE" \
        -v rlen="$READ_LEN" \
        -v fmean="$MEAN_FRAG" \
        -v fsd="$SD_FRAG" '
        # Standard-Normal CDF via Abramowitz & Stegun 26.2.17
        function pnorm(z,    t, y, e) {
            e = exp(-z*z/2.0)
            if (z >= 0) {
                t = 1.0 / (1.0 + 0.2316419 * z)
                y = 1.0 - 0.39894228 * e * t * (0.319381530 \
                    + t*(-0.356563782 + t*(1.781477937 \
                    + t*(-1.821255978 + t*1.330274429))))
            } else {
                t = 1.0 / (1.0 - 0.2316419 * z)
                y = 0.39894228 * e * t * (0.319381530 \
                    + t*(-0.356563782 + t*(1.781477937 \
                    + t*(-1.821255978 + t*1.330274429))))
            }
            return y
        }
        function ceil(x) { return (x > int(x)) ? int(x) + 1 : int(x) }
        {
            L      = $2
            total += L
            z      = (L - fmean) / fsd
            p      = pnorm(z)
            if (p >= 0.5) eligible++
            # Lower bound (CDF-weighted per transcript)
            per_seq_lower = (fcov * L / (2.0 * rlen)) * p
            lower += ceil(per_seq_lower)
        }
        END {
            # Upper bound (naive ideal PE, one shot from total_len)
            upper = ceil(fcov * total / (2.0 * rlen))
            printf "%d %d %d %d\n", total+0, eligible+0, upper+0, lower+0
        }
    ' "$LENS_TSV"
)

{
    printf "key\tvalue\n"
    printf "strategy\t%s\n"              "${snakemake_wildcards[strategy]}"
    printf "fold_id\t%s\n"               "$WILDCARDS_FOLD_ID"
    printf "coverage\t%s\n"              "$WILDCARDS_COVERAGE"
    printf "art_seed\t%s\n"              "$ART_SEED"
    printf "art_profile\t%s\n"           "$SEQ_SYS"
    printf "read_length\t%s\n"           "$READ_LEN"
    printf "mean_fragment\t%s\n"         "$MEAN_FRAG"
    printf "sd_fragment\t%s\n"           "$SD_FRAG"
    printf "n_test_seqs\t%s\n"           "$N_TEST_SEQS"
    printf "n_test_seqs_eligible\t%s\n"  "$N_ELIGIBLE"
    printf "test_total_len\t%s\n"        "$TOTAL_LEN"
    printf "n_reads_upper\t%s\n"         "$N_READS_UPPER"
    printf "n_reads_lower\t%s\n"         "$N_READS_LOWER"
    printf "n_r1_reads\t%s\n"            "$N_R1_READS"
    printf "n_r2_reads\t%s\n"            "$N_R2_READS"
} > "$SUMMARY"

# Position of empirical value within the [lower, upper] band (0.0=lower, 1.0=upper)
BAND_POS=$(awk -v e="$N_R1_READS" -v lo="$N_READS_LOWER" -v hi="$N_READS_UPPER" \
    'BEGIN{if(hi>lo){printf "%.3f", (e-lo)/(hi-lo)}else{print "n/a"}}')

echo "[$(date -u +%FT%TZ)] done."
echo "  seqs total     : $N_TEST_SEQS"
echo "  seqs eligible  : $N_ELIGIBLE  (Phi((L-mu)/sigma) >= 0.5)"
echo "  test_total_len : $TOTAL_LEN bp"
echo "  R1/R2 emitted  : $N_R1_READS / $N_R2_READS"
echo "  bound upper    : $N_READS_UPPER  (naive ideal PE)"
echo "  bound lower    : $N_READS_LOWER  (CDF-weighted per transcript)"
echo "  band position  : $BAND_POS  (0=at lower, 1=at upper; typical ART is 0.5-0.9)"
