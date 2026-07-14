#!/usr/bin/env bash
# =============================================================================
# 19_transrate_score.sh — Stage 4 wrapper for TransRate via Docker.
#
# The Bioconda `transrate` package was dropped in 2026-07 (Ruby 2.2 became
# unresolvable). We invoke TransRate from the arnaudmeng Docker image,
# forcing linux/amd64 emulation on Apple Silicon.
#
# The container command (mode 'both' = reference + reads in one pass):
#
#     transrate --assembly  /work/contigs.fasta \
#               --reference /work/test_nuc.fasta \
#               --left  /work/R1.fq --right /work/R2.fq \
#               --output    /work/transrate_out \
#               --threads   ${THREADS}
#
# Path model:
#   Host workdir  ($PWD)            <->  /work    inside the container
#   Host scratch  ($SCRATCH)        <->  /scratch inside the container
# TransRate writes .csv + .blast into /work/transrate_out/<query_stem>/.
# We keep contigs.fasta as an anchor via a symlink inside the scratch mount.
#
# Snakemake bindings expected:
#   snakemake_input[contigs, r1, r2, test_nuc]
#   snakemake_output[contigs_csv, assemblies_csv, summary]
#   snakemake_params[mode, sanitize_reads, docker_image, docker_platform]
#   snakemake[threads]
#   snakemake_log[0]
#   snakemake_wildcards[strategy, fold_id, coverage, assembler]
# =============================================================================
set -euo pipefail

LOG="${snakemake_log[0]}"
mkdir -p "$(dirname "$LOG")"
exec > >(tee -a "$LOG") 2>&1

CONTIGS="${snakemake_input[contigs]}"
R1_GZ="${snakemake_input[r1]}"
R2_GZ="${snakemake_input[r2]}"
TEST_NUC="${snakemake_input[test_nuc]}"
CONTIGS_CSV="${snakemake_output[contigs_csv]}"
ASSEMBLIES_CSV="${snakemake_output[assemblies_csv]}"
SUMMARY="${snakemake_output[summary]}"
MODE="${snakemake_params[mode]}"
SANITIZE="${snakemake_params[sanitize_reads]}"
DOCKER_IMAGE="${snakemake_params[docker_image]}"
DOCKER_PLATFORM="${snakemake_params[docker_platform]}"
THREADS="${snakemake[threads]}"

# Absolute host paths (Docker needs them for volume mounts)
HOST_WORKDIR="$(pwd)"
# STEM controls the leaf subdir TransRate creates under --output. We hard-code
# it to "transrate" so the emitted paths land under
#     <output_parent>/transrate/{contigs,assemblies}.csv
# which matches the Snakemake rule's declared outputs. The assembler identity
# (trinity/rnaspades/rnabloom) is already encoded upstream in --output's parent.
STEM="transrate"

# ---- Precheck: docker installed and running ---------------------------------
if ! command -v docker >/dev/null 2>&1; then
    echo "ERROR: docker CLI not found on PATH. Install Docker Desktop."; exit 10
fi
if ! docker info >/dev/null 2>&1; then
    echo "ERROR: docker daemon not reachable. Start Docker Desktop."; exit 11
fi

# ---- Scratch mount for decompressed reads + a contigs symlink ---------------
SCRATCH_HOST="$(mktemp -d "${TMPDIR:-/tmp}/transrate_${STEM}_XXXXXX")"
trap 'rm -rf "$SCRATCH_HOST"' EXIT

R1_PLAIN_HOST="${SCRATCH_HOST}/${STEM}_R1.fq"
R2_PLAIN_HOST="${SCRATCH_HOST}/${STEM}_R2.fq"

echo "[$(date -u +%FT%TZ)] TransRate wrapper (mode=$MODE, docker)"
echo "  contigs      : $CONTIGS"
echo "  test_nuc     : $TEST_NUC"
echo "  R1 (gz)      : $R1_GZ"
echo "  R2 (gz)      : $R2_GZ"
echo "  scratch (host): $SCRATCH_HOST"
echo "  threads      : $THREADS"
echo "  sanitize     : $SANITIZE"
echo "  image        : $DOCKER_IMAGE"
echo "  platform     : $DOCKER_PLATFORM"

echo "  Decompressing R1/R2 (pigz -dc)..."
pigz -dc "$R1_GZ" > "$R1_PLAIN_HOST"
pigz -dc "$R2_GZ" > "$R2_PLAIN_HOST"

# ---- Optional sanitize (seqkit sana | seqkit pair) --------------------------
# Prevents TransRate's SNAP-alignment "Unmatched read IDs" failure by:
#   1) seqkit sana : drop or repair broken single-line FASTQ records
#   2) seqkit pair : keep only reads whose IDs appear in BOTH R1 and R2
#
# seqkit pair's output naming varies by version (v2.5: <basename>.paired.<ext>;
# v2.8+: <basename>.<ext> in the -O directory, no ".paired" infix). We probe
# multiple naming conventions rather than hard-coding one.
if [[ "$SANITIZE" == "True" || "$SANITIZE" == "true" ]]; then
    echo "  Sanitizing reads (seqkit sana | seqkit pair)..."
    SANA_DIR="${SCRATCH_HOST}/sana"
    mkdir -p "$SANA_DIR/paired"  # seqkit pair -O silently no-ops if dir missing

    # ---- Step 1: seqkit sana — repair broken FASTQ records ------------------
    # NB: no --quiet, so any real error surfaces in the log.
    echo "  [sana] R1 -> ${SANA_DIR}/R1.fq"
    seqkit sana -j "$THREADS" "$R1_PLAIN_HOST" -o "${SANA_DIR}/R1.fq"
    echo "  [sana] R2 -> ${SANA_DIR}/R2.fq"
    seqkit sana -j "$THREADS" "$R2_PLAIN_HOST" -o "${SANA_DIR}/R2.fq"

    N_SANA_R1=$(( $(wc -l < "${SANA_DIR}/R1.fq" 2>/dev/null || echo 0) / 4 ))
    N_SANA_R2=$(( $(wc -l < "${SANA_DIR}/R2.fq" 2>/dev/null || echo 0) / 4 ))
    echo "  [sana] post: R1=$N_SANA_R1  R2=$N_SANA_R2 reads"
    if (( N_SANA_R1 == 0 || N_SANA_R2 == 0 )); then
        echo "ERROR: seqkit sana produced empty output"; exit 4
    fi

    # ---- Strip /1 /2 read-ID suffixes from FASTQ headers --------------------
    # ART emits read IDs like `@N00932-292/1` and `@N00932-292/2`; seqkit pair
    # matches by full ID, so `.../1` never equals `.../2` -> 0 pairs. Strip the
    # suffix from the header line (line 1 of every 4-line FASTQ record) only.
    # Using awk with `NR%4==1` guarantees quality strings that happen to end
    # in `/1` or `/2` are untouched.
    echo "  [strip] removing /1 /2 suffixes from read IDs..."
    awk 'NR%4==1 { sub(/\/[12]$/, "") } { print }' \
        "${SANA_DIR}/R1.fq" > "${SANA_DIR}/R1_stripped.fq"
    awk 'NR%4==1 { sub(/\/[12]$/, "") } { print }' \
        "${SANA_DIR}/R2.fq" > "${SANA_DIR}/R2_stripped.fq"

    # ---- Step 2: seqkit pair — keep only matched-ID reads -------------------
    echo "  [pair] output dir: ${SANA_DIR}/paired"
    seqkit pair -j "$THREADS" \
                -1 "${SANA_DIR}/R1_stripped.fq" \
                -2 "${SANA_DIR}/R2_stripped.fq" \
                -O "${SANA_DIR}/paired"

    echo "  [pair] directory listing after seqkit pair:"
    ls -la "${SANA_DIR}/paired/" || true

    # Locate the paired outputs across seqkit versions:
    #   v2.5:   <basename>.paired.<ext>
    #   v2.8+:  <basename>.<ext> in the -O directory
    #   fallback: any *.f?q file in the -O dir, sorted alphabetically
    paired_r1=""; paired_r2=""
    for candidate in "${SANA_DIR}/paired/R1_stripped.paired.fq" \
                     "${SANA_DIR}/paired/R1_stripped_paired.fq" \
                     "${SANA_DIR}/paired/R1_stripped.fq" \
                     "${SANA_DIR}/paired/R1.paired.fq" \
                     "${SANA_DIR}/paired/R1_paired.fq" \
                     "${SANA_DIR}/paired/R1.fq"; do
        [[ -s "$candidate" ]] && paired_r1="$candidate" && break
    done
    for candidate in "${SANA_DIR}/paired/R2_stripped.paired.fq" \
                     "${SANA_DIR}/paired/R2_stripped_paired.fq" \
                     "${SANA_DIR}/paired/R2_stripped.fq" \
                     "${SANA_DIR}/paired/R2.paired.fq" \
                     "${SANA_DIR}/paired/R2_paired.fq" \
                     "${SANA_DIR}/paired/R2.fq"; do
        [[ -s "$candidate" ]] && paired_r2="$candidate" && break
    done

    # Fallback: any fastq file present under -O directory
    if [[ -z "$paired_r1" ]]; then
        paired_r1=$(find "${SANA_DIR}/paired" -maxdepth 1 -type f \
                    \( -name '*R1*.f*q' -o -name '*_1*.f*q' \) 2>/dev/null | head -1)
    fi
    if [[ -z "$paired_r2" ]]; then
        paired_r2=$(find "${SANA_DIR}/paired" -maxdepth 1 -type f \
                    \( -name '*R2*.f*q' -o -name '*_2*.f*q' \) 2>/dev/null | head -1)
    fi

    if [[ -z "$paired_r1" || -z "$paired_r2" ]]; then
        echo "ERROR: seqkit pair emitted no paired outputs (likely all reads unmatched)." >&2
        echo "       sana R1=$N_SANA_R1  sana R2=$N_SANA_R2" >&2
        echo "       Falling back to unpaired reads — TransRate may still tolerate this." >&2
        mv "${SANA_DIR}/R1.fq" "$R1_PLAIN_HOST"
        mv "${SANA_DIR}/R2.fq" "$R2_PLAIN_HOST"
    else
        mv "$paired_r1" "$R1_PLAIN_HOST"
        mv "$paired_r2" "$R2_PLAIN_HOST"
    fi
    rm -rf "$SANA_DIR"
    [[ -s "$R1_PLAIN_HOST" && -s "$R2_PLAIN_HOST" ]] || \
        { echo "ERROR: sanitized reads are empty"; exit 4; }
    N_PAIR_R1=$(( $(wc -l < "$R1_PLAIN_HOST") / 4 ))
    echo "  [sanitize] final read count per mate: $N_PAIR_R1"
fi

# ---- Translate host paths -> in-container paths -----------------------------
# Two mounts: $HOST_WORKDIR -> /work  and  $SCRATCH_HOST -> /scratch
# `realpath --relative-to` may be missing on older macOS coreutils; use python.
_rel_to_workdir() {
    python3 -c "import os,sys; print(os.path.relpath(sys.argv[1], sys.argv[2]))" \
        "$1" "$HOST_WORKDIR"
}

CONTIGS_INSIDE="/work/$(_rel_to_workdir "$CONTIGS")"
TEST_NUC_INSIDE="/work/$(_rel_to_workdir "$TEST_NUC")"
TR_OUTPUT_PARENT_HOST="$(dirname "$(dirname "$CONTIGS_CSV")")"     # .../transrate/.. = the assembler dir
TR_OUTPUT_PARENT_INSIDE="/work/$(_rel_to_workdir "$TR_OUTPUT_PARENT_HOST")"
R1_INSIDE="/scratch/$(basename "$R1_PLAIN_HOST")"
R2_INSIDE="/scratch/$(basename "$R2_PLAIN_HOST")"

# TransRate writes to <output>/<query_stem>/{contigs,assemblies}.csv.
# We want the leaf subdir to be literally "transrate" (matches Snakemake
# outputs) and --output to point at the assembler directory.
#
# The assembly is copied (not symlinked!) into the scratch mount so it exists
# INSIDE the container at /scratch/transrate.fa. A host-side symlink pointing
# to an absolute host path fails inside the container because that path is not
# mounted. cp costs a few KB of I/O per assembly, negligible.
QUERY_LINK_HOST="${SCRATCH_HOST}/${STEM}.fa"
cp "$CONTIGS" "$QUERY_LINK_HOST"
QUERY_LINK_INSIDE="/scratch/${STEM}.fa"

# ---- Build the TransRate command line ---------------------------------------
case "$MODE" in
    reference)
        TR_CMD=( transrate --assembly "$QUERY_LINK_INSIDE" --reference "$TEST_NUC_INSIDE"
                 --output "$TR_OUTPUT_PARENT_INSIDE" --threads "$THREADS" )
        ;;
    reads)
        TR_CMD=( transrate --assembly "$QUERY_LINK_INSIDE"
                 --left "$R1_INSIDE" --right "$R2_INSIDE"
                 --output "$TR_OUTPUT_PARENT_INSIDE" --threads "$THREADS" )
        ;;
    both)
        TR_CMD=( transrate --assembly "$QUERY_LINK_INSIDE" --reference "$TEST_NUC_INSIDE"
                 --left "$R1_INSIDE" --right "$R2_INSIDE"
                 --output "$TR_OUTPUT_PARENT_INSIDE" --threads "$THREADS" )
        ;;
    *)
        echo "ERROR: unknown transrate mode '$MODE'"; exit 5
        ;;
esac

# TransRate 1.0.3 refuses to run if `<--output>/assemblies.csv` already exists
# (error: "assemblies.csv would be overwritten ..."). Under Snakemake's
# retry-after-failure model, a prior partial run may leave that file behind
# because it's OUTSIDE the rule's declared outputs (Snakemake only cleans
# rule-declared outputs on failure). Clean it up pre-emptively, plus any
# other TransRate artefacts at the --output level that could trip the check.
TR_OUTPUT_LEVEL_STRAYS=(
    "${TR_OUTPUT_PARENT_HOST}/assemblies.csv"
    "${TR_OUTPUT_PARENT_HOST}/contigs.csv"
    "${HOST_WORKDIR}/assemblies.csv"       # workdir-root fallout from cwd emission
    "${HOST_WORKDIR}/contigs.csv"
)
for stray in "${TR_OUTPUT_LEVEL_STRAYS[@]}"; do
    if [[ -e "$stray" ]]; then
        echo "[pre-clean] removing stray from previous run: $stray"
        rm -f "$stray"
    fi
done

DOCKER_CMD=(
    docker run --rm
        --platform "$DOCKER_PLATFORM"
        -v "$HOST_WORKDIR:/work"
        -v "$SCRATCH_HOST:/scratch"
        -w /work
        -u "$(id -u):$(id -g)"
        "$DOCKER_IMAGE"
        "${TR_CMD[@]}"
)
echo "  docker cmd   : ${DOCKER_CMD[*]}"

t_start=$(date +%s)
"${DOCKER_CMD[@]}"
t_end=$(date +%s)
elapsed=$(( t_end - t_start ))

# ---- Rescue TransRate CLI output locations ----------------------------------
# TransRate 1.0.3 emits:
#   contigs.csv     -> <--output>/<query_stem>/contigs.csv  (canonical, matches
#                       Snakemake outputs because STEM="transrate")
#   assemblies.csv  -> <--output>/assemblies.csv            (WRONG level: needs
#                       to be moved into the <query_stem>/ subdir)
# Additionally, some builds spill assemblies.csv into the CWD (=$HOST_WORKDIR).
# Try each candidate location and move to canonical.
_rescue() {
    local canonical="$1"; shift
    for src in "$@"; do
        if [[ ! -s "$canonical" && -s "$src" ]]; then
            mkdir -p "$(dirname "$canonical")"
            mv "$src" "$canonical"
            echo "[info] Rescued $(basename "$canonical") from $src"
            return 0
        fi
    done
}
_rescue "$ASSEMBLIES_CSV" \
        "${TR_OUTPUT_PARENT_HOST}/assemblies.csv" \
        "${HOST_WORKDIR}/assemblies.csv"
_rescue "$CONTIGS_CSV" \
        "${TR_OUTPUT_PARENT_HOST}/contigs.csv" \
        "${HOST_WORKDIR}/contigs.csv"

# ---- Verify output files -----------------------------------------------------
[[ -s "$CONTIGS_CSV"    ]] || { echo "ERROR: missing $CONTIGS_CSV";    exit 6; }
[[ -s "$ASSEMBLIES_CSV" ]] || { echo "ERROR: missing $ASSEMBLIES_CSV"; exit 6; }

# ---- Extract headline metrics from assemblies.csv ---------------------------
python3 - <<PY > "$SUMMARY"
import csv
with open("$ASSEMBLIES_CSV") as fh:
    reader = csv.DictReader(fh)
    row    = next(reader, {}) or {}

def g(k, default=""):
    return row.get(k, default) or default

def emit(k, v): print(f"{k}\t{v}")
emit("key", "value")
emit("mode",             "$MODE")
emit("strategy",         "${snakemake_wildcards[strategy]}")
emit("fold_id",          "${snakemake_wildcards[fold_id]}")
emit("coverage",         "${snakemake_wildcards[coverage]}")
emit("assembler",        "${snakemake_wildcards[assembler]}")
emit("threads",          "$THREADS")
emit("elapsed_seconds",  "$elapsed")
emit("docker_image",     "$DOCKER_IMAGE")
# Read-side headline metrics (mode reads/both):
emit("transrate_score",  g("score"))
emit("p_good_contigs",   g("p_good_mapping") or g("p_good_contigs"))
# Reference-side headline metrics (mode reference/both):
emit("ref_coverage_pct", g("reference_coverage"))
emit("n_ref_hits",       g("n_refs_with_CRBB"))
# Assembly-side stats (always present):
emit("n_seqs",           g("n_seqs"))
emit("smallest",         g("smallest"))
emit("largest",          g("largest"))
emit("n_bases",          g("n_bases"))
emit("mean_len",         g("mean_len"))
emit("n50",              g("n50"))
emit("n90",              g("n90"))
PY

echo "[$(date -u +%FT%TZ)] done. elapsed=${elapsed}s"
