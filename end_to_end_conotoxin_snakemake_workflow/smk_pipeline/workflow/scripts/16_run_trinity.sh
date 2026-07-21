#!/usr/bin/env bash
# =============================================================================
# 16_run_trinity.sh — Stage 4 wrapper for Trinity via Docker.
#
# Trinity is invoked inside biocontainers/trinityrnaseq:v2.6.6dfsg-6-deb_cv1
# because the Bioconda solve is broken on Apple Silicon (goseq/GO.db
# post-link segfault). The image is Debian buster-backports based, Trinity
# 2.6.6 (2018) — old but stable. Fixes bug B1 of the legacy Run_trinity.sh
# (memory/CPU now flow from config, no hardcoded 100G / 24 CPU).
#
# Canonical CLI:
#
#     Trinity --seqType fq \
#             --left  /work/R1.fq.gz --right /work/R2.fq.gz \
#             --max_memory ${MEM_GB}G  --CPU ${THREADS} \
#             --no_normalize_reads \
#             --output  /work/OUTDIR/Trinity_out_dir \
#             --full_cleanup
#
# Path model (identical to 19_transrate_score.sh):
#   Host workdir  ($PWD)     <->  /work    inside container
#   Host scratch  ($SCRATCH) <->  /scratch inside container
#
# Snakemake bindings expected:
#   snakemake_input[r1, r2]
#   snakemake_output[contigs, summary]
#   snakemake_params[max_memory_gb, docker_image, docker_platform]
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
DOCKER_IMAGE="${snakemake_params[docker_image]}"
DOCKER_PLATFORM="${snakemake_params[docker_platform]}"
THREADS="${snakemake[threads]}"

OUTDIR_HOST="$(dirname "$CONTIGS_OUT")"
mkdir -p "$OUTDIR_HOST"

HOST_WORKDIR="$(pwd)"

# ---- Docker precheck --------------------------------------------------------
if ! command -v docker >/dev/null 2>&1; then
    echo "ERROR: docker CLI not found on PATH. Install Docker Desktop."; exit 10
fi
if ! docker info >/dev/null 2>&1; then
    echo "ERROR: docker daemon not reachable. Start Docker Desktop."; exit 11
fi

# ---- Path translation host -> container ------------------------------------
_rel_to_workdir() {
    python3 -c "import os,sys; print(os.path.relpath(sys.argv[1], sys.argv[2]))" \
        "$1" "$HOST_WORKDIR"
}
R1_INSIDE="/work/$(_rel_to_workdir "$R1")"
R2_INSIDE="/work/$(_rel_to_workdir "$R2")"
OUTDIR_INSIDE="/work/$(_rel_to_workdir "$OUTDIR_HOST")"

# Trinity requires the --output path to contain the substring 'trinity'
# (case-insensitive). We use "Trinity_out_dir" as the leaf, per the legacy
# convention. With --full_cleanup, the final assembly ends up at
#   ${OUTDIR}/Trinity_out_dir.Trinity.fasta
TRINITY_OUT_INSIDE="${OUTDIR_INSIDE}/Trinity_out_dir"
NATIVE_OUT_HOST="${OUTDIR_HOST}/Trinity_out_dir.Trinity.fasta"

echo "[$(date -u +%FT%TZ)] Trinity wrapper (docker)"
echo "  R1 (host)      : $R1"
echo "  R2 (host)      : $R2"
echo "  R1 (container) : $R1_INSIDE"
echo "  R2 (container) : $R2_INSIDE"
echo "  OUTDIR (host)  : $OUTDIR_HOST"
echo "  Trinity_out    : $TRINITY_OUT_INSIDE"
echo "  threads        : $THREADS"
echo "  max_mem        : ${MEM_GB}G"
echo "  image          : $DOCKER_IMAGE"
echo "  platform       : $DOCKER_PLATFORM"

TRINITY_CMD=(
    Trinity
      --seqType fq
      --left  "$R1_INSIDE"
      --right "$R2_INSIDE"
      --max_memory "${MEM_GB}G"
      --CPU "$THREADS"
      --no_normalize_reads
      --output "$TRINITY_OUT_INSIDE"
      --full_cleanup
)

DOCKER_CMD=(
    docker run --rm
        --platform "$DOCKER_PLATFORM"
        -v "$HOST_WORKDIR:/work"
        -w /work
        -u "$(id -u):$(id -g)"
        "$DOCKER_IMAGE"
        "${TRINITY_CMD[@]}"
)
echo "  docker cmd     : ${DOCKER_CMD[*]}"

# Trinity 2.6.6 has a known bug where the final `get_Trinity_gene_to_trans_map.pl`
# helper exits non-zero (or the trailing `--full_cleanup` step does), *after* the
# assembly FASTA has already been written correctly. We therefore capture the
# exit code without letting `set -e` kill the wrapper, then decide based on the
# actual output artifact.
t_start=$(date +%s)
set +e
"${DOCKER_CMD[@]}"
DOCKER_RC=$?
set -e
t_end=$(date +%s)
elapsed=$(( t_end - t_start ))
echo "  docker exit code: $DOCKER_RC"

# Locate the native output. Trinity emits it either at <TRINITY_OUT>.Trinity.fasta
# (with --full_cleanup) or under the run dir itself.
# NB: `find ... | head -1` under pipefail can trip on SIGPIPE (head closes the
# pipe early); we defuse it with a subshell + fallback.
if [[ ! -s "$NATIVE_OUT_HOST" ]]; then
    NATIVE_OUT_HOST=$( { find "$OUTDIR_HOST" -maxdepth 2 -type f -name '*Trinity*.fasta' \
                          -print -quit; } 2>/dev/null || true )
fi

if [[ -s "${NATIVE_OUT_HOST:-}" ]]; then
    if [[ "$DOCKER_RC" -ne 0 ]]; then
        echo "[warn] Trinity exited rc=$DOCKER_RC but assembly is present at" \
             "$NATIVE_OUT_HOST; treating as SUCCESS (known Trinity 2.6.6 bug" \
             "with the trailing gene_trans_map step under --full_cleanup)."
    fi
else
    echo "ERROR: Trinity produced no output fasta (docker rc=$DOCKER_RC)"
    exit 3
fi

mv "$NATIVE_OUT_HOST" "$CONTIGS_OUT"
rm -f "${OUTDIR_HOST}"/*.gene_trans_map 2>/dev/null || true

# ---- Emit run summary -------------------------------------------------------
N_CONTIGS=$(grep -c '^>' "$CONTIGS_OUT" || true)
N_BASES=$(awk 'BEGIN{s=0} !/^>/{s += length($0)} END{print s+0}' "$CONTIGS_OUT")

# Trinity version = the Docker image tag itself.
# The image is pinned in config.yaml, so its tag is authoritative and stable
# for provenance. Querying `Trinity --version` inside the container was
# fragile: Trinity 2.6.6 predates the --version flag, and the extra `docker
# run` cost ~30-60s per fold. We now derive the version from the image tag.
VERSION_STR="${DOCKER_IMAGE##*:}"
[[ -z "$VERSION_STR" || "$VERSION_STR" == "$DOCKER_IMAGE" ]] && VERSION_STR="unknown"

{
    printf "key\tvalue\n"
    printf "assembler\t%s\n"           "trinity"
    printf "assembler_version\t%s\n"   "$VERSION_STR"
    printf "docker_image\t%s\n"        "$DOCKER_IMAGE"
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
