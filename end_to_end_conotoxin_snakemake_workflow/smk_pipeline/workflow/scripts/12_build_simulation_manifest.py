#!/usr/bin/env python3
"""12_build_simulation_manifest.py — Stage 3 aggregator.

Reads `sim_index.tsv` (checkpoint output) and joins it with every per-run
`art_run.summary.tsv` to emit the unified `simulation_manifest.tsv`
consumed by Stage 4.

Manifest schema (20 columns, contract with Stage 4):
    strategy fold_id fold_index held_out_label sampling_seed
    coverage art_seed art_profile read_length fragment_mean fragment_sd
    n_test_seqs n_test_seqs_eligible n_reads_upper n_reads_lower
    reads_r1 reads_r2 train_ref is_baseline notes

Note: n_reads_upper (naive ideal PE) and n_reads_lower (CDF-Normal-weighted
per transcript) are computed IN THE PER-RUN SUMMARY (11_simulate_reads.sh);
this aggregator does NOT recompute them. Empirically ART's output lands
between the two bounds — see 13_check_simulation_invariants.py for the
tolerance band.

NOTE: No `from __future__ import annotations` — Snakemake's `script:` directive
prepends the injected `snakemake` object before execution, which would push
the future import past the "beginning of file" requirement. Python 3.11+
supports built-in generics natively.
"""

import csv
import os
import sys
from pathlib import Path


snakemake = globals()["snakemake"]

INDEX_PATH   = str(snakemake.input.index)
OUT_MANIFEST = str(snakemake.output.manifest)
LOG_PATH     = str(snakemake.log)

MANIFEST_COLUMNS = [
    "strategy", "fold_id", "fold_index", "held_out_label", "sampling_seed",
    "coverage", "art_seed", "art_profile", "read_length",
    "fragment_mean", "fragment_sd",
    "n_test_seqs", "n_test_seqs_eligible",
    "n_reads_upper", "n_reads_lower",
    "reads_r1", "reads_r2",
    "train_ref", "is_baseline", "notes",
]


def log(msg: str) -> None:
    Path(LOG_PATH).parent.mkdir(parents=True, exist_ok=True)
    with open(LOG_PATH, "a") as fh:
        fh.write(msg.rstrip() + "\n")


def _read_kv_summary(path: str) -> dict[str, str]:
    """Read a two-column key/value TSV emitted by 11_simulate_reads.sh."""
    out: dict[str, str] = {}
    with open(path) as fh:
        next(fh)  # header
        for line in fh:
            if not line.strip():
                continue
            k, v = line.rstrip("\n").split("\t", 1)
            out[k] = v
    return out


def main() -> int:
    Path(OUT_MANIFEST).parent.mkdir(parents=True, exist_ok=True)

    with open(INDEX_PATH) as fh:
        index_rows = list(csv.DictReader(fh, delimiter="\t"))

    # Resolve wildcard `{version}` in the reads_dir field of the index.
    # We look at any per-run summary path to recover it; the version is not
    # a wildcard here because build_simulation_manifest itself is called with
    # a concrete {version}. Pull it from OUT_MANIFEST for consistency.
    parts = Path(OUT_MANIFEST).parts
    # results/03_simulation/{version}/simulation_manifest.tsv
    try:
        version_idx = parts.index("03_simulation") + 1
        version = parts[version_idx]
    except (ValueError, IndexError) as exc:
        log(f"ERROR: cannot infer version from {OUT_MANIFEST}: {exc}")
        return 2

    log(f"[info] version={version}  index={INDEX_PATH}  rows={len(index_rows)}")

    n_written = 0
    with open(OUT_MANIFEST, "w", newline="") as out_fh:
        writer = csv.DictWriter(out_fh, fieldnames=MANIFEST_COLUMNS, delimiter="\t")
        writer.writeheader()

        for row in index_rows:
            strategy = row["strategy"]
            fold_id  = row["fold_id"]
            coverage = row["coverage"]

            summary_path = (
                f"results/03_simulation/{version}/{strategy}/"
                f"{fold_id}/cov{coverage}/art_run.summary.tsv"
            )
            if not os.path.isfile(summary_path):
                log(f"ERROR: missing summary {summary_path}")
                return 3
            summ = _read_kv_summary(summary_path)

            r1 = (
                f"results/03_simulation/{version}/{strategy}/"
                f"{fold_id}/cov{coverage}/reads/{fold_id}_R1.fq.gz"
            )
            r2 = r1.replace("_R1.fq.gz", "_R2.fq.gz")

            writer.writerow({
                "strategy":             strategy,
                "fold_id":              fold_id,
                "fold_index":           row["fold_index"],
                "held_out_label":       row["held_out_label"],
                "sampling_seed":        row["sampling_seed"],
                "coverage":             coverage,
                "art_seed":             summ["art_seed"],
                "art_profile":          summ["art_profile"],
                "read_length":          summ["read_length"],
                "fragment_mean":        summ["mean_fragment"],
                "fragment_sd":          summ["sd_fragment"],
                "n_test_seqs":          summ["n_test_seqs"],
                "n_test_seqs_eligible": summ.get("n_test_seqs_eligible", ""),
                "n_reads_upper":        summ["n_reads_upper"],
                "n_reads_lower":        summ["n_reads_lower"],
                "reads_r1":             r1,
                "reads_r2":             r2,
                "train_ref":            row["train_ref"],
                "is_baseline":          row["is_baseline"],
                "notes":                row["notes"],
            })
            n_written += 1

    log(f"[done] wrote {n_written} rows to {OUT_MANIFEST}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
