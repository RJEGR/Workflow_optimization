#!/usr/bin/env python3
"""10_build_sim_index.py — Stage 3 checkpoint helper.

Reads the enabled Stage-2 sampling manifests and emits a flat
`sim_index.tsv` listing every (strategy, fold_id, coverage) simulation
job the DAG needs to run.

Called by Snakemake as a script; expects:
    snakemake.input.{s0,s1,s3}   - Stage-2 manifest paths (or []) if disabled
    snakemake.output.index       - path to sim_index.tsv
    snakemake.params.canonical_cov, titration_on, titration_cov, titration_str

Columns of sim_index.tsv:
    strategy fold_id fold_index held_out_label sampling_seed
    n_test coverage train_ref test_nuc reads_dir is_baseline notes

NOTE: No `from __future__ import annotations` — Snakemake's `script:` directive
prepends the injected `snakemake` object at the very top of the module before
execution, which pushes the `__future__` import past the "beginning of file"
requirement and raises SyntaxError. Since our target Python is 3.11+, built-in
generics (list[str], dict[str, str]) work natively without the import.
"""

import csv
import os
import sys
from pathlib import Path

# -----------------------------------------------------------------------------
# Snakemake I/O
# -----------------------------------------------------------------------------
snakemake = globals()["snakemake"]  # provided by the Snakemake runner
INPUTS = {
    "s0_vfold_random": snakemake.input.s0,
    "s1_loso":         snakemake.input.s1,
    "s3_nri":          snakemake.input.s3,
}
OUT_INDEX = str(snakemake.output.index)
LOG_PATH  = str(snakemake.log)

CANONICAL_COV = int(snakemake.params.canonical_cov)
TITRATION_ON  = bool(snakemake.params.titration_on)
TITRATION_COV = [int(c) for c in snakemake.params.titration_cov]
TITRATION_STR = list(snakemake.params.titration_str)


def log(msg: str) -> None:
    with open(LOG_PATH, "a") as fh:
        fh.write(msg.rstrip() + "\n")


def _coverages_for(strategy: str) -> list[int]:
    """Coverages this strategy contributes to the sim_index.

    Canonical DAG: always {CANONICAL_COV}.
    Titration ON: additionally sweep TITRATION_COV for strategies in TITRATION_STR.
    """
    if TITRATION_ON and strategy in TITRATION_STR:
        return sorted(set(TITRATION_COV) | {CANONICAL_COV})
    return [CANONICAL_COV]


def main() -> int:
    Path(OUT_INDEX).parent.mkdir(parents=True, exist_ok=True)
    Path(LOG_PATH).parent.mkdir(parents=True, exist_ok=True)

    header = [
        "strategy", "fold_id", "fold_index", "held_out_label", "sampling_seed",
        "n_test", "coverage", "train_ref", "test_nuc", "reads_dir",
        "is_baseline", "notes",
    ]
    n_rows = 0
    n_by_strategy: dict[str, int] = {}

    with open(OUT_INDEX, "w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=header, delimiter="\t")
        writer.writeheader()

        for strategy, manifest_paths in INPUTS.items():
            # Snakemake passes [] for a disabled strategy; also handle "" for safety.
            if not manifest_paths:
                log(f"[{strategy}] disabled; skipping.")
                continue
            manifest = manifest_paths if isinstance(manifest_paths, str) else str(manifest_paths[0])
            if not os.path.isfile(manifest):
                log(f"[{strategy}] manifest missing: {manifest}")
                return 2

            covs = _coverages_for(strategy)
            log(f"[{strategy}] reading {manifest} — coverages={covs}")

            with open(manifest) as fh:
                reader = csv.DictReader(fh, delimiter="\t")
                for row in reader:
                    for cov in covs:
                        reads_dir = (
                            f"results/03_simulation/{{version}}/{strategy}/"
                            f"{row['fold_id']}/cov{cov}/reads"
                        )
                        writer.writerow({
                            "strategy":       strategy,
                            "fold_id":        row["fold_id"],
                            "fold_index":     row["fold_index"],
                            "held_out_label": row["held_out_label"],
                            "sampling_seed":  row["seed"],
                            "n_test":         row["n_test"],
                            "coverage":       cov,
                            "train_ref":      os.path.abspath(row["train_nuc"]),
                            "test_nuc":       os.path.abspath(row["test_nuc"]),
                            "reads_dir":      reads_dir,
                            "is_baseline":    row["is_baseline"],
                            "notes":          row["notes"],
                        })
                        n_rows += 1
                        n_by_strategy[strategy] = n_by_strategy.get(strategy, 0) + 1

    log(f"[done] wrote {n_rows} rows to {OUT_INDEX}")
    for strat, n in sorted(n_by_strategy.items()):
        log(f"       {strat}: {n} simulation jobs")
    return 0


if __name__ == "__main__":
    sys.exit(main())
