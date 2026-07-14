#!/usr/bin/env python3
"""15_build_assembly_index.py — Stage 4 checkpoint helper.

Reads simulation_manifest.tsv from Stage 3 and expands each row into N rows
(one per enabled assembler), producing assembly_index.tsv — the flat driver
that Stage 4's build_assembly_manifest depends on via checkpoint.

Columns of assembly_index.tsv:
    strategy fold_id fold_index held_out_label coverage
    assembler reads_r1 reads_r2 test_nuc train_ref is_baseline notes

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

SIM_MANIFEST = str(snakemake.input.sim_manifest)
OUT_INDEX    = str(snakemake.output.index)
LOG_PATH     = str(snakemake.log)
ASSEMBLERS   = list(snakemake.params.assemblers)

INDEX_COLUMNS = [
    "strategy", "fold_id", "fold_index", "held_out_label", "coverage",
    "assembler", "reads_r1", "reads_r2", "test_nuc", "train_ref",
    "is_baseline", "notes",
]


def log(msg: str) -> None:
    Path(LOG_PATH).parent.mkdir(parents=True, exist_ok=True)
    with open(LOG_PATH, "a") as fh:
        fh.write(msg.rstrip() + "\n")


def _resolve_test_nuc(row: dict) -> str:
    """Rebuild the test_nuc path from strategy/fold_id.

    Etapa 2 emits splits under a strategy-specific layout:
      s0_vfold_random -> results/02_sampling/{v}/s0_vfold_random/splits/{fold_id}/test_nuc.fasta
      s1_loso         -> results/02_sampling/{v}/s1_loso/splits/{fold_id}/test_nuc.fasta
      s3_nri          -> results/02_sampling/{v}/s3_nri/splits/{fold_id}/test_nuc.fasta
    All three follow the same pattern, so we don't need per-strategy logic.
    Snakemake substitutes {version} at rule-evaluation time; we just derive
    it from the manifest's directory.
    """
    # Manifest path: results/03_simulation/{version}/simulation_manifest.tsv
    version = Path(SIM_MANIFEST).parts[-2]
    return (
        f"results/02_sampling/{version}/{row['strategy']}/"
        f"splits/{row['fold_id']}/test_nuc.fasta"
    )


def main() -> int:
    Path(OUT_INDEX).parent.mkdir(parents=True, exist_ok=True)

    if not ASSEMBLERS:
        log("[FAIL] no assemblers enabled in config.assembly.assemblers")
        return 2

    log(f"[info] reading {SIM_MANIFEST}")
    log(f"[info] assemblers to expand: {ASSEMBLERS}")

    n_in = 0
    n_out = 0
    with open(SIM_MANIFEST) as ifh, open(OUT_INDEX, "w", newline="") as ofh:
        reader = csv.DictReader(ifh, delimiter="\t")
        writer = csv.DictWriter(ofh, fieldnames=INDEX_COLUMNS, delimiter="\t")
        writer.writeheader()

        for row in reader:
            n_in += 1
            test_nuc = _resolve_test_nuc(row)
            for asm in ASSEMBLERS:
                writer.writerow({
                    "strategy":       row["strategy"],
                    "fold_id":        row["fold_id"],
                    "fold_index":     row["fold_index"],
                    "held_out_label": row["held_out_label"],
                    "coverage":       row["coverage"],
                    "assembler":      asm,
                    "reads_r1":       row["reads_r1"],
                    "reads_r2":       row["reads_r2"],
                    "test_nuc":       test_nuc,
                    "train_ref":      row["train_ref"],
                    "is_baseline":    row["is_baseline"],
                    "notes":          row["notes"],
                })
                n_out += 1

    log(f"[done] read {n_in} simulation rows, wrote {n_out} assembly jobs "
        f"({len(ASSEMBLERS)} assemblers x {n_in} folds)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
