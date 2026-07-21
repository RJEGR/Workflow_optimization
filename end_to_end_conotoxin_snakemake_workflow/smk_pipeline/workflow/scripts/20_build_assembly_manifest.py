#!/usr/bin/env python3
"""20_build_assembly_manifest.py — Stage 4 aggregator.

Reads assembly_index.tsv (checkpoint output) and joins it with every per-run
assembler summary + TransRate summary to emit the unified
assembly_manifest.tsv consumed by Stage 5.

Manifest schema (25 columns, contract with Stage 5):
    strategy fold_id fold_index held_out_label coverage
    assembler assembler_version threads max_memory_gb assembler_elapsed_s
    n_contigs n_bases contigs_fasta
    transrate_score p_good_contigs ref_coverage_pct n_ref_hits
    n50 n90 mean_len smallest largest
    transrate_dir train_ref is_baseline notes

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
    "strategy", "fold_id", "fold_index", "held_out_label", "coverage",
    "assembler", "assembler_version", "threads", "max_memory_gb",
    "assembler_elapsed_s",
    "n_contigs", "n_bases", "contigs_fasta",
    "transrate_score", "p_good_contigs", "ref_coverage_pct", "n_ref_hits",
    "n50", "n90", "mean_len", "smallest", "largest",
    "transrate_dir", "train_ref", "is_baseline", "notes",
]


def log(msg: str) -> None:
    Path(LOG_PATH).parent.mkdir(parents=True, exist_ok=True)
    with open(LOG_PATH, "a") as fh:
        fh.write(msg.rstrip() + "\n")


def _read_kv(path: str) -> dict:
    """Read a two-column key/value TSV emitted by our wrappers."""
    out = {}
    if not os.path.isfile(path):
        return out
    with open(path) as fh:
        header = fh.readline()   # 'key\tvalue'
        for line in fh:
            if not line.strip():
                continue
            k, _, v = line.rstrip("\n").partition("\t")
            out[k] = v
    return out


def main() -> int:
    Path(OUT_MANIFEST).parent.mkdir(parents=True, exist_ok=True)

    with open(INDEX_PATH) as fh:
        index_rows = list(csv.DictReader(fh, delimiter="\t"))

    parts = Path(OUT_MANIFEST).parts
    try:
        version_idx = parts.index("04_assembly") + 1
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
            strategy  = row["strategy"]
            fold_id   = row["fold_id"]
            coverage  = row["coverage"]
            assembler = row["assembler"]

            prefix = (
                f"results/04_assembly/{version}/{strategy}/"
                f"{fold_id}/cov{coverage}/{assembler}"
            )
            asm_summary_path = f"{prefix}/run.summary.tsv"
            tr_summary_path  = f"{prefix}/transrate/run.summary.tsv"
            transrate_dir    = f"{prefix}/transrate"
            contigs_fasta    = f"{prefix}/contigs.fasta"

            asm = _read_kv(asm_summary_path)
            tr  = _read_kv(tr_summary_path)

            if not asm:
                log(f"WARN: missing assembler summary {asm_summary_path}")
            if not tr:
                log(f"WARN: missing transrate summary {tr_summary_path}")

            writer.writerow({
                "strategy":            strategy,
                "fold_id":             fold_id,
                "fold_index":          row["fold_index"],
                "held_out_label":      row["held_out_label"],
                "coverage":            coverage,
                "assembler":           assembler,
                "assembler_version":   asm.get("assembler_version", ""),
                "threads":             asm.get("threads", ""),
                "max_memory_gb":       asm.get("max_memory_gb", ""),
                "assembler_elapsed_s": asm.get("elapsed_seconds", ""),
                "n_contigs":           asm.get("n_contigs", ""),
                "n_bases":             asm.get("n_bases", ""),
                "contigs_fasta":       contigs_fasta,
                "transrate_score":     tr.get("transrate_score", ""),
                "p_good_contigs":      tr.get("p_good_contigs", ""),
                "ref_coverage_pct":    tr.get("ref_coverage_pct", ""),
                "n_ref_hits":          tr.get("n_ref_hits", ""),
                "n50":                 tr.get("n50", ""),
                "n90":                 tr.get("n90", ""),
                "mean_len":            tr.get("mean_len", ""),
                "smallest":            tr.get("smallest", ""),
                "largest":             tr.get("largest", ""),
                "transrate_dir":       transrate_dir,
                "train_ref":           row["train_ref"],
                "is_baseline":         row["is_baseline"],
                "notes":               row["notes"],
            })
            n_written += 1

    log(f"[done] wrote {n_written} rows to {OUT_MANIFEST}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
