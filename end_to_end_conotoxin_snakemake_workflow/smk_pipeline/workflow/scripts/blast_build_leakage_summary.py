#!/usr/bin/env python3
"""blast_build_leakage_summary.py

Stage 5 - concatenate 120 per-(fold, assembler) leakage_row.tsv files into
a single leakage_summary.tsv, whose schema is a drop-in input to the
legacy LOSO_metrics_core.R::three_way_classify() function.

Schema (identical to Train_LOSO_pipeline.sh's leakage_summary.tsv):
    assembly    held_out_sf    total_hits    hits_pident90_qcov80

Reproducibility rules:
  * Rows are emitted in a deterministic sorted order (by assembly key).
  * A sha256 of the final TSV is written next to it.
  * The union of assembly keys is validated against the expected count
    (120 for the canonical run, or whatever len(input.rows) is).

Snakemake invocation (script: directive):
    snakemake.input.rows     -- list of 120 leakage_row.tsv paths
    snakemake.output.summary -- results/05_accuracy/{v}/leakage_summary.tsv
    snakemake.output.sha256

CLI fallback:
    blast_build_leakage_summary.py <out_summary> <sha256_file> row1.tsv row2.tsv ...
"""

# No `from __future__ import annotations` — Snakemake's `script:` preamble
# would push it past the first-statement position (see snakemake_script_gotchas).
# Python 3.9+ supports PEP 585 generics natively.

import argparse
import hashlib
import os
import sys
from pathlib import Path

HEADER = "assembly\theld_out_sf\ttotal_hits\thits_pident90_qcov80"


def read_row(path: str) -> tuple[str, str, int, int]:
    """Parse one leakage_row.tsv (header + one data line)."""
    with open(path, "r", encoding="utf-8") as fh:
        lines = [ln.rstrip("\n") for ln in fh if ln.strip()]
    if len(lines) != 2:
        raise ValueError(
            f"Expected exactly 1 header + 1 data line in {path}, got {len(lines)}"
        )
    if lines[0] != HEADER:
        raise ValueError(
            f"Header mismatch in {path}\nexpected: {HEADER}\ngot:      {lines[0]}"
        )
    fields = lines[1].split("\t")
    if len(fields) != 4:
        raise ValueError(f"Malformed data row in {path}: {lines[1]!r}")
    assembly, held_out, n_total_s, n_high_s = fields
    return assembly, held_out, int(n_total_s), int(n_high_s)


def build_summary(rows: list[str], out_summary: str, out_sha256: str) -> None:
    parsed = [read_row(p) for p in rows]

    # Duplicate assembly keys would silently double-count in three_way_classify;
    # fail loudly.
    keys = [r[0] for r in parsed]
    if len(set(keys)) != len(keys):
        dupes = sorted({k for k in keys if keys.count(k) > 1})
        raise ValueError(f"Duplicate assembly keys in leakage rows: {dupes}")

    parsed.sort(key=lambda r: r[0])   # deterministic ordering

    Path(os.path.dirname(out_summary) or ".").mkdir(parents=True, exist_ok=True)
    with open(out_summary, "w", encoding="utf-8") as fh:
        fh.write(HEADER + "\n")
        for assembly, held_out, n_total, n_high in parsed:
            fh.write(f"{assembly}\t{held_out}\t{n_total}\t{n_high}\n")

    h = hashlib.sha256()
    with open(out_summary, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    with open(out_sha256, "w", encoding="utf-8") as fh:
        fh.write(f"{h.hexdigest()}  {os.path.basename(out_summary)}\n")

    print(f"OK  build_leakage_summary  n_rows={len(parsed)}  "
          f"sha256={h.hexdigest()[:12]}...", file=sys.stderr)


def _cli() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("out_summary")
    p.add_argument("out_sha256")
    p.add_argument("rows", nargs="+")
    return p.parse_args()


if __name__ == "__main__":
    try:
        snakemake  # type: ignore[name-defined]
        build_summary(
            rows        = list(snakemake.input.rows),      # noqa: F821
            out_summary = str(snakemake.output.summary),   # noqa: F821
            out_sha256  = str(snakemake.output.sha256),    # noqa: F821
        )
    except NameError:
        args = _cli()
        build_summary(args.rows, args.out_summary, args.out_sha256)
