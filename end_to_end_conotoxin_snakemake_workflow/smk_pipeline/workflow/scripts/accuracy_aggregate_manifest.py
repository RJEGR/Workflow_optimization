#!/usr/bin/env python3
"""accuracy_aggregate_manifest.py

Stage 5 - merge 120 per-(fold_id, assembler) accuracy_row.tsv files with the
25-column assembly_manifest.tsv inherited from Stage 4 to produce the final
44-column accuracy_manifest.tsv.

Output schema (44 cols, in exactly this order):
  # 25 inherited from Stage 4 (see memory: stage4_manifest_schema)
    strategy, fold_id, fold_index, held_out_label, coverage,
    assembler, assembler_version, threads, max_memory_gb, assembler_elapsed_s,
    n_contigs, n_bases, contigs_fasta,
    transrate_score, p_good_contigs, ref_coverage_pct, n_ref_hits,
    n50, n90, mean_len, smallest, largest,
    transrate_dir, train_ref, is_baseline, notes,
  # 19 added by Stage 5 (see accuracy_row.R OUT_COLS constant)
    n_train_hits_total, n_train_hits_high, input_n_seq_denominator,
    rawcontigs,
    TP, FP, FP_partial, FP_nohit, TP_refs, FN,
    precision, sensitivity, F1,
    FP_paralog, FP_spurious,
    precision_ood, precision_combined, CIF_assembly,
    grimm_type_1_flag, grimm_type_2_flag

Note: `n_contigs` (Stage 4) and `rawcontigs` (Stage 5, from TransRate contigs.csv)
should equal by construction. The invariants gate checks this in
qc_accuracy_invariants.py; we keep both here so a divergence surfaces
without silent overwrite.

Snakemake invocation:
    input:
        assembly_manifest = Stage 4 assembly_manifest.tsv
        rows              = list of 120 accuracy_row.tsv paths
    output:
        accuracy_manifest = results/05_accuracy/{v}/accuracy_manifest.tsv
        sha256            = accuracy_manifest.tsv.sha256

CLI fallback:
    accuracy_aggregate_manifest.py <assembly_manifest.tsv> \\
        <accuracy_manifest.tsv> <sha256_file> row1.tsv row2.tsv ...
"""

# No `from __future__ import annotations` — Snakemake's `script:` preamble
# would push it past the first-statement position (see snakemake_script_gotchas).

import argparse
import csv
import hashlib
import os
import sys
from pathlib import Path

STAGE4_COLS = [
    "strategy", "fold_id", "fold_index", "held_out_label", "coverage",
    "assembler", "assembler_version", "threads", "max_memory_gb",
    "assembler_elapsed_s",
    "n_contigs", "n_bases", "contigs_fasta",
    "transrate_score", "p_good_contigs", "ref_coverage_pct", "n_ref_hits",
    "n50", "n90", "mean_len", "smallest", "largest",
    "transrate_dir", "train_ref", "is_baseline", "notes",
]

STAGE5_COLS = [
    "n_train_hits_total", "n_train_hits_high", "input_n_seq_denominator",
    "rawcontigs",
    "TP", "FP", "FP_partial", "FP_nohit", "TP_refs", "FN",
    "precision", "sensitivity", "F1",
    "FP_paralog", "FP_spurious",
    "precision_ood", "precision_combined", "CIF_assembly",
    "grimm_type_1_flag", "grimm_type_2_flag",
]

# The Stage 5 row files always include (fold_id, assembler, strategy) as the
# first three columns for join purposes; those are dropped when merging so
# they don't duplicate their Stage 4 counterparts.
ROW_JOIN_KEYS = ("fold_id", "assembler", "strategy")


def read_tsv(path: str) -> tuple[list[str], list[dict]]:
    with open(path, "r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        return list(reader.fieldnames or []), list(reader)


def merge(assembly_manifest: str,
          rows:              list[str],
          out_manifest:      str,
          out_sha256:        str) -> None:

    a_cols, a_rows = read_tsv(assembly_manifest)
    missing = [c for c in STAGE4_COLS if c not in a_cols]
    if missing:
        raise ValueError(
            f"assembly_manifest.tsv missing Stage 4 columns: {missing}"
        )

    # Load all 120 Stage 5 row files.
    row_lookup: dict[tuple[str, str, str], dict] = {}
    for p in rows:
        cols, rr = read_tsv(p)
        for expected in ROW_JOIN_KEYS + tuple(STAGE5_COLS):
            if expected not in cols:
                raise ValueError(f"{p} missing column {expected!r}")
        for r in rr:
            key = (r["fold_id"], r["assembler"], r["strategy"])
            if key in row_lookup:
                raise ValueError(f"Duplicate Stage 5 row key: {key} (in {p})")
            row_lookup[key] = r

    # Cardinality check: every Stage 4 row must have a Stage 5 row.
    missing_keys = []
    for a in a_rows:
        key = (a["fold_id"], a["assembler"], a["strategy"])
        if key not in row_lookup:
            missing_keys.append(key)
    if missing_keys:
        raise ValueError(
            f"{len(missing_keys)} assembly rows have no matching Stage 5 row. "
            f"First 5: {missing_keys[:5]}"
        )
    if len(row_lookup) != len(a_rows):
        raise ValueError(
            f"Row count mismatch: assembly_manifest={len(a_rows)}, "
            f"stage5_rows={len(row_lookup)}"
        )

    # Emit merged manifest in Stage 4 row order (which is already
    # deterministic in the Stage 4 build_assembly_manifest pass).
    Path(os.path.dirname(out_manifest) or ".").mkdir(parents=True, exist_ok=True)
    header = STAGE4_COLS + STAGE5_COLS
    with open(out_manifest, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=header, delimiter="\t",
                                extrasaction="ignore",
                                lineterminator="\n")
        writer.writeheader()
        for a in a_rows:
            key = (a["fold_id"], a["assembler"], a["strategy"])
            merged = {c: a[c] for c in STAGE4_COLS}
            merged.update({c: row_lookup[key][c] for c in STAGE5_COLS})
            writer.writerow(merged)

    # sha256 of the final manifest.
    h = hashlib.sha256()
    with open(out_manifest, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    with open(out_sha256, "w", encoding="utf-8") as fh:
        fh.write(f"{h.hexdigest()}  {os.path.basename(out_manifest)}\n")

    print(f"OK  aggregate_accuracy_manifest  "
          f"n_rows={len(a_rows)}  n_cols={len(header)}  "
          f"sha256={h.hexdigest()[:12]}...",
          file=sys.stderr)


def _cli() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("assembly_manifest")
    p.add_argument("out_manifest")
    p.add_argument("out_sha256")
    p.add_argument("rows", nargs="+")
    return p.parse_args()


if __name__ == "__main__":
    try:
        snakemake  # type: ignore[name-defined]
        merge(
            assembly_manifest = str(snakemake.input.assembly_manifest),  # noqa: F821
            rows              = list(snakemake.input.rows),              # noqa: F821
            out_manifest      = str(snakemake.output.accuracy_manifest), # noqa: F821
            out_sha256        = str(snakemake.output.sha256),            # noqa: F821
        )
    except NameError:
        args = _cli()
        merge(args.assembly_manifest, args.rows, args.out_manifest, args.out_sha256)
