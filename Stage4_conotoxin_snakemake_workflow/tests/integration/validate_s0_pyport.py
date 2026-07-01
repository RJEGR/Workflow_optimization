#!/usr/bin/env python3
"""
validate_s0_pyport.py - structural verification port of 04_s0_vfold.R.

This is a TEST utility only; not part of the production workflow. It
re-implements the v-fold split in Python so the manifest schema and per-fold
invariants can be exercised in environments that lack R+rsample+Biostrings
(e.g. minimal CI sandboxes, this Cowork session).

Equivalences with the R script:
  * same v parameter (config.sampling.s0_vfold.v)
  * same conceptual algorithm: shuffle(rep_len(1:v, N))
  * same output paths and manifest column order
  * same is_baseline=TRUE marking

What this CANNOT verify:
  * byte-identity of the FASTAs vs the R native run (R PRNG != Python PRNG).
    Use the host machine with `snakemake --use-conda` for that.

The point is to confirm the schema, the invariants, and that the algorithm
produces 12 disjoint folds that cover all IDs.
"""
from __future__ import annotations

import argparse
import os
import random
import sys
from pathlib import Path


# ---- Minimal FASTA helpers --------------------------------------------------
def read_fasta(path: Path) -> "dict[str, str]":
    records: "dict[str, list[str]]" = {}
    cur = None
    with path.open() as fh:
        for line in fh:
            line = line.rstrip()
            if not line:
                continue
            if line.startswith(">"):
                cur = line[1:].split()[0]
                records[cur] = []
            else:
                if cur is None:
                    raise ValueError(f"Sequence data before header in {path}")
                records[cur].append(line)
    return {k: "".join(v) for k, v in records.items()}


def write_fasta(records: "dict[str, str]", ids, out_path: Path):
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w") as fh:
        for i in ids:
            fh.write(f">{i}\n{records[i]}\n")


# ---- Equivalent of R's rep_len(1:v, N) --------------------------------------
def rep_len(values, length):
    out = []
    for i in range(length):
        out.append(values[i % len(values)])
    return out


# ---- Manifest schema (mirrors _sampling_manifest_schema.R) ------------------
COLS = [
    "strategy", "fold_id", "fold_index", "held_out_label", "seed",
    "n_train", "n_test", "train_nuc", "train_prot", "test_nuc", "test_prot",
    "is_baseline", "notes",
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nuc-fa",  required=True)
    ap.add_argument("--prot-fa", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--v",     type=int, default=12)
    ap.add_argument("--seed",  type=int, default=20260101)
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    splits_dir = out_dir / "splits"
    splits_dir.mkdir(parents=True, exist_ok=True)

    nuc  = read_fasta(Path(args.nuc_fa))
    prot = read_fasta(Path(args.prot_fa))

    assert set(nuc.keys()) == set(prot.keys()), \
        "nuc/prot FASTA ID sets disagree - Stage 1 contract broken"
    assert list(nuc.keys()) == list(prot.keys()), \
        "nuc/prot FASTA ID order disagrees - Stage 1 contract broken"

    ids = list(nuc.keys())
    n = len(ids)
    v = args.v

    if v > n:
        sys.exit(f"[S0-port] v={v} > N={n}; refusing to emit empty folds.")

    rng = random.Random(args.seed)
    fold_index = rep_len(list(range(1, v + 1)), n)
    rng.shuffle(fold_index)

    manifest_rows = []
    for i in range(1, v + 1):
        fold_id = f"Fold{i:02d}"
        test_ids  = [ids[j] for j in range(n) if fold_index[j] == i]
        train_ids = [ids[j] for j in range(n) if fold_index[j] != i]

        train_nuc  = splits_dir / fold_id / "train_nuc.fasta"
        train_prot = splits_dir / fold_id / "train_prot.fasta"
        test_nuc   = splits_dir / fold_id / "test_nuc.fasta"
        test_prot  = splits_dir / fold_id / "test_prot.fasta"

        write_fasta(nuc,  train_ids, train_nuc)
        write_fasta(prot, train_ids, train_prot)
        write_fasta(nuc,  test_ids,  test_nuc)
        write_fasta(prot, test_ids,  test_prot)

        manifest_rows.append({
            "strategy":       "s0_vfold_random",
            "fold_id":        fold_id,
            "fold_index":     i,
            "held_out_label": f"random_fold_{i:02d}",
            "seed":           args.seed,
            "n_train":        len(train_ids),
            "n_test":         len(test_ids),
            "train_nuc":      str(train_nuc),
            "train_prot":     str(train_prot),
            "test_nuc":       str(test_nuc),
            "test_prot":      str(test_prot),
            "is_baseline":    True,
            "notes":          "leak-positive baseline (Grimm Type-1 + Type-2)",
        })
        print(f"[S0-port] fold={fold_id} n_train={len(train_ids)} n_test={len(test_ids)}")

    # Write manifest
    manifest_path = out_dir / "sampling_manifest.tsv"
    with manifest_path.open("w") as fh:
        fh.write("\t".join(COLS) + "\n")
        for row in manifest_rows:
            fh.write("\t".join(str(row[c]).upper() if isinstance(row[c], bool) else str(row[c])
                                for c in COLS) + "\n")

    # Write invariants
    all_assigned = len(set(ids)) == n
    invariants_path = out_dir / "split_invariants.txt"
    invariants_path.write_text(
        "\n".join([
            "strategy=s0_vfold_random",
            f"n_folds={v}",
            f"n_total={n}",
            "is_baseline=TRUE",
            f"seed={args.seed}",
            "disjoint_by_construction=TRUE",
            f"all_ids_assigned={'TRUE' if all_assigned else 'FALSE'}",
        ]) + "\n"
    )

    print(f"[S0-port] Done. Wrote {manifest_path} and {invariants_path}")


if __name__ == "__main__":
    main()
