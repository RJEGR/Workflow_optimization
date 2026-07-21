#!/usr/bin/env python3
"""tables_publication.py

Stage 6 - reformat Stage 5 artefacts into two paper-ready TSVs:

  1. table_marginals_by_strategy_assembler.tsv
     Rename strategy_summary.tsv columns to publication-friendly labels
     ("Precision (mean)" etc.), keep the 16-row shape untouched.

  2. table_subgroup_by_superfamily.tsv
     S1-only per-(assembler x superfamily) aggregation from
     accuracy_manifest.tsv, filtered by config.analysis.subgroup_by_sf.min_folds.
     Emits mean +/- sd of precision, sensitivity, F1 per cell.

Table 1 (CIF per assembler with bootstrap CI) is emitted by
stats_bootstrap_ci.R.  Wilcoxon + Kruskal-Wallis TSVs come from
stats_wilcoxon_kruskal.R.  Together the 5 tables make up the Stage 6
publication table set.

No `from __future__ import annotations` -- Snakemake `script:` preamble
(see snakemake_script_gotchas item 1).
"""

import argparse
import hashlib
import os
import re
import sys
from pathlib import Path
from typing import Any

import pandas as pd


PUBLICATION_RENAME = {
    "strategy":                "Strategy",
    "assembler":               "Assembler",
    "n_folds":                 "n (folds)",
    "mean_precision":          "Precision (mean)",
    "sd_precision":            "Precision (SD)",
    "mean_sensitivity":        "Sensitivity (mean)",
    "sd_sensitivity":          "Sensitivity (SD)",
    "mean_F1":                 "F1 (mean)",
    "sd_F1":                   "F1 (SD)",
    "mean_precision_ood":      "Precision-OOD (mean)",
    "sd_precision_ood":        "Precision-OOD (SD)",
    "mean_precision_combined": "Precision-combined (mean)",
    "sd_precision_combined":   "Precision-combined (SD)",
    "mean_CIF":                "CIF (mean)",
    "sd_CIF":                  "CIF (SD)",
    "median_CIF":              "CIF (median)",
    "mean_FP_paralog":         "FP-paralog (mean)",
    "mean_FP_spurious":        "FP-spurious (mean)",
    "n_grimm_type_1":          "n Grimm Type-1 flags",
    "n_grimm_type_2":          "n Grimm Type-2 flags",
}


def _sha256(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _emit_with_sha(df: pd.DataFrame, out_path: str, sha_path: str) -> None:
    Path(os.path.dirname(out_path) or ".").mkdir(parents=True, exist_ok=True)
    df.to_csv(out_path, sep="\t", index=False)
    with open(sha_path, "w", encoding="utf-8") as fh:
        fh.write(f"{_sha256(out_path)}  {os.path.basename(out_path)}\n")


def table_marginals(strategy_summary: str, out_path: str, sha_path: str) -> None:
    """Rename strategy_summary columns to publication labels."""
    df = pd.read_csv(strategy_summary, sep="\t")
    df = df.rename(columns=PUBLICATION_RENAME)
    # Human-readable strategy labels (leave the pooled sentinels alone
    # so downstream readers can filter marginals easily).
    df["Strategy"] = df["Strategy"].replace({
        "s0_vfold_random": "S0: random v-fold (baseline)",
        "s1_loso":         "S1: Leave-One-Superfamily-Out",
        "s3_nri":          "S3: NRI-stratified",
    })
    df["Assembler"] = df["Assembler"].replace({
        "trinity":   "Trinity",
        "rnaspades": "rnaSPAdes",
        "rnabloom":  "RNA-Bloom",
    })
    _emit_with_sha(df, out_path, sha_path)
    print(f"OK  tables_publication  marginals  n_rows={len(df)}",
          file=sys.stderr)


_SF_TRAILING_RE = re.compile(r"\s*superfamily\s*$", re.IGNORECASE)


def table_subgroup_by_sf(accuracy_manifest: str, out_path: str,
                          sha_path: str, min_folds: int) -> None:
    """S1-only per-(assembler, superfamily) aggregation."""
    df = pd.read_csv(accuracy_manifest, sep="\t")
    s1 = df[df["strategy"] == "s1_loso"].copy()
    s1["superfamily"] = (s1["held_out_label"]
                         .astype(str)
                         .str.replace(_SF_TRAILING_RE, "", regex=True))

    agg = (s1.groupby(["superfamily", "assembler"], as_index=False)
             .agg(n_folds=("F1", "count"),
                  mean_precision   = ("precision",   "mean"),
                  sd_precision     = ("precision",   "std"),
                  mean_sensitivity = ("sensitivity", "mean"),
                  sd_sensitivity   = ("sensitivity", "std"),
                  mean_F1          = ("F1",          "mean"),
                  sd_F1            = ("F1",          "std"),
                  n_grimm_type_1   = ("grimm_type_1_flag",
                                      lambda x: int((x == 1).sum())),
                  n_grimm_type_2   = ("grimm_type_2_flag",
                                      lambda x: int((x == 1).sum()))))

    n_before = len(agg)
    agg = agg[agg["n_folds"] >= min_folds].copy()
    n_after = len(agg)

    # Publication rename + assembler pretty labels.
    agg = agg.rename(columns={
        **PUBLICATION_RENAME,
        "superfamily": "Superfamily",
    })
    agg["Assembler"] = agg["Assembler"].replace({
        "trinity":   "Trinity",
        "rnaspades": "rnaSPAdes",
        "rnabloom":  "RNA-Bloom",
    })
    agg = agg.sort_values(["Superfamily", "Assembler"])

    _emit_with_sha(agg, out_path, sha_path)
    print(f"OK  tables_publication  subgroup_by_sf  n_rows={n_after}  "
          f"(filtered_out={n_before - n_after}, min_folds={min_folds})",
          file=sys.stderr)


def _cli() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--strategy_summary",  required=True)
    p.add_argument("--accuracy_manifest", required=True)
    p.add_argument("--out_marginals",     required=True)
    p.add_argument("--sha_marginals",     required=True)
    p.add_argument("--out_subgroup",      required=True)
    p.add_argument("--sha_subgroup",      required=True)
    p.add_argument("--min_folds",         type=int, default=5)
    return p.parse_args()


if __name__ == "__main__":
    try:
        snakemake  # type: ignore[name-defined]
        table_marginals(
            strategy_summary = str(snakemake.input.strategy_summary),  # noqa: F821
            out_path         = str(snakemake.output.marginals),        # noqa: F821
            sha_path         = str(snakemake.output.sha_marginals),    # noqa: F821
        )
        table_subgroup_by_sf(
            accuracy_manifest = str(snakemake.input.accuracy_manifest),  # noqa: F821
            out_path          = str(snakemake.output.subgroup),          # noqa: F821
            sha_path          = str(snakemake.output.sha_subgroup),      # noqa: F821
            min_folds         = int(snakemake.params.min_folds),         # noqa: F821
        )
    except NameError:
        args = _cli()
        table_marginals(args.strategy_summary, args.out_marginals,
                        args.sha_marginals)
        table_subgroup_by_sf(args.accuracy_manifest, args.out_subgroup,
                             args.sha_subgroup, args.min_folds)
