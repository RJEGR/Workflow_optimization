#!/usr/bin/env python3
"""blast_parse_leakage_row.py

Stage 5 - parse ONE (fold_id, assembler) BLAST-vs-train TSV emitted by
blast_contigs_vs_train.sh and produce a one-row leakage TSV.

The output schema is deliberately identical to the legacy leakage_summary.tsv
lines emitted by Train_LOSO_pipeline.sh (L141-142), so the assembled
leakage_summary.tsv is a drop-in input for LOSO_metrics_core.R::three_way_classify().

Legacy line format (Train_LOSO_pipeline.sh L141-142):
    printf "%s\\t%s\\t%d\\t%d\\n" "$asm_bs" "$sf_tag" "$n_total" "$n_high"

Where:
    n_total = total number of BLAST hit lines
    n_high  = lines with pident >= 90 AND qcov >= 80  (awk '$3>=90 && $5>=80')

Snakemake invocation (script: directive):
    snakemake.input.hit_tsv
    snakemake.output.leakage_row
    snakemake.params.assembly_key    # "sample_id_tool" style basename
    snakemake.params.held_out_label
    snakemake.params.pident_min
    snakemake.params.qcov_min

CLI fallback:
    blast_parse_leakage_row.py <hit_tsv> <leakage_row.tsv> <assembly_key> \\
                               <held_out_label> [--pident-min 90] [--qcov-min 80]
"""

"""NOTE: no `from __future__ import annotations` here.

Snakemake's `script:` directive injects a preamble that sets up the
`snakemake` object BEFORE the user code runs, which pushes any
`from __future__` import out of the first-statement position and yields
SyntaxError. Python 3.9+ already supports the PEP 585 generic syntax
(`list[dict]`, `tuple[int, int]`) natively, so we do not need the future
import. This rule applies to every Python script invoked via `script:`.
"""

import argparse
import os
import sys
from pathlib import Path

# columns of the BLAST outfmt "6 qseqid sseqid pident length qcovs evalue bitscore"
COL_PIDENT = 2  # 0-indexed
COL_QCOVS  = 4


def parse_leakage(hit_tsv: str,
                  pident_min: float,
                  qcov_min:   float) -> tuple[int, int]:
    """Return (n_total, n_high) counts, deduped by qseqid.

    IMPORTANT - BLAST multi-HSP gotcha (NCBI FAQ; Shah et al. 2019):
      `blastn -max_target_seqs 1` limits ALIGNMENTS to one SUBJECT per query,
      NOT one row per query. A single (query, subject) pair with multiple
      discontinuous high-scoring segment pairs (HSPs) emits multiple rows.
      If we counted raw rows, `n_train_hits_total` could exceed the number
      of contigs (rawcontigs) - violating invariant I09.

    Semantically the leakage check is asking "how many CONTIGS resemble
    train?", not "how many HSPs did BLAST find?". We answer the per-contig
    question by counting each qseqid at most once, keeping the FIRST row
    seen (BLAST orders by bitscore desc within a query, so the first row
    is the best-scoring HSP).

    Legacy Train_LOSO_pipeline.sh does NOT dedupe (see L131-140); its
    leakage_summary.tsv can over-count. This fork corrects it, aligning
    the count semantics with what three_way_classify() expects for
    FP_paralog (# paralog contigs, not # paralog HSPs).
    """
    seen_qseqid: set[str] = set()
    n_total = 0
    n_high  = 0
    if not os.path.exists(hit_tsv):
        raise FileNotFoundError(hit_tsv)
    with open(hit_tsv, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            fields = line.split("\t")
            if len(fields) < 7:
                raise ValueError(
                    f"Malformed BLAST line (expected 7 tab-separated fields, got "
                    f"{len(fields)}): {line!r}"
                )
            qseqid = fields[0]
            if qseqid in seen_qseqid:
                # multi-HSP row for a query we've already counted; skip
                continue
            seen_qseqid.add(qseqid)
            n_total += 1
            try:
                pident = float(fields[COL_PIDENT])
                qcovs  = float(fields[COL_QCOVS])
            except ValueError as e:
                raise ValueError(f"Non-numeric pident/qcovs in line: {line!r}") from e
            if pident >= pident_min and qcovs >= qcov_min:
                n_high += 1
    return n_total, n_high


def write_row(out_tsv: str,
              assembly_key:  str,
              held_out:      str,
              n_total:       int,
              n_high:        int) -> None:
    """Emit legacy 4-col schema: assembly, held_out_sf, total_hits, hits_pident90_qcov80."""
    Path(os.path.dirname(out_tsv) or ".").mkdir(parents=True, exist_ok=True)
    with open(out_tsv, "w", encoding="utf-8") as fh:
        fh.write("assembly\theld_out_sf\ttotal_hits\thits_pident90_qcov80\n")
        fh.write(f"{assembly_key}\t{held_out}\t{n_total}\t{n_high}\n")


def _cli() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("hit_tsv")
    p.add_argument("leakage_row_tsv")
    p.add_argument("assembly_key")
    p.add_argument("held_out_label")
    p.add_argument("--pident-min", type=float, default=90.0)
    p.add_argument("--qcov-min",   type=float, default=80.0)
    return p.parse_args()


def main(hit_tsv, out_tsv, assembly_key, held_out, pident_min, qcov_min) -> None:
    n_total, n_high = parse_leakage(str(hit_tsv), pident_min, qcov_min)
    write_row(str(out_tsv), assembly_key, held_out, n_total, n_high)
    print(f"OK  parse_leakage  {assembly_key}  total={n_total}  high={n_high}",
          file=sys.stderr)


if __name__ == "__main__":
    try:
        snakemake  # type: ignore[name-defined]
        main(
            hit_tsv      = snakemake.input.hit_tsv,          # noqa: F821
            out_tsv      = snakemake.output.leakage_row,     # noqa: F821
            assembly_key = snakemake.params.assembly_key,    # noqa: F821
            held_out     = snakemake.params.held_out_label,  # noqa: F821
            pident_min   = float(snakemake.params.pident_min),  # noqa: F821
            qcov_min     = float(snakemake.params.qcov_min),    # noqa: F821
        )
    except NameError:
        args = _cli()
        main(args.hit_tsv, args.leakage_row_tsv, args.assembly_key,
             args.held_out_label, args.pident_min, args.qcov_min)
