#!/usr/bin/env python3
"""21_check_assembly_invariants.py — Stage 4 gate.

Verifies:
  (a) every manifest row has a matching contigs.fasta on disk;
  (b) contigs.fasta is non-empty (if config.assembly.invariants.require_non_empty_contigs);
  (c) n_contigs >= config.assembly.invariants.min_contigs_per_assembly;
  (d) TransRate contigs.csv is present and non-empty for every row.

Any failure writes the failure list to the report and exits non-zero.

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

MANIFEST                = str(snakemake.input.manifest)
OUT_REPORT              = str(snakemake.output.report)
LOG_PATH                = str(snakemake.log)
REQUIRE_NON_EMPTY       = bool(snakemake.params.require_non_empty)
MIN_CONTIGS_PER_ASSEMBLY = int(snakemake.params.min_contigs_per_assembly)


def log(msg: str) -> None:
    Path(LOG_PATH).parent.mkdir(parents=True, exist_ok=True)
    with open(LOG_PATH, "a") as fh:
        fh.write(msg.rstrip() + "\n")


def _count_fasta_seqs(path: str) -> int:
    n = 0
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                n += 1
    return n


def main() -> int:
    Path(OUT_REPORT).parent.mkdir(parents=True, exist_ok=True)

    with open(MANIFEST) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    log(f"[info] auditing {len(rows)} manifest rows")

    failures: list = []
    n_by_assembler: dict = {}

    for row in rows:
        tag = f"{row['strategy']}/{row['fold_id']}/cov{row['coverage']}/{row['assembler']}"
        n_by_assembler[row['assembler']] = n_by_assembler.get(row['assembler'], 0) + 1

        contigs = row["contigs_fasta"]
        tr_dir  = row["transrate_dir"]
        tr_csv  = os.path.join(tr_dir, "contigs.csv")

        # (a) contigs.fasta present
        if not os.path.isfile(contigs):
            failures.append(f"(a) {tag}: missing contigs.fasta ({contigs})")
            continue

        # (b) non-empty
        n_contigs_disk = _count_fasta_seqs(contigs)
        if REQUIRE_NON_EMPTY and n_contigs_disk == 0:
            failures.append(f"(b) {tag}: contigs.fasta is empty (0 records)")

        # cross-check with the manifest's cached n_contigs
        try:
            n_contigs_manifest = int(row.get("n_contigs") or 0)
            if n_contigs_disk != n_contigs_manifest:
                log(f"WARN {tag}: n_contigs disk={n_contigs_disk} manifest={n_contigs_manifest}")
        except ValueError:
            pass

        # (c) minimum threshold
        if n_contigs_disk < MIN_CONTIGS_PER_ASSEMBLY:
            failures.append(
                f"(c) {tag}: n_contigs={n_contigs_disk} < "
                f"min_contigs_per_assembly={MIN_CONTIGS_PER_ASSEMBLY}"
            )

        # (d) TransRate contigs.csv present and non-empty
        if not os.path.isfile(tr_csv):
            failures.append(f"(d) {tag}: missing TransRate contigs.csv ({tr_csv})")
        elif os.path.getsize(tr_csv) == 0:
            failures.append(f"(d) {tag}: TransRate contigs.csv is empty")

    # ---- Report ------------------------------------------------------------
    with open(OUT_REPORT, "w") as fh:
        fh.write("# Assembly invariants — Stage 4 gate\n")
        fh.write(f"# manifest: {MANIFEST}\n")
        fh.write(f"# rows_audited: {len(rows)}\n")
        fh.write(f"# require_non_empty_contigs: {REQUIRE_NON_EMPTY}\n")
        fh.write(f"# min_contigs_per_assembly: {MIN_CONTIGS_PER_ASSEMBLY}\n")
        fh.write(f"# rows_by_assembler: {n_by_assembler}\n")
        fh.write(f"# failures: {len(failures)}\n\n")
        if failures:
            fh.write("FAIL\n")
            for f in failures:
                fh.write(f"  - {f}\n")
        else:
            fh.write("PASS\n")

    if failures:
        log(f"[FAIL] {len(failures)} invariant(s) violated; see {OUT_REPORT}")
        return 1
    log("[PASS] all invariants held")
    return 0


if __name__ == "__main__":
    sys.exit(main())
