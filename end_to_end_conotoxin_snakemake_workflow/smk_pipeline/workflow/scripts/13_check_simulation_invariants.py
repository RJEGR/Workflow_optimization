#!/usr/bin/env python3
"""13_check_simulation_invariants.py — Stage 3 gate (Q4).

Verifies:
  (a) every manifest row has an R1 and R2 file present;
  (b) empirical R1 read count lies inside the tolerance-adjusted band
        [ n_reads_lower * (1 - lower_slack), n_reads_upper * (1 + upper_slack) ]
      where n_reads_upper is the naive-ideal-PE upper bound and n_reads_lower
      is the Normal-CDF-weighted lower bound (both computed in 11_simulate_reads.sh);
  (b') n_r1 > 0                  (no simulated-yet-empty datasets slip through);
  (c) R1 read count == R2 read count (paired-end parity, STRICT);
  (d) `seqkit stats` aggregate over all emitted reads.

Any failure exits non-zero and writes the failure list to the report.

NOTE: No `from __future__ import annotations` — Snakemake's `script:` directive
prepends the injected `snakemake` object before execution, which would push
the future import past the "beginning of file" requirement. Python 3.11+
supports built-in generics natively.
"""

import csv
import gzip
import os
import shutil
import subprocess
import sys
from pathlib import Path


snakemake = globals()["snakemake"]

MANIFEST         = str(snakemake.input.manifest)
OUT_REPORT       = str(snakemake.output.report)
OUT_STATS        = str(snakemake.output.stats)
LOG_PATH         = str(snakemake.log)
LOWER_SLACK_PCT  = float(snakemake.params.lower_slack_pct)
UPPER_SLACK_PCT  = float(snakemake.params.upper_slack_pct)


def log(msg: str) -> None:
    Path(LOG_PATH).parent.mkdir(parents=True, exist_ok=True)
    with open(LOG_PATH, "a") as fh:
        fh.write(msg.rstrip() + "\n")


def count_reads(fq_gz: str) -> int:
    """Count reads in a gzipped FASTQ (lines / 4). No external tool used."""
    n = 0
    with gzip.open(fq_gz, "rt") as fh:
        for _ in fh:
            n += 1
    if n % 4 != 0:
        raise ValueError(f"FASTQ line count not divisible by 4: {fq_gz} (lines={n})")
    return n // 4


def main() -> int:
    Path(OUT_REPORT).parent.mkdir(parents=True, exist_ok=True)
    Path(OUT_STATS).parent.mkdir(parents=True, exist_ok=True)

    with open(MANIFEST) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    log(f"[info] auditing {len(rows)} manifest rows")

    failures: list[str] = []
    all_reads: list[str] = []

    for row in rows:
        r1, r2 = row["reads_r1"], row["reads_r2"]
        tag = f"{row['strategy']}/{row['fold_id']}/cov{row['coverage']}"

        # (a) presence
        if not os.path.isfile(r1):
            failures.append(f"(a) missing R1: {r1}")
            continue
        if not os.path.isfile(r2):
            failures.append(f"(a) missing R2: {r2}")
            continue

        # Read counts (via Python gzip — portable, no zcat)
        upper = int(row["n_reads_upper"])
        lower = int(row["n_reads_lower"])
        try:
            n_r1 = count_reads(r1)
            n_r2 = count_reads(r2)
        except ValueError as exc:
            failures.append(f"(b) {tag}: {exc}")
            continue

        # (b') non-empty output (catches silent ART failures)
        if n_r1 == 0:
            failures.append(f"(b') {tag}: R1 is empty (n_r1=0)")

        # (b) tolerance band: lower*(1-slack) <= n_r1 <= upper*(1+slack)
        if upper <= 0:
            failures.append(
                f"(b) {tag}: n_reads_upper=0 (empty test_nuc?)"
            )
        else:
            band_lo = lower * (1.0 - LOWER_SLACK_PCT / 100.0)
            band_hi = upper * (1.0 + UPPER_SLACK_PCT / 100.0)
            if n_r1 < band_lo or n_r1 > band_hi:
                pos = (n_r1 - lower) / (upper - lower) if upper > lower else float("nan")
                failures.append(
                    f"(b) {tag}: n_r1={n_r1} outside band "
                    f"[{band_lo:.0f}, {band_hi:.0f}]  "
                    f"(bounds lower={lower}, upper={upper}, band_position={pos:.3f})"
                )

        # (c) paired-end parity — STRICT
        if n_r1 != n_r2:
            failures.append(f"(c) {tag}: n_r1={n_r1} != n_r2={n_r2}")

        all_reads.extend([r1, r2])

    # (d) seqkit stats aggregate
    seqkit = shutil.which("seqkit")
    if seqkit is None:
        failures.append("(d) seqkit not on PATH; skipping aggregate stats")
        with open(OUT_STATS, "w") as fh:
            fh.write("# seqkit not available\n")
    elif not all_reads:
        with open(OUT_STATS, "w") as fh:
            fh.write("# no reads to stat\n")
    else:
        try:
            proc = subprocess.run(
                [seqkit, "stats", "-T", "-a", *all_reads],
                check=True, capture_output=True, text=True,
            )
            with open(OUT_STATS, "w") as fh:
                fh.write(proc.stdout)
            log("[info] seqkit stats OK")
        except subprocess.CalledProcessError as exc:
            failures.append(f"(d) seqkit stats failed: {exc.stderr.strip()}")
            with open(OUT_STATS, "w") as fh:
                fh.write(exc.stdout or "")

    # ---- Report ------------------------------------------------------------
    with open(OUT_REPORT, "w") as fh:
        fh.write(f"# Simulation invariants — Stage 3 gate\n")
        fh.write(f"# manifest: {MANIFEST}\n")
        fh.write(f"# rows_audited: {len(rows)}\n")
        fh.write(f"# lower_slack_pct: {LOWER_SLACK_PCT}  upper_slack_pct: {UPPER_SLACK_PCT}\n")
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
