#!/usr/bin/env python3
"""qc_accuracy_invariants.py

Stage 5 - final QC gate. Reads accuracy_manifest.tsv, strategy_summary.tsv,
and leakage_summary.tsv, runs a battery of invariants, and writes a
human-readable PASS/FAIL report. This is the ONE file consumed by
Snakemake's `stage5` alias to decide whether the stage closes cleanly.

Non-negotiable invariants (any failure => rc=2, gate writes FAIL):
  I01  accuracy_manifest.tsv has 120 rows and the 44-column schema.
  I02  Every (strategy, fold_id, assembler) triplet in Stage 4's
       assembly_manifest.tsv is present exactly once in Stage 5's manifest.
  I03  Stage 4's assembly_manifest.tsv SHA256 unchanged (recomputed here).
  I04  For every row: precision, sensitivity, F1, precision_ood,
       precision_combined all in [0, 1] or NA (NA is allowed when
       rawcontigs == 0, meaning "no contigs, undefined precision").
  I05  For every row: precision_combined >= precision_ood
       (mathematical invariant of the three-way decomposition).
  I06  For every row: TP <= n_contigs (Stage 4)
                       AND TP <= rawcontigs (Stage 5, same quantity).
  I07  For every row: TP_refs <= input_n_seq_denominator.
  I08  For every row: FP_paralog + FP_spurious + TP == rawcontigs
       (three-way decomposition partitions rawcontigs exactly).
  I09  For every row: n_train_hits_high <= n_train_hits_total <= rawcontigs.
  I10  Stage 4 n_contigs equals Stage 5 rawcontigs everywhere (else the
       Stage 4->5 handoff broke).
  I11  strategy_summary.tsv has the expected row count given the config
       toggles (base 9 + optional 3 + optional 3 + optional 1 = 9..16).
  I12  leakage_summary.tsv row count equals accuracy_manifest.tsv row count.

Advisory invariants (recorded in report, do NOT fail the gate):
  A01  Grimm Type-1 flag count for s0_vfold_random == 0 (S0 is exempt
       from the flag by design; any non-zero would signal a bug in the
       flag computation).
  A02  Mean CIF per assembler is finite (a bulk NaN would hint at
       precision_ood == 0 across the cross section).

Report format:
    accuracy_invariants.txt   (one section per invariant, PASS/FAIL/ADVISORY)

Snakemake invocation:
    input:
        accuracy_manifest, strategy_summary, leakage_summary,
        assembly_manifest (Stage 4), assembly_manifest_sha256 (Stage 4)
    output:
        report
    params:
        expected_row_count, expected_col_count
"""

# No `from __future__ import annotations` — Snakemake's `script:` preamble
# would push it past the first-statement position (see snakemake_script_gotchas).

import argparse
import csv
import hashlib
import math
import os
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any


@dataclass
class Check:
    name:     str
    severity: str = "REQUIRED"   # "REQUIRED" or "ADVISORY"
    passed:   bool = True
    detail:   str = ""


@dataclass
class Report:
    checks: list[Check] = field(default_factory=list)
    def add(self, c: Check) -> None: self.checks.append(c)
    def any_required_failed(self) -> bool:
        return any((not c.passed) and c.severity == "REQUIRED"
                   for c in self.checks)


def _read_tsv(path: str) -> list[dict]:
    with open(path, "r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _sha256(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _parse_expected_sha256(sha_file: str) -> str:
    with open(sha_file, "r", encoding="utf-8") as fh:
        line = fh.readline().strip()
    # File format: "<hexdigest>  <basename>"
    return line.split()[0] if line else ""


def _float_or_nan(s: str) -> float:
    if s is None or s == "" or s == "NA":
        return float("nan")
    return float(s)


def _int_or_zero(s: str) -> int:
    if s is None or s == "" or s == "NA":
        return 0
    return int(s)


def check(report: Report, name: str, ok: bool, detail: str = "",
          severity: str = "REQUIRED") -> None:
    report.add(Check(name=name, severity=severity, passed=ok, detail=detail))


# -----------------------------------------------------------------
# Invariants
# -----------------------------------------------------------------

def check_row_count(rep: Report, accuracy_rows: list[dict],
                    expected: int) -> None:
    check(rep, f"I01a  accuracy_manifest row count == {expected}",
          ok = (len(accuracy_rows) == expected),
          detail = f"observed={len(accuracy_rows)}")


def check_col_count(rep: Report, accuracy_manifest: str,
                    expected: int) -> None:
    with open(accuracy_manifest, "r", encoding="utf-8") as fh:
        header = fh.readline().rstrip("\n").split("\t")
    check(rep, f"I01b  accuracy_manifest column count == {expected}",
          ok = (len(header) == expected),
          detail = f"observed={len(header)}")


def check_key_coverage(rep: Report,
                       a4_rows: list[dict],
                       a5_rows: list[dict]) -> None:
    keys4 = {(r["strategy"], r["fold_id"], r["assembler"]) for r in a4_rows}
    keys5 = {(r["strategy"], r["fold_id"], r["assembler"]) for r in a5_rows}
    missing = keys4 - keys5
    extra   = keys5 - keys4
    ok = (not missing) and (not extra)
    detail = f"missing_from_stage5={len(missing)}  extra_in_stage5={len(extra)}"
    if missing:
        detail += f"\n  first_missing: {list(sorted(missing))[:3]}"
    check(rep, "I02  every Stage 4 key present exactly once in Stage 5", ok, detail)


def check_stage4_checksum(rep: Report,
                          assembly_manifest: str,
                          expected_sha256_file: str) -> None:
    if not os.path.exists(expected_sha256_file):
        check(rep, "I03  Stage 4 manifest sha256 verified",
              ok = False,
              detail = f"expected sha256 file not found: {expected_sha256_file}")
        return
    expected = _parse_expected_sha256(expected_sha256_file)
    actual = _sha256(assembly_manifest)
    ok = (expected == actual) and (len(expected) == 64)
    check(rep, "I03  Stage 4 manifest sha256 verified", ok,
          detail = f"expected={expected[:16]}...  actual={actual[:16]}...")


def check_probability_ranges(rep: Report, rows: list[dict]) -> None:
    """Column-wise NA/range check.

    NA is legitimate under the following cases (each column has its own
    tolerance rules -- see comments below). Any other NA is a bug.

    - precision / precision_ood / precision_combined: NA iff rawcontigs==0
      (undefined 0/0 with no contigs to classify).
    - sensitivity: NA iff input_n_seq_denominator==0 (undefined 0/0 when
      the test set is empty after the length filter -- fires for degenerate
      folds such as s3_nri/thr_1.00 where every held-out sequence is
      below min_nucleotide_length).
    - F1: NA iff precision or sensitivity is NA (transitive), OR when
      precision + sensitivity == 0 exactly. The second case comes from
      the legacy R metric core:
          F1 = ifelse((precision + sensitivity) > 0,
                      2 * precision * sensitivity / (precision + sensitivity),
                      NA_real_)
      which emits NA for the 0/0 case (rather than sklearn's convention of
      returning 0). We honor the legacy behavior to keep manuscript numbers
      byte-identical, and mark F1=NA legitimate in this case at the gate.
    """
    offenders: list[str] = []
    for r in rows:
        raw   = _int_or_zero(r.get("rawcontigs", "0"))
        denom = _int_or_zero(r.get("input_n_seq_denominator", "0"))

        p    = _float_or_nan(r.get("precision", ""))
        s    = _float_or_nan(r.get("sensitivity", ""))
        f1   = _float_or_nan(r.get("F1", ""))
        p_o  = _float_or_nan(r.get("precision_ood", ""))
        p_c  = _float_or_nan(r.get("precision_combined", ""))

        loc = f"({r['strategy']}/{r['fold_id']}/{r['assembler']})"

        # Precision family: NA is only OK when rawcontigs == 0.
        for name, v in (("precision", p),
                        ("precision_ood", p_o),
                        ("precision_combined", p_c)):
            if math.isnan(v):
                if raw > 0:
                    offenders.append(
                        f"NA {name} with rawcontigs={raw} at {loc}"
                    )
            elif v < 0.0 or v > 1.0:
                offenders.append(f"{name}={v:.4f} out of [0,1] at {loc}")

        # Sensitivity: NA is only OK when input_n_seq_denominator == 0.
        if math.isnan(s):
            if denom > 0:
                offenders.append(
                    f"NA sensitivity with denom={denom} at {loc}"
                )
        elif s < 0.0 or s > 1.0:
            offenders.append(f"sensitivity={s:.4f} out of [0,1] at {loc}")

        # F1: NA is OK if (precision or sensitivity is NA), OR if both are
        # defined and their sum is exactly 0 (legacy 0/0 emission).
        if math.isnan(f1):
            transitive_na = math.isnan(p) or math.isnan(s)
            zero_sum      = (not math.isnan(p)
                             and not math.isnan(s)
                             and (p + s) == 0.0)
            if not (transitive_na or zero_sum):
                offenders.append(
                    f"NA F1 with p={p:.4f} s={s:.4f} (sum>0) at {loc}"
                )
        elif f1 < 0.0 or f1 > 1.0:
            offenders.append(f"F1={f1:.4f} out of [0,1] at {loc}")

    check(rep, "I04  probabilities in [0,1] or NA-in-defined-edge-cases",
          ok = (len(offenders) == 0),
          detail = f"{len(offenders)} offenders" + (
              f"; first: {offenders[0]}" if offenders else ""))


def check_precision_ordering(rep: Report, rows: list[dict]) -> None:
    offenders: list[str] = []
    for r in rows:
        p_ood = _float_or_nan(r.get("precision_ood", ""))
        p_com = _float_or_nan(r.get("precision_combined", ""))
        if math.isnan(p_ood) or math.isnan(p_com):
            continue
        if p_com + 1e-9 < p_ood:      # tiny tolerance for FP round-trip
            offenders.append(
                f"combined={p_com:.6f} < ood={p_ood:.6f} at "
                f"({r['strategy']}/{r['fold_id']}/{r['assembler']})"
            )
    check(rep, "I05  precision_combined >= precision_ood",
          ok = (len(offenders) == 0),
          detail = f"{len(offenders)} offenders" + (
              f"; first: {offenders[0]}" if offenders else ""))


def check_tp_bounds(rep: Report, rows: list[dict]) -> None:
    o = []
    for r in rows:
        tp  = _int_or_zero(r.get("TP", ""))
        n4  = _int_or_zero(r.get("n_contigs", ""))
        raw = _int_or_zero(r.get("rawcontigs", ""))
        if tp > n4 or tp > raw:
            o.append(f"TP={tp} n_contigs={n4} rawcontigs={raw} at "
                     f"({r['strategy']}/{r['fold_id']}/{r['assembler']})")
    check(rep, "I06  TP <= n_contigs AND TP <= rawcontigs",
          ok = (len(o) == 0),
          detail = f"{len(o)} offenders" + (f"; first: {o[0]}" if o else ""))


def check_sens_denom(rep: Report, rows: list[dict]) -> None:
    o = []
    for r in rows:
        tp_refs = _int_or_zero(r.get("TP_refs", ""))
        denom   = _int_or_zero(r.get("input_n_seq_denominator", ""))
        if tp_refs > denom:
            o.append(f"TP_refs={tp_refs} > denom={denom} at "
                     f"({r['strategy']}/{r['fold_id']}/{r['assembler']})")
    check(rep, "I07  TP_refs <= input_n_seq_denominator",
          ok = (len(o) == 0),
          detail = f"{len(o)} offenders" + (f"; first: {o[0]}" if o else ""))


def check_three_way_partition(rep: Report, rows: list[dict]) -> None:
    o = []
    for r in rows:
        tp    = _int_or_zero(r.get("TP", ""))
        par   = _int_or_zero(r.get("FP_paralog", ""))
        spur  = _int_or_zero(r.get("FP_spurious", ""))
        raw   = _int_or_zero(r.get("rawcontigs", ""))
        if tp + par + spur != raw:
            o.append(f"TP+FP_paralog+FP_spurious={tp+par+spur} != rawcontigs={raw}"
                     f" at ({r['strategy']}/{r['fold_id']}/{r['assembler']})")
    check(rep, "I08  three-way partition = rawcontigs",
          ok = (len(o) == 0),
          detail = f"{len(o)} offenders" + (f"; first: {o[0]}" if o else ""))


def check_leakage_bounds(rep: Report, rows: list[dict]) -> None:
    o = []
    for r in rows:
        high = _int_or_zero(r.get("n_train_hits_high", ""))
        tot  = _int_or_zero(r.get("n_train_hits_total", ""))
        raw  = _int_or_zero(r.get("rawcontigs", ""))
        if not (high <= tot <= raw + 1e-9):
            # BLAST -max_target_seqs 1 caps hits per query at 1, so total <= raw
            # holds by construction; if violated we've a plumbing bug.
            o.append(f"high={high} total={tot} rawcontigs={raw} at "
                     f"({r['strategy']}/{r['fold_id']}/{r['assembler']})")
    check(rep, "I09  n_train_hits_high <= n_train_hits_total <= rawcontigs",
          ok = (len(o) == 0),
          detail = f"{len(o)} offenders" + (f"; first: {o[0]}" if o else ""))


def check_contig_count_agree(rep: Report, rows: list[dict]) -> None:
    o = []
    for r in rows:
        n4  = _int_or_zero(r.get("n_contigs", ""))
        raw = _int_or_zero(r.get("rawcontigs", ""))
        if n4 != raw:
            o.append(f"n_contigs={n4} != rawcontigs={raw} at "
                     f"({r['strategy']}/{r['fold_id']}/{r['assembler']})")
    check(rep, "I10  Stage 4 n_contigs == Stage 5 rawcontigs",
          ok = (len(o) == 0),
          detail = f"{len(o)} offenders" + (f"; first: {o[0]}" if o else ""))


def check_summary_row_count(rep: Report, summary_rows: list[dict],
                            include_assembler_marginal: bool,
                            include_strategy_marginal: bool,
                            include_grand_pool: bool,
                            n_strategies: int,
                            n_assemblers: int) -> None:
    expected = n_strategies * n_assemblers
    if include_assembler_marginal:
        expected += n_assemblers
    if include_strategy_marginal:
        expected += n_strategies
    if include_grand_pool:
        expected += 1
    check(rep, f"I11  strategy_summary row count == {expected}",
          ok = (len(summary_rows) == expected),
          detail = f"observed={len(summary_rows)}")


def check_leakage_summary_cardinality(rep: Report,
                                      leakage_rows: list[dict],
                                      accuracy_rows: list[dict]) -> None:
    check(rep, "I12  leakage_summary rows == accuracy_manifest rows",
          ok = (len(leakage_rows) == len(accuracy_rows)),
          detail = f"leakage={len(leakage_rows)}  accuracy={len(accuracy_rows)}")


def check_advisory_s0_grimm1(rep: Report, rows: list[dict]) -> None:
    offenders = [r for r in rows
                 if r["strategy"] == "s0_vfold_random"
                 and _int_or_zero(r.get("grimm_type_1_flag", "")) != 0]
    check(rep, "A01  grimm_type_1_flag==0 for all s0_vfold_random rows",
          ok = (len(offenders) == 0),
          detail = f"{len(offenders)} s0 rows carry grimm_type_1_flag=1",
          severity = "ADVISORY")


def check_advisory_finite_cif(rep: Report, rows: list[dict]) -> None:
    from collections import defaultdict
    per_asm: dict[str, list[float]] = defaultdict(list)
    for r in rows:
        v = _float_or_nan(r.get("CIF_assembly", ""))
        if not math.isnan(v):
            per_asm[r["assembler"]].append(v)
    bad = [a for a, vs in per_asm.items() if not vs]
    check(rep, "A02  every assembler has >=1 finite CIF_assembly",
          ok = (len(bad) == 0),
          detail = f"assemblers with all-NA CIF: {bad}" if bad else "ok",
          severity = "ADVISORY")


# -----------------------------------------------------------------
# Report emission
# -----------------------------------------------------------------

def emit_report(rep: Report, out_path: str) -> None:
    Path(os.path.dirname(out_path) or ".").mkdir(parents=True, exist_ok=True)
    n_pass = sum(1 for c in rep.checks if c.passed)
    n_fail = sum(1 for c in rep.checks
                 if (not c.passed) and c.severity == "REQUIRED")
    n_advisory_fail = sum(1 for c in rep.checks
                          if (not c.passed) and c.severity == "ADVISORY")
    verdict = "FAIL" if rep.any_required_failed() else "PASS"

    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write(f"# Stage 5 accuracy invariants report\n")
        fh.write(f"# verdict: {verdict}\n")
        fh.write(f"# required_pass={n_pass - n_advisory_fail if verdict=='PASS' else n_pass}  "
                 f"required_fail={n_fail}  advisory_fail={n_advisory_fail}\n")
        fh.write("#\n")
        for c in rep.checks:
            tag = ("OK  " if c.passed else "FAIL")
            if c.severity == "ADVISORY" and not c.passed:
                tag = "ADV "
            fh.write(f"{tag}  {c.name}\n")
            if c.detail:
                for line in c.detail.splitlines():
                    fh.write(f"        {line}\n")
        fh.write("#\n")
        fh.write(f"# {verdict}\n")


# -----------------------------------------------------------------
# Entrypoint
# -----------------------------------------------------------------

def run(accuracy_manifest: str,
        strategy_summary:  str,
        leakage_summary:   str,
        assembly_manifest: str,
        assembly_manifest_sha256: str,
        report_path:       str,
        expected_row_count: int = 120,
        expected_col_count: int = 44,
        include_assembler_marginal: bool = True,
        include_strategy_marginal:  bool = True,
        include_grand_pool:         bool = True) -> int:

    rep = Report()

    a5 = _read_tsv(accuracy_manifest)
    a4 = _read_tsv(assembly_manifest)
    ss = _read_tsv(strategy_summary)
    lk = _read_tsv(leakage_summary)

    n_strategies = len(set(r["strategy"]  for r in a5))
    n_assemblers = len(set(r["assembler"] for r in a5))

    check_row_count(rep, a5, expected_row_count)
    check_col_count(rep, accuracy_manifest, expected_col_count)
    check_key_coverage(rep, a4, a5)
    check_stage4_checksum(rep, assembly_manifest, assembly_manifest_sha256)
    check_probability_ranges(rep, a5)
    check_precision_ordering(rep, a5)
    check_tp_bounds(rep, a5)
    check_sens_denom(rep, a5)
    check_three_way_partition(rep, a5)
    check_leakage_bounds(rep, a5)
    check_contig_count_agree(rep, a5)
    check_summary_row_count(rep, ss,
                            include_assembler_marginal,
                            include_strategy_marginal,
                            include_grand_pool,
                            n_strategies, n_assemblers)
    check_leakage_summary_cardinality(rep, lk, a5)
    check_advisory_s0_grimm1(rep, a5)
    check_advisory_finite_cif(rep, a5)

    emit_report(rep, report_path)

    if rep.any_required_failed():
        print(f"FAIL  qc_accuracy_invariants  see {report_path}", file=sys.stderr)
        return 2
    print(f"OK  qc_accuracy_invariants  see {report_path}", file=sys.stderr)
    return 0


def _cli() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--accuracy_manifest", required=True)
    p.add_argument("--strategy_summary",  required=True)
    p.add_argument("--leakage_summary",   required=True)
    p.add_argument("--assembly_manifest", required=True)
    p.add_argument("--assembly_manifest_sha256", required=True)
    p.add_argument("--report", required=True)
    p.add_argument("--expected_row_count", type=int, default=120)
    p.add_argument("--expected_col_count", type=int, default=44)
    p.add_argument("--no_assembler_marginal", action="store_true")
    p.add_argument("--no_strategy_marginal",  action="store_true")
    p.add_argument("--no_grand_pool",         action="store_true")
    return p.parse_args()


if __name__ == "__main__":
    try:
        snakemake  # type: ignore[name-defined]
        rc = run(
            accuracy_manifest = str(snakemake.input.accuracy_manifest),    # noqa: F821
            strategy_summary  = str(snakemake.input.strategy_summary),     # noqa: F821
            leakage_summary   = str(snakemake.input.leakage_summary),      # noqa: F821
            assembly_manifest = str(snakemake.input.assembly_manifest),    # noqa: F821
            assembly_manifest_sha256 =
                str(snakemake.input.assembly_manifest_sha256),             # noqa: F821
            report_path       = str(snakemake.output.report),              # noqa: F821
            expected_row_count = int(snakemake.params.expected_row_count), # noqa: F821
            expected_col_count = int(snakemake.params.expected_col_count), # noqa: F821
            include_assembler_marginal =
                bool(snakemake.params.include_assembler_marginal),         # noqa: F821
            include_strategy_marginal =
                bool(snakemake.params.include_strategy_marginal),          # noqa: F821
            include_grand_pool =
                bool(snakemake.params.include_grand_pool),                 # noqa: F821
        )
        # IMPORTANT: always exit rc=0 in Snakemake mode so the report survives.
        # A non-zero exit would cause Snakemake to delete the report as a
        # "possibly corrupted" output, hiding the very information the user
        # needs to diagnose the invariant failures. The verdict ("PASS" or
        # "FAIL") is written into the report as `# verdict: PASS|FAIL`, and
        # the downstream `stage5_verdict_gate` rule reads that line and halts
        # the pipeline on FAIL without any output file to delete.
        _ = rc
        sys.exit(0)
    except NameError:
        args = _cli()
        rc = run(
            args.accuracy_manifest, args.strategy_summary,
            args.leakage_summary, args.assembly_manifest,
            args.assembly_manifest_sha256, args.report,
            args.expected_row_count, args.expected_col_count,
            not args.no_assembler_marginal,
            not args.no_strategy_marginal,
            not args.no_grand_pool,
        )
        # CLI mode preserves the rc for direct users (scripts, shell one-liners,
        # or debuggers that want to halt on FAIL without a second rule).
        sys.exit(rc)
