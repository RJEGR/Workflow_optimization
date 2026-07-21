#!/usr/bin/env python3
"""qc_analysis_invariants.py

Stage 6 - final QC gate for the Analysis stage. Same architecture as
Stage 5 (see snakemake_script_gotchas item 5):
  * ALWAYS exit rc=0. Verdict is written into the report header as
    `# verdict: PASS|FAIL` and the sibling `stage6_verdict_gate`
    shell rule reads that and halts the pipeline on FAIL.
  * The report file therefore survives the failure and is inspectable.

Non-negotiable invariants (any failure => verdict FAIL):
  I01  All 5 publication tables exist and are non-empty.
  I02  All 12 figure files exist (6 x {png, pdf}) and are non-empty.
  I03  table_marginals_by_strategy_assembler.tsv has 16 rows (base 9 +
       3 asm-marginal + 3 strat-marginal + 1 grand-pool per config).
  I04  All numeric probability columns in the marginals table are in
       [0, 1] or NA (NA only for pooled cells if applicable).
  I05  table_wilcoxon_pairwise.tsv has an integer number of rows
       equal to len(pairs) x n_assemblers, and every non-NA p_adj is
       in (0, 1].
  I06  table_kruskal_wallis.tsv contains at least one row (the GLOBAL
       KW test); Dunn rows are optional and depend on the KW p-value.
  I07  table1_cif_per_assembler.tsv has one row per assembler and
       CIF_ci_lo <= mean_CIF <= CIF_ci_hi where finite.
  I08  Stage 5 accuracy_manifest.tsv sha256 unchanged (recomputed).
  I09  Both manuscript snippets exist and are non-empty.
  I10  Snippets contain the {config_md5} substitution placeholder
       correctly filled (32 hex chars, not "{{config_md5}}").

Advisory (record only, do NOT fail):
  A01  Any Wilcoxon p_adj < 0.05 (i.e. significant strategy effect).
  A02  KW global p_value < 0.05 (assembler-effect signal).

No `from __future__ import annotations` -- Snakemake preamble gotcha.
"""

import argparse
import csv
import hashlib
import math
import os
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Optional


@dataclass
class Check:
    name:     str
    severity: str = "REQUIRED"
    passed:   bool = True
    detail:   str = ""


@dataclass
class Report:
    checks: list = field(default_factory=list)
    def add(self, c: Check) -> None: self.checks.append(c)
    def any_required_failed(self) -> bool:
        return any((not c.passed) and c.severity == "REQUIRED"
                   for c in self.checks)


def check(rep: Report, name: str, ok: bool, detail: str = "",
          severity: str = "REQUIRED") -> None:
    rep.add(Check(name=name, severity=severity, passed=ok, detail=detail))


def _read_tsv(path: str) -> list:
    if not os.path.exists(path):
        return []
    with open(path, "r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _sha256(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _parse_sha_file(path: str) -> str:
    with open(path, "r", encoding="utf-8") as fh:
        line = fh.readline().strip()
    return line.split()[0] if line else ""


def _float_or_nan(s: Any) -> float:
    if s is None or s == "" or s == "NA":
        return float("nan")
    try:
        return float(s)
    except (ValueError, TypeError):
        return float("nan")


# -----------------------------------------------------------------
# Invariants
# -----------------------------------------------------------------

def check_tables_exist(rep: Report, table_paths: dict) -> None:
    offenders = [name for name, p in table_paths.items()
                 if (not os.path.exists(p)) or os.path.getsize(p) == 0]
    check(rep, f"I01  all {len(table_paths)} publication tables exist and non-empty",
          ok = (not offenders),
          detail = f"missing_or_empty={offenders}" if offenders else "ok")


def check_figures_exist(rep: Report, figure_paths: list) -> None:
    offenders = [p for p in figure_paths
                 if (not os.path.exists(p)) or os.path.getsize(p) == 0]
    check(rep, f"I02  all {len(figure_paths)} figure files exist and non-empty",
          ok = (not offenders),
          detail = f"{len(offenders)} missing/empty; first: {offenders[0] if offenders else 'ok'}")


def check_marginals_row_count(rep: Report, marginals_rows: list,
                              expected: int) -> None:
    check(rep, f"I03  marginals table row count == {expected}",
          ok = (len(marginals_rows) == expected),
          detail = f"observed={len(marginals_rows)}")


def check_marginals_prob_ranges(rep: Report, rows: list) -> None:
    prob_cols = ("Precision (mean)", "Sensitivity (mean)", "F1 (mean)",
                 "Precision-OOD (mean)", "Precision-combined (mean)")
    off = []
    for r in rows:
        for c in prob_cols:
            v = _float_or_nan(r.get(c, ""))
            if math.isnan(v):
                continue
            if v < 0.0 or v > 1.0:
                off.append(f"{c}={v:.4f} at strategy={r.get('Strategy','?')}"
                           f" assembler={r.get('Assembler','?')}")
    check(rep, "I04  marginals probabilities in [0,1] or NA",
          ok = (not off),
          detail = f"{len(off)} offenders" + (f"; first: {off[0]}" if off else ""))


def check_wilcoxon_shape(rep: Report, wilcoxon_rows: list,
                         expected_rows: int) -> None:
    row_count_ok = (len(wilcoxon_rows) == expected_rows)
    padj_ok = True
    padj_off = []
    for r in wilcoxon_rows:
        v = _float_or_nan(r.get("p_adj", ""))
        if math.isnan(v):
            continue
        if not (0.0 < v <= 1.0):
            padj_ok = False
            padj_off.append(f"p_adj={v} for {r.get('strategy_a')}"
                            f" vs {r.get('strategy_b')} / {r.get('assembler')}")
    check(rep, f"I05  wilcoxon table has {expected_rows} rows and p_adj in (0,1]",
          ok = row_count_ok and padj_ok,
          detail = (f"observed_rows={len(wilcoxon_rows)}, "
                    f"padj_offenders={len(padj_off)}"
                    + (f"; first: {padj_off[0]}" if padj_off else "")))


def check_kw_present(rep: Report, kw_rows: list) -> None:
    has_global = any(r.get("test") == "kruskal_wallis" for r in kw_rows)
    check(rep, "I06  Kruskal-Wallis table has at least one global row",
          ok = has_global,
          detail = f"n_rows={len(kw_rows)}"
                    + (" (with post-hoc)" if len(kw_rows) > 1 else ""))


def check_table1_ci(rep: Report, table1_rows: list) -> None:
    off = []
    for r in table1_rows:
        m  = _float_or_nan(r.get("mean_CIF"))
        lo = _float_or_nan(r.get("CIF_ci_lo"))
        hi = _float_or_nan(r.get("CIF_ci_hi"))
        if any(math.isnan(v) for v in (m, lo, hi)):
            continue  # partial CI OK when n < 2 defined values
        if not (lo - 1e-9 <= m <= hi + 1e-9):
            off.append(f"CIF_ci_lo={lo} <= mean_CIF={m} <= CIF_ci_hi={hi} "
                       f"violated for assembler={r.get('assembler')}")
    check(rep, "I07  table1 CIF bootstrap CIs bracket the point estimate",
          ok = (not off),
          detail = f"{len(off)} offenders" + (f"; first: {off[0]}" if off else ""))


def check_stage5_sha_unchanged(rep: Report, current: str, expected_file: str) -> None:
    if not os.path.exists(expected_file):
        check(rep, "I08  Stage 5 accuracy_manifest sha256 verified",
              ok = False,
              detail = f"expected sha file not found: {expected_file}")
        return
    expected = _parse_sha_file(expected_file)
    actual   = _sha256(current)
    ok = (expected == actual) and (len(expected) == 64)
    check(rep, "I08  Stage 5 accuracy_manifest sha256 verified", ok,
          detail = f"expected={expected[:16]}...  actual={actual[:16]}...")


def check_snippets_nonempty(rep: Report, snippet_paths: dict) -> None:
    off = [name for name, p in snippet_paths.items()
           if (not os.path.exists(p)) or os.path.getsize(p) == 0]
    check(rep, "I09  manuscript snippets exist and non-empty",
          ok = (not off),
          detail = f"missing_or_empty={off}" if off else "ok")


_MD5_RE = re.compile(r"config\.yaml.*MD5[`\s]*`([0-9a-f]{32})`", re.IGNORECASE)


def check_snippets_md5_filled(rep: Report, snippet_paths: dict) -> None:
    off = []
    for name, p in snippet_paths.items():
        if not os.path.exists(p):
            continue
        with open(p, "r", encoding="utf-8") as fh:
            body = fh.read()
        if "{config_md5}" in body:
            off.append(f"{name}: raw '{{config_md5}}' placeholder present")
            continue
        if not _MD5_RE.search(body):
            off.append(f"{name}: no 32-hex MD5 found")
    check(rep, "I10  snippets contain resolved config MD5 (no raw placeholder)",
          ok = (not off),
          detail = f"{len(off)} offenders" + (f"; first: {off[0]}" if off else ""))


def check_advisory_wilcoxon_signif(rep: Report, wilcoxon_rows: list) -> None:
    sig = [r for r in wilcoxon_rows
           if not math.isnan(_float_or_nan(r.get("p_adj")))
           and _float_or_nan(r.get("p_adj")) < 0.05]
    check(rep, "A01  any wilcoxon p_adj < 0.05",
          ok = True,  # advisory: never fails
          detail = (f"{len(sig)} significant contrast(s)"
                    if sig else "no significant contrasts"),
          severity = "ADVISORY")


def check_advisory_kw_signif(rep: Report, kw_rows: list) -> None:
    global_row = next((r for r in kw_rows if r.get("test") == "kruskal_wallis"),
                      None)
    if global_row is None:
        check(rep, "A02  KW global p < 0.05", ok = True,
              detail = "no global row present", severity = "ADVISORY")
        return
    p = _float_or_nan(global_row.get("p_value"))
    check(rep, "A02  KW global p < 0.05",
          ok = True,
          detail = f"p={p:.4g}" + (" (significant)" if p < 0.05 else " (n.s.)"),
          severity = "ADVISORY")


# -----------------------------------------------------------------
# Report emission
# -----------------------------------------------------------------

def emit_report(rep: Report, out_path: str) -> None:
    Path(os.path.dirname(out_path) or ".").mkdir(parents=True, exist_ok=True)
    n_pass = sum(1 for c in rep.checks
                 if c.passed and c.severity == "REQUIRED")
    n_fail = sum(1 for c in rep.checks
                 if (not c.passed) and c.severity == "REQUIRED")
    n_adv  = sum(1 for c in rep.checks if c.severity == "ADVISORY")
    verdict = "FAIL" if rep.any_required_failed() else "PASS"

    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write("# Stage 6 analysis invariants report\n")
        fh.write(f"# verdict: {verdict}\n")
        fh.write(f"# required_pass={n_pass}  required_fail={n_fail}  "
                 f"advisory={n_adv}\n")
        fh.write("#\n")
        for c in rep.checks:
            tag = "OK  " if c.passed else "FAIL"
            if c.severity == "ADVISORY":
                tag = "ADV "
            fh.write(f"{tag}  {c.name}\n")
            if c.detail:
                for line in c.detail.splitlines():
                    fh.write(f"        {line}\n")
        fh.write("#\n")
        fh.write(f"# {verdict}\n")


def run(table_paths:      dict,
        figure_paths:     list,
        snippet_paths:    dict,
        stage5_accuracy_manifest: str,
        stage5_accuracy_sha_file: str,
        report_path:      str,
        expected_marginals_rows:  int = 16,
        expected_wilcoxon_rows:   int = 9) -> int:

    rep = Report()

    check_tables_exist(rep, table_paths)
    check_figures_exist(rep, figure_paths)

    marg_rows  = _read_tsv(table_paths.get("marginals", ""))
    wilc_rows  = _read_tsv(table_paths.get("wilcoxon",  ""))
    kw_rows    = _read_tsv(table_paths.get("kruskal",   ""))
    table1_rows = _read_tsv(table_paths.get("table1",   ""))

    check_marginals_row_count(rep, marg_rows, expected_marginals_rows)
    check_marginals_prob_ranges(rep, marg_rows)
    check_wilcoxon_shape(rep, wilc_rows, expected_wilcoxon_rows)
    check_kw_present(rep, kw_rows)
    check_table1_ci(rep, table1_rows)
    check_stage5_sha_unchanged(rep, stage5_accuracy_manifest,
                               stage5_accuracy_sha_file)
    check_snippets_nonempty(rep, snippet_paths)
    check_snippets_md5_filled(rep, snippet_paths)

    check_advisory_wilcoxon_signif(rep, wilc_rows)
    check_advisory_kw_signif(rep, kw_rows)

    emit_report(rep, report_path)

    if rep.any_required_failed():
        print(f"FAIL  qc_analysis_invariants  see {report_path}", file=sys.stderr)
        return 2
    print(f"OK    qc_analysis_invariants  see {report_path}", file=sys.stderr)
    return 0


def _cli() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--table1",            required=True)
    p.add_argument("--marginals",         required=True)
    p.add_argument("--wilcoxon",          required=True)
    p.add_argument("--kruskal",           required=True)
    p.add_argument("--subgroup",          required=True)
    p.add_argument("--figures", nargs="+", required=True)
    p.add_argument("--data_availability", required=True)
    p.add_argument("--availability",      required=True)
    p.add_argument("--stage5_accuracy_manifest", required=True)
    p.add_argument("--stage5_accuracy_sha256",   required=True)
    p.add_argument("--report", required=True)
    p.add_argument("--expected_marginals_rows", type=int, default=16)
    p.add_argument("--expected_wilcoxon_rows",  type=int, default=9)
    return p.parse_args()


if __name__ == "__main__":
    try:
        snakemake  # type: ignore[name-defined]
        table_paths = {
            "table1":    str(snakemake.input.table1),               # noqa: F821
            "marginals": str(snakemake.input.marginals),            # noqa: F821
            "wilcoxon":  str(snakemake.input.wilcoxon),             # noqa: F821
            "kruskal":   str(snakemake.input.kruskal),              # noqa: F821
            "subgroup":  str(snakemake.input.subgroup),             # noqa: F821
        }
        figure_paths = list(snakemake.input.figures)                # noqa: F821
        snippet_paths = {
            "data_availability": str(snakemake.input.data_availability),  # noqa: F821
            "availability":      str(snakemake.input.availability),       # noqa: F821
        }
        rc = run(
            table_paths            = table_paths,
            figure_paths           = figure_paths,
            snippet_paths          = snippet_paths,
            stage5_accuracy_manifest = str(snakemake.input.stage5_accuracy_manifest),  # noqa: F821
            stage5_accuracy_sha_file = str(snakemake.input.stage5_accuracy_sha256),    # noqa: F821
            report_path            = str(snakemake.output.report),        # noqa: F821
            expected_marginals_rows = int(snakemake.params.expected_marginals_rows),   # noqa: F821
            expected_wilcoxon_rows  = int(snakemake.params.expected_wilcoxon_rows),    # noqa: F821
        )
        # Always exit 0 -- see snakemake_script_gotchas item 5. The
        # stage6_verdict_gate rule reads the report and halts on FAIL.
        _ = rc
        sys.exit(0)
    except NameError:
        args = _cli()
        table_paths = {
            "table1": args.table1, "marginals": args.marginals,
            "wilcoxon": args.wilcoxon, "kruskal": args.kruskal,
            "subgroup": args.subgroup,
        }
        snippet_paths = {
            "data_availability": args.data_availability,
            "availability":      args.availability,
        }
        rc = run(
            table_paths            = table_paths,
            figure_paths           = args.figures,
            snippet_paths          = snippet_paths,
            stage5_accuracy_manifest = args.stage5_accuracy_manifest,
            stage5_accuracy_sha_file = args.stage5_accuracy_sha256,
            report_path            = args.report,
            expected_marginals_rows = args.expected_marginals_rows,
            expected_wilcoxon_rows  = args.expected_wilcoxon_rows,
        )
        sys.exit(rc)   # CLI mode: propagate rc for scripted callers.
