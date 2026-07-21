#!/usr/bin/env python3
"""
validate_stage1_pyport.py
-------------------------
Pure-Python port of the three R scripts in workflow/scripts/, used ONLY to
validate Stage 1 end-to-end in a sandboxed environment where conda / R /
Bioconductor cannot be installed (e.g. CI dry-checks or a network-restricted
host). This script is NOT shipped as part of the production pipeline; it is
kept here as a reproducibility harness.

Mirrors the R logic byte-for-byte:
  1) parse_conoserver_xml.R   -> tidy TSV
  2) filter_records.R         -> apply the four config filters
  3) emit_paired_fasta.R      -> paired FASTA + invariants

Run:
  python3 tests/integration/validate_stage1_pyport.py \
          <local_xml>  <version>  <out_dir>
"""

from __future__ import annotations
import csv
import gzip
import io
import json
import re
import sys
from datetime import datetime, timezone
from pathlib import Path

from lxml import etree

# ---- Config knobs (mirrors config/config.yaml -> filters:) ------------------
MIN_NUC_LEN = 100
REQUIRE_M_START = True
DROP_PATENT = True
FORBID_AMBIGUOUS = True

SAFE_RE = re.compile(r"[^A-Za-z0-9._-]")
INVARIANT_RE = re.compile(r"^[A-Za-z0-9._-]+$")


def now() -> str:
    return datetime.now(timezone.utc).strftime("%FT%TZ")


# ============================================================================
# Stage 1.2 - parse XML -> rows
# ============================================================================
# ConoServer XML embeds HTML entity references (&alpha;, &mu;, &ouml;, ...)
# in author / title fields. Strict XML doesn't predefine them, so we declare
# them in a synthetic DOCTYPE prepended to the document before parsing.
# This preserves XML semantics (camelCase tags survive) without lossy
# substitution into the body text.
_HTML_ENTITIES = [
    "alpha", "beta", "gamma", "delta", "epsilon", "zeta", "eta", "theta",
    "iota", "kappa", "lambda", "mu", "nu", "xi", "omicron", "pi", "rho",
    "sigma", "tau", "upsilon", "phi", "chi", "psi", "omega",
    "Alpha", "Beta", "Gamma", "Delta", "Epsilon", "Zeta", "Eta", "Theta",
    "Iota", "Kappa", "Lambda", "Mu", "Nu", "Xi", "Omicron", "Pi", "Rho",
    "Sigma", "Tau", "Upsilon", "Phi", "Chi", "Psi", "Omega",
    "aacute", "eacute", "iacute", "oacute", "uacute",
    "auml", "euml", "iuml", "ouml", "uuml",
    "agrave", "egrave", "igrave", "ograve", "ugrave",
    "ntilde", "ccedil", "micro",
]


def _inject_entity_doctype(xml_bytes: bytes) -> bytes:
    """Prepend a DOCTYPE that declares the HTML entities ConoServer uses."""
    head = b"<?xml version=\"1.0\"?>"
    decl = "\n".join(f'  <!ENTITY {e} "&#x{ord(name):04X};">'
                     for e, name in zip(_HTML_ENTITIES, _HTML_ENTITIES)) \
        if False else "\n".join(
            f'  <!ENTITY {e} "{html_entity_char(e)}">'
            for e in _HTML_ENTITIES
        )
    doctype = (f"<!DOCTYPE conoserver [\n{decl}\n]>\n").encode("utf-8")
    if xml_bytes.startswith(head):
        # keep the declaration first, then doctype
        first_close = xml_bytes.find(b"?>") + 2
        return xml_bytes[:first_close] + b"\n" + doctype + xml_bytes[first_close:]
    return doctype + xml_bytes


def html_entity_char(name: str) -> str:
    import html
    return html.unescape("&" + name + ";")


def parse_xml(xml_path: Path) -> list[dict]:
    if str(xml_path).endswith(".gz"):
        with gzip.open(xml_path, "rb") as fh:
            raw = fh.read()
    else:
        raw = Path(xml_path).read_bytes()
    raw = _inject_entity_doctype(raw)
    tree = etree.parse(io.BytesIO(raw))
    root = tree.getroot()
    rows: list[dict] = []
    for entry in root.iterfind(".//entry"):
        def txt(xp: str, scope=entry) -> str | None:
            n = scope.find(xp)
            return n.text if (n is not None and n.text is not None) else None

        name_node = entry.find("./name")
        name_feature = name_node.get("feature") if name_node is not None else None
        prot = entry.find("./proteinsEncoded/protein")

        def prot_field(xp: str) -> str | None:
            if prot is None:
                return None
            return txt(xp, scope=prot)

        seq = txt("./sequence")
        rows.append({
            "entry_id":        txt("./id"),
            "name":            txt("./name"),
            "name_feature":    name_feature,
            "organismLatin":   txt("./organismLatin"),
            "organismDiet":    txt("./organismDiet"),
            "organismRegion":  txt("./organismRegion"),
            "sequence":        seq.upper() if seq else None,
            "proteinId":       prot_field("./proteinId"),
            "proteinName":     prot_field("./proteinName"),
            "geneSuperfamily": prot_field("./geneSuperfamily"),
            "proteinSequence": prot_field("./proteinSequence"),
        })
    return rows


# ============================================================================
# Stage 1.3 - filter
# ============================================================================
def apply_filters(rows: list[dict]) -> tuple[list[dict], list[dict]]:
    report = []
    df = rows

    def step(name: str, enabled: bool, pred):
        nonlocal df
        if not enabled:
            report.append({"filter": name, "enabled": False,
                           "kept": len(df), "dropped": 0})
            return
        kept = [r for r in df if pred(r)]
        report.append({"filter": name, "enabled": True,
                       "kept": len(kept), "dropped": len(df) - len(kept)})
        df = kept

    # See workflow/scripts/02_filter_records.R for the rationale: the
    # feature="patent" attribute is set on every entry, so we filter by the
    # word 'patent' in the name TEXT (matches the legacy R behaviour).
    step("drop_patent_records", DROP_PATENT,
         lambda r: bool(r.get("name")) and ("patent" not in r["name"].lower()))

    step("require_methionine_start", REQUIRE_M_START,
         lambda r: (r.get("proteinSequence") or "").startswith("M"))

    step("forbid_ambiguous_bases", FORBID_AMBIGUOUS,
         lambda r: (r.get("sequence") or "") and ("N" not in r["sequence"]))

    step(f"min_nucleotide_length>={MIN_NUC_LEN}", True,
         lambda r: (r.get("sequence") or "") and len(r["sequence"]) >= MIN_NUC_LEN)

    return df, report


# ============================================================================
# Stage 1.4 - paired dedup + emit
# ============================================================================
def emit_paired(rows: list[dict], out_dir: Path) -> dict:
    cleaned = []
    for r in rows:
        eid = (r.get("entry_id") or "").strip()
        nuc = (r.get("sequence") or "").strip().upper()
        prot = (r.get("proteinSequence") or "").strip().upper()
        if not (eid and nuc and prot):
            continue
        r = dict(r)
        r["entry_id"] = eid
        r["sequence"] = nuc
        r["proteinSequence"] = prot
        r["hits"] = SAFE_RE.sub("_", eid)
        cleaned.append(r)

    # Disambiguate id collisions caused by sanitisation
    seen: dict[str, int] = {}
    for r in cleaned:
        h = r["hits"]
        seen[h] = seen.get(h, 0) + 1
    if any(v > 1 for v in seen.values()):
        counters: dict[str, int] = {}
        for r in cleaned:
            h = r["hits"]
            if seen[h] > 1:
                counters[h] = counters.get(h, 0) + 1
                r["hits"] = f"{h}_{counters[h]}"

    # Paired dedup on (nuc, prot); first hits wins, after sort
    cleaned.sort(key=lambda r: r["hits"])
    by_pair: dict[tuple[str, str], dict] = {}
    for r in cleaned:
        key = (r["sequence"], r["proteinSequence"])
        if key not in by_pair:
            by_pair[key] = {**r, "_collapsed": [r["hits"]]}
        else:
            by_pair[key]["_collapsed"].append(r["hits"])

    deduped = sorted(by_pair.values(), key=lambda r: r["hits"])

    out_dir.mkdir(parents=True, exist_ok=True)
    nuc_fa  = out_dir / "curated_nuc.fasta"
    prot_fa = out_dir / "curated_prot.fasta"
    meta    = out_dir / "curated_metadata.tsv"
    inv     = out_dir / "header_invariants.txt"

    def write_fasta(path: Path, seqs: list[tuple[str, str]]):
        with path.open("w") as fh:
            for name, seq in seqs:
                fh.write(f">{name}\n")
                # 80-char wrap is what writeXStringSet uses by default
                for i in range(0, len(seq), 80):
                    fh.write(seq[i:i+80] + "\n")

    write_fasta(nuc_fa,  [(r["hits"], r["sequence"])        for r in deduped])
    write_fasta(prot_fa, [(r["hits"], r["proteinSequence"]) for r in deduped])

    with meta.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["hits", "geneSuperfamily", "organismLatin",
                    "organismDiet", "organismRegion",
                    "n_collapsed", "merged_ids"])
        for r in deduped:
            w.writerow([
                r["hits"],
                r.get("geneSuperfamily") or "",
                r.get("organismLatin") or "",
                r.get("organismDiet") or "",
                r.get("organismRegion") or "",
                len(r["_collapsed"]),
                ";".join(sorted(set(r["_collapsed"]))),
            ])

    # Invariants
    nuc_names  = [r["hits"] for r in deduped]
    prot_names = nuc_names  # by construction
    inv_lines = [
        f"n_records_nuc={len(nuc_names)}",
        f"n_records_prot={len(prot_names)}",
        f"ids_identical={'TRUE' if nuc_names == prot_names else 'FALSE'}",
        f"mmseqs_safe={'TRUE' if all(INVARIANT_RE.match(n) for n in nuc_names) else 'FALSE'}",
        f"no_pipe_concat={'TRUE' if not any('|' in n for n in nuc_names) else 'FALSE'}",
    ]
    inv.write_text("\n".join(inv_lines) + "\n")
    return {
        "n_dedup": len(deduped),
        "outputs": {
            "nuc_fa": str(nuc_fa),
            "prot_fa": str(prot_fa),
            "meta": str(meta),
            "invariants": str(inv),
        },
    }


# ============================================================================
# Driver
# ============================================================================
def main(argv: list[str]) -> int:
    if len(argv) != 4:
        print(__doc__)
        return 2
    xml_path = Path(argv[1]).resolve()
    version  = argv[2]
    base_out = Path(argv[3]).resolve()

    results_dir = base_out / "results" / "01_curation" / version
    logs_dir    = base_out / "logs"    / "01_curation" / version
    results_dir.mkdir(parents=True, exist_ok=True)
    logs_dir.mkdir(parents=True, exist_ok=True)

    raw_tsv      = results_dir / "conoserver_raw.tsv"
    manifest     = results_dir / "parse_manifest.json"
    filtered_tsv = results_dir / "conoserver_filtered.tsv"
    report_tsv   = results_dir / "filter_report.tsv"

    print(f"[{now()}] STAGE 1.2 parse_conoserver_xml")
    rows = parse_xml(xml_path)
    print(f"  entries parsed: {len(rows)}")

    cols = list(rows[0].keys()) if rows else []
    with raw_tsv.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(cols)
        for r in rows:
            w.writerow([("" if r.get(c) is None else r[c]) for c in cols])
    manifest.write_text(json.dumps({
        "source_xml": str(xml_path),
        "n_entries":  len(rows),
        "parsed_at_utc": now(),
        "parser": "python-lxml port (validation harness)",
    }, indent=2))

    print(f"[{now()}] STAGE 1.3 filter_records")
    filtered, report = apply_filters(rows)
    with filtered_tsv.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(cols)
        for r in filtered:
            w.writerow([("" if r.get(c) is None else r[c]) for c in cols])
    with report_tsv.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["filter", "enabled", "kept", "dropped"])
        for r in report:
            w.writerow([r["filter"], str(r["enabled"]).upper(),
                        r["kept"], r["dropped"]])
    for r in report:
        print(f"  [{r['filter']}] kept={r['kept']} dropped={r['dropped']}")

    print(f"[{now()}] STAGE 1.4 emit_paired_fasta")
    result = emit_paired(filtered, results_dir)
    print(f"  unique (nuc,prot) precursors: {result['n_dedup']}")
    print(f"  outputs under: {results_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
