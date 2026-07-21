#!/usr/bin/env python3
"""manuscript_data_availability.py

Stage 6 - auto-generate two GigaScience-format Markdown snippets that the
user copy-pastes into the manuscript.docx (Ronda 3 Q13 = D: no direct
.docx mutation).

Snippets emitted:
  1. data_availability.md
        GigaScience "Data Availability" section. Lists the Zenodo DOI
        placeholder, GitHub repo placeholder, and the SHA-256 lineage of
        every stage manifest.
  2. availability_and_requirements.md
        GigaScience "Availability of supporting source code and requirements"
        section. Project name, home page, OS, programming languages,
        licensing, tool version pins from the conda envs.

Both include the config MD5 (from the runtime config.yaml) so a reader
can verify byte-identical reproducibility.

No `from __future__ import annotations` -- Snakemake `script:` preamble
(see snakemake_script_gotchas item 1).
"""

import argparse
import hashlib
import os
import sys
from pathlib import Path
from typing import Any

import yaml


# -----------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------

def _sha256(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _sha256_short(path: str) -> str:
    return _sha256(path)[:16]


def _md5(path: str) -> str:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _write(path: str, body: str) -> None:
    Path(os.path.dirname(path) or ".").mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(body)


def _rel(path: str, workdir: str) -> str:
    try:
        return os.path.relpath(path, workdir)
    except ValueError:
        return path


# -----------------------------------------------------------------
# Snippet builders
# -----------------------------------------------------------------

DATA_AVAILABILITY_TEMPLATE = """\
## Data Availability

The datasets supporting the results of this article are available in the
{repo_name} Zenodo record ([DOI: {zenodo_doi}]({zenodo_url})), and in the
{repo_name} GitHub repository ([{github_url}]({github_url})).

All analyses in this manuscript can be reproduced from the versioned
ConoServer snapshot **{conoserver_version}** using the Snakemake
workflow shipped with the repository:

```bash
git clone {github_url}
cd _snakemake_redesign
snakemake --use-conda --cores 6 -s workflow/Snakefile stage6
```

The pipeline produces byte-identical outputs across machines when the
same conda-lock environments are resolved. The following SHA-256 lineage
documents the intermediate artefacts of the run that generated this
manuscript:

| Stage | Artefact | SHA-256 (first 16 chars) |
|-------|----------|--------------------------|
{sha_table_rows}

The runtime `config.yaml` used for this analysis has MD5
`{config_md5}`; any change to that file will invalidate the SHA-256
lineage above.
"""


AVAILABILITY_TEMPLATE = """\
## Availability of Supporting Source Code and Requirements

- **Project name:** {repo_name}
- **Project home page:** {github_url}
- **Operating system(s):** macOS (Apple Silicon and Intel), Linux (any
  distribution with Conda >= 23.11), Windows Subsystem for Linux 2
- **Programming languages:** Python (>= 3.11), R (>= 4.3), Bash
- **Workflow engine:** Snakemake (>= 9.0), invoked via
  `snakemake --use-conda ...`
- **Other requirements:**
{req_bullets}
- **License:** MIT
- **RRID:** SCR_XXXXXXX (pending)
- **Archive:** [DOI: {zenodo_doi}]({zenodo_url})

Reproducibility metadata: `config.yaml` MD5 `{config_md5}`; ConoServer
snapshot **{conoserver_version}**.
"""


def _build_sha_table_rows(sha_files: dict) -> str:
    """sha_files: dict of stage_label -> (artefact_display_path, sha256_hex)."""
    lines = []
    for stage, (artefact, sha) in sha_files.items():
        short = sha[:16] + "…"
        lines.append(f"| {stage} | `{artefact}` | `{short}` |")
    return "\n".join(lines)


def _extract_env_pins(env_dir: str) -> list:
    """Return `[('envname', ['pkg>=ver', ...]), ...]` for every yaml in env_dir."""
    envs = []
    if not os.path.isdir(env_dir):
        return envs
    for name in sorted(os.listdir(env_dir)):
        if not name.endswith(".yaml"):
            continue
        with open(os.path.join(env_dir, name), "r", encoding="utf-8") as fh:
            spec = yaml.safe_load(fh) or {}
        env_name = spec.get("name", name.replace(".yaml", ""))
        deps = spec.get("dependencies", []) or []
        pkg_pins = [str(d) for d in deps if isinstance(d, str)]
        envs.append((env_name, pkg_pins))
    return envs


def _build_req_bullets(envs: list) -> str:
    """Compact human-readable bullet list, one per env."""
    bullets = []
    for env_name, pkgs in envs:
        if not pkgs:
            continue
        preview = ", ".join(pkgs[:6])
        if len(pkgs) > 6:
            preview += f" (and {len(pkgs) - 6} more)"
        bullets.append(f"    - `{env_name}`: {preview}")
    return "\n".join(bullets) if bullets else "    - (no conda envs discovered)"


# -----------------------------------------------------------------
# Entrypoint
# -----------------------------------------------------------------

def build_snippets(config_path: str,
                   assembly_manifest_sha256: str,
                   accuracy_manifest_sha256: str,
                   strategy_summary_sha256:  str,
                   leakage_summary_sha256:   str,
                   env_dir:            str,
                   workdir:            str,
                   out_data_avail:     str,
                   out_availability:   str) -> None:

    with open(config_path, "r", encoding="utf-8") as fh:
        cfg = yaml.safe_load(fh)

    conoserver_version = cfg["conoserver"]["version"]
    zenodo_doi         = cfg["analysis"]["manuscript_snippets"]["zenodo_doi_placeholder"]
    github_url         = cfg["analysis"]["manuscript_snippets"]["github_repo_placeholder"]

    def load_sha(sha_file: str) -> tuple:
        # Sha files have format: "<hexdigest>  <basename>"
        line = ""
        if os.path.exists(sha_file):
            with open(sha_file, "r", encoding="utf-8") as fh:
                line = fh.readline().strip()
        if not line:
            return ("<pending>", "<pending>")
        parts = line.split()
        return (parts[1] if len(parts) > 1 else "<unknown>",
                parts[0])

    sha_files = {}
    for label, sha_file in [
        ("Stage 4 assemblies", assembly_manifest_sha256),
        ("Stage 5 accuracy",   accuracy_manifest_sha256),
        ("Stage 5 marginals",  strategy_summary_sha256),
        ("Stage 5 leakage",    leakage_summary_sha256),
    ]:
        artefact, sha = load_sha(sha_file)
        sha_files[label] = (artefact, sha)

    sha_table_rows = _build_sha_table_rows(sha_files)
    envs           = _extract_env_pins(env_dir)
    req_bullets    = _build_req_bullets(envs)
    config_md5     = _md5(config_path)

    zenodo_url  = f"https://doi.org/{zenodo_doi}"
    repo_name   = os.path.basename(github_url.rstrip("/"))

    data_avail_body = DATA_AVAILABILITY_TEMPLATE.format(
        repo_name          = repo_name,
        zenodo_doi         = zenodo_doi,
        zenodo_url         = zenodo_url,
        github_url         = github_url,
        conoserver_version = conoserver_version,
        sha_table_rows     = sha_table_rows,
        config_md5         = config_md5,
    )
    availability_body = AVAILABILITY_TEMPLATE.format(
        repo_name          = repo_name,
        github_url         = github_url,
        req_bullets        = req_bullets,
        zenodo_doi         = zenodo_doi,
        zenodo_url         = zenodo_url,
        config_md5         = config_md5,
        conoserver_version = conoserver_version,
    )

    _write(out_data_avail,   data_avail_body)
    _write(out_availability, availability_body)

    print(f"OK  manuscript_snippets  data_availability={_rel(out_data_avail, workdir)}  "
          f"availability={_rel(out_availability, workdir)}  "
          f"config_md5={config_md5[:12]}...",
          file=sys.stderr)


def _cli() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--config", required=True)
    p.add_argument("--assembly_manifest_sha256", required=True)
    p.add_argument("--accuracy_manifest_sha256", required=True)
    p.add_argument("--strategy_summary_sha256",  required=True)
    p.add_argument("--leakage_summary_sha256",   required=True)
    p.add_argument("--env_dir",             required=True)
    p.add_argument("--workdir",             default=".")
    p.add_argument("--out_data_avail",      required=True)
    p.add_argument("--out_availability",    required=True)
    return p.parse_args()


if __name__ == "__main__":
    try:
        snakemake  # type: ignore[name-defined]
        build_snippets(
            config_path                = "config/config.yaml",
            assembly_manifest_sha256   = str(snakemake.input.assembly_manifest_sha256),  # noqa: F821
            accuracy_manifest_sha256   = str(snakemake.input.accuracy_manifest_sha256),  # noqa: F821
            strategy_summary_sha256    = str(snakemake.input.strategy_summary_sha256),   # noqa: F821
            leakage_summary_sha256     = str(snakemake.input.leakage_summary_sha256),    # noqa: F821
            env_dir                    = "workflow/envs",
            workdir                    = ".",
            out_data_avail             = str(snakemake.output.data_availability),        # noqa: F821
            out_availability           = str(snakemake.output.availability),             # noqa: F821
        )
    except NameError:
        args = _cli()
        build_snippets(
            args.config,
            args.assembly_manifest_sha256, args.accuracy_manifest_sha256,
            args.strategy_summary_sha256,  args.leakage_summary_sha256,
            args.env_dir, args.workdir,
            args.out_data_avail, args.out_availability,
        )
