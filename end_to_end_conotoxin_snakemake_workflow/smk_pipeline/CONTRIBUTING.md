# Contributing to ConotoxinBenchmark

Thank you for considering a contribution. This project follows Open Science and FAIR principles, so a few rules below are stricter than in a typical OSS repository.

## Quick-start (90 seconds)

```bash
git clone https://github.com/<org>/ConotoxinBenchmark.git
cd ConotoxinBenchmark
# Snakemake >= 9 is required; install in any base env you control:
mamba install -c conda-forge -c bioconda "snakemake>=9.0" snakefmt
snakemake -n --use-conda --configfile config/config.yaml   # dry-run Stage 1
snakemake    --use-conda --cores 4 --configfile config/config.yaml   # real run
```

## Where to start

- **First-time contributors:** look for Issues labelled `good-first-issue` or `documentation`.
- **Adding or changing a curation filter:** open an Issue with the **02-curation-rule-request** template before coding.
- **Bumping the ConoServer snapshot:** use the **03-new-conoserver-version** template.

## Stage-1 design notes

### Why the patent filter matches on TEXT, not the `feature` attribute

The ConoServer XML carries a `feature="patent"` attribute on every `<name>` element (verified on the 2025-06-20 snapshot: 3073/3073 entries). The attribute is therefore not a usable discriminator. The legacy R pipeline filters by the word `patent` in the name text itself; about 12.6% of entries on the same snapshot match, which matches expected biology. We preserve that behaviour. If you contribute a change here, please justify with at least one PMID/DOI and include a count delta against the current snapshot.

## Apple Silicon and platform fallbacks

**Status (2026-06-29 final).** Verified empirically via the Bioconda package-file listing on anaconda.org:

| Biostrings | Bioc release | linux-64 | osx-64 | linux-aarch64 | osx-arm64 |
|-----------:|:-------------|:---:|:---:|:---:|:---:|
| 2.66.0     | 3.16 / R 4.2 | yes | yes | no  | no  |
| 2.68.1     | 3.17 / R 4.3 | yes | yes | no  | no  |
| 2.70.1     | 3.18 / R 4.3 | yes | yes | yes | **no**  |
| 2.72.x     | 3.19         | **NEVER PACKAGED in Bioconda** |
| 2.74.0     | 3.20 / R 4.4 | yes | yes | yes | **yes**  |
| 2.78.0     | 3.22 / R 4.5 | yes | yes | yes | **yes**  |

The committed envs pin `bioconductor-biostrings=2.78` / `r-base=4.5`, so **no platform workaround is required on Apple Silicon**. If you need to downgrade for a specific reproduction, the next valid floor with arm64 support is `2.74.0` / `r-base=4.4`.

**Rosetta fallback (only if a future pin regresses arm64 support).** Force conda to use the `osx-64` channel:

```bash
# One-off for a single run:
CONDA_SUBDIR=osx-64 snakemake --use-conda --cores 4 --configfile config/config.yaml
# Permanent for the current conda installation:
conda config --env --set subdir osx-64
```

Rosetta translation overhead is negligible for this workflow (R + mmseqs2 are not SIMD-bound).

**Before bumping any Bioconductor pin**, verify the target version actually exists with osx-arm64 builds in Bioconda — do NOT rely on Bioconductor release notes alone. Bioconda has been known to skip releases (e.g. Bioconductor 3.19 / Biostrings 2.72 was never packaged):

```bash
conda search 'bioconductor-<pkg>' -c bioconda --platform osx-arm64
# or check the file listing directly:
# https://anaconda.org/bioconda/bioconductor-<pkg>/files
```

### ART native compile fallback for osx-arm64

Stage 3 depends on `art_illumina` (Bioconda package `art=2016.06.05`). Confirmed
Bioconda builds: `linux-64`, `osx-64`, `linux-aarch64`. There is **no** native
`osx-arm64` build. If `conda env create -f workflow/envs/simulation.yaml`
fails to resolve `art` on Apple Silicon, use one of the two fallbacks below.

**Fallback A — native compile (recommended for Apple Silicon).** ART is a
small C++ codebase whose only prerequisites are `g++` and GNU GSL, both trivial
on macOS. Download the ART source tarball from
[NIEHS](https://www.niehs.nih.gov/research/resources/software/biostatistics/art)
(the `art_bin_MountRainier` June 2016 release matches the Bioconda pin
byte-for-byte), then:

```bash
# Prerequisites (Homebrew or MacPorts):
brew install gsl                                # provides libgsl / libgslcblas

# Build and install into your user prefix:
tar xzf artsrc06052016.tgz && cd art_src_MountRainier_MacOS
./configure --prefix=$HOME                      # or any prefix on PATH
make
make install

# Expose the resulting binary to Snakemake:
echo 'export PATH="$HOME/bin:$PATH"' >> ~/.zshrc
source ~/.zshrc
which art_illumina && art_illumina 2>&1 | head -1  # sanity check
```

Once `art_illumina` is on `PATH`, **remove or comment out** the `art=2016.06.05`
line in `workflow/envs/simulation.yaml` for your local branch (do not commit
that change). Snakemake will pick up the system binary from `PATH` and the
rest of the env (seqkit, pigz, fastqc, multiqc, samtools) resolves natively
on osx-arm64.

**Fallback B — Rosetta (osx-64 env).** Force the whole Stage 3 env to resolve
under `osx-64`:

```bash
CONDA_SUBDIR=osx-64 conda env create -f workflow/envs/simulation.yaml
```

Slower at build time and adds Rosetta translation overhead at run time, but
requires zero manual compilation. Prefer Fallback A when you plan to iterate
on the pipeline; use Fallback B for a one-off reproduction run.

## Reproducibility rules (non-negotiable)

1. **No hardcoded paths** in scripts. Read everything from `config/config.yaml` or from `snakemake@input/output/params`.
2. **No silent data mutation.** A rule that transforms data must also emit an audit trail (e.g. `filter_report.tsv`).
3. **Never delete a previous snapshot** under `resources/conoserver/<version>/`. Add a new directory instead.
4. **No `rm(list = ls())` or `dev.off()`** at the top of R scripts intended to be called from Snakemake.
5. **Pin tool versions** in `workflow/envs/*.yaml`. Bumping a pin requires CI green on the miniset.
6. **Pin to a Bioconductor release that has osx-arm64 builds** (currently 3.19 or newer). See "Apple Silicon and platform fallbacks" above.

## Code style

- R: `lintr` defaults; no `library()` calls inside functions; no `setwd()`.
- Snakemake: `snakefmt`; one rule per logical step; explicit `input`, `output`, `log`, `threads`.
- Shell: `set -euo pipefail` at the top of every `shell:` block longer than one command.

## Pull-request flow

1. Fork → feature branch off `develop`.
2. Run `snakemake -n` locally; ensure CI on your branch is green.
3. Fill the PR template (checklist must be complete).
4. Request review from a `stage:` code-owner (see `.github/CODEOWNERS`).
5. Squash merge to `develop`; releases are tagged from `main`.

## Governance

Decisions on curation rules and contract changes between stages go through a lightweight RFC in GitHub Discussions. Minor refactors and bug fixes can be merged with one reviewer; cross-stage contract changes require two reviewers and a green CI on the full pipeline.

## Code of Conduct

By participating you agree to the [Contributor Covenant](https://www.contributor-covenant.org/). See `CODE_OF_CONDUCT.md` (to be added).
