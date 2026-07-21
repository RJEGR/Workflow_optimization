# ConotoxinBenchmark

**Reproducible, modular Snakemake workflow for benchmarking de novo transcriptome assemblers on simulated conotoxin RNA-seq — with three independent sampling strategies that control for data circularity, and a full statistical + reporting pipeline.**

*Read this in another language: **[Español](README.es.md)**.*

> **Executive summary.** This repository ships a six-stage bioinformatics pipeline (ConoServer curation → sampling → ART simulation → assembly → accuracy & leakage-check → statistical analysis + publication artefacts) rewritten as an atomic Snakemake ≥ 9.0 workflow under FAIR and Open Science principles. Every parameter lives in `config/config.yaml` (validated by JSON Schema); every stage is trace-able to the ConoServer snapshot that produced it via a per-file SHA-256 lineage. MIT-licensed, Zenodo-DOI-ready, bio.tools-indexable.

---

## Table of contents

1. [Status](#1-status-2026-07-20)
2. [Scientific goal](#2-scientific-goal)
3. [Requirements](#3-requirements)
4. [Quick start](#4-quick-start)
5. [Repository layout](#5-repository-layout)
6. [Stage-by-stage contracts](#6-stage-by-stage-contracts)
7. [Reproducibility guarantees](#7-reproducibility-guarantees)
8. [Continuous integration](#8-continuous-integration)
9. [Troubleshooting — known gotchas](#9-troubleshooting--known-gotchas)
10. [Legacy artefact preservation](#10-legacy-artefact-preservation)
11. [Contributing](#11-contributing)
12. [Citation & license](#12-citation--license)

---

## 1. Status (2026-07-20)

All six stages are **CLOSED with PASS verdict** on the canonical ConoServer snapshot `20062025`.

| Stage | Component                                     | Status                | Deliverable |
|:-----:|-----------------------------------------------|-----------------------|-------------|
| 1     | ConoServer curation                           | Closed 2026-06-25     | `results/01_curation/{v}/curated_{nuc,prot}.fasta` + metadata + invariants |
| 2     | Sampling (S0 v-fold / S1 LOSO / S3 NRI)       | Closed 2026-06-30     | `results/02_sampling/{v}/{strategy}/sampling_manifest.tsv` — **40 folds** (12+20+8) |
| 3     | ART Illumina simulation (PE200x)              | Closed 2026-06-30     | `results/03_simulation/{v}/simulation_manifest.tsv` — 20 cols, 40 datasets, bit-deterministic reads |
| 4     | De novo assembly + TransRate                  | Closed 2026-07-14     | `results/04_assembly/{v}/assembly_manifest.tsv` — 26 cols, **120 assemblies** (40 folds × 3 assemblers) |
| 5     | Accuracy metrics + leakage-check + CIF        | Closed 2026-07-17     | `results/05_accuracy/{v}/accuracy_manifest.tsv` — 46 cols, 120 rows + strategy_summary + leakage_summary |
| 6     | Statistical analysis + publication artefacts  | Closed 2026-07-20     | `results/06_analysis/{v}/` — 5 TSV tables + 12 figure files + 2 GigaScience-format Markdown snippets |

**Cardinality of the canonical run:** 40 folds × 3 assemblers = 120 assemblies audited end-to-end, three sampling regimes contrasted for circularity effects.

---

## 2. Scientific goal

The pipeline compares three de novo transcriptome assemblers (**Trinity**, **rnaSPAdes**, **RNA-Bloom**) on simulated conotoxin RNA-seq derived from **ConoServer**, and quantifies how each strategy's precision inflates when data circularity (within-superfamily sequence homology) is not controlled. Three sampling regimes are contrasted:

- **S0 — Random v-fold** (leak-positive baseline; Grimm Type-1 + Type-2 circularity).
- **S1 — Leave-One-Superfamily-Out (LOSO)** (Grimm Type-2 control at gene-family level).
- **S3 — NRI-stratified** (continuous Type-2 control via MMseqs2 nearest-reference-identity thresholds).

The headline metric is the **Circularity Inflation Factor (CIF)**: `precision_combined / precision_OOD`, quantifying how much random-CV inflates the precision reported for a given assembler versus the anti-circularity strategies. Published references that anchor the methodology: Grimm et al. (2015), Roberts et al. (2017), Behera et al. (2022), Bernett et al. (2024), Holding et al. (2018).

---

## 3. Requirements

### 3.1 Software

| Tool              | Version         | Notes |
|-------------------|-----------------|-------|
| Snakemake         | **≥ 9.0**       | Enforced via `min_version("9.0")` in the Snakefile |
| Python            | ≥ 3.11          | System python for the Snakemake driver only; every rule uses its own conda env |
| Conda / Mamba     | ≥ 23.11         | `mamba` recommended for faster env solves |
| Docker Desktop    | ≥ 4.30          | Required for Trinity 2.6.6 and TransRate 1.0.3 (both distributed as `linux/amd64` images) |
| Rosetta 2         | (macOS only)    | Required once on Apple Silicon: `softwareupdate --install-rosetta --agree-to-license` |
| git               | any recent      | For cloning + provenance |

All bioinformatics tools (BLAST, R, tidyverse, boot, Biostrings, seqkit, MMseqs2, ART, FastQC, MultiQC, pigz, rnaSPAdes, RNA-Bloom) are declared in `workflow/envs/*.yaml` and materialised lazily by Snakemake with `--use-conda`.

### 3.2 Hardware

| Resource      | Minimum       | Recommended       |
|---------------|---------------|-------------------|
| CPU cores     | 4             | 6–8               |
| RAM           | 8 GB          | **16 GB**         |
| Disk (all six stages) | 40 GB | **200 GB free**   |
| GPU           | not required  | not used          |

Reference platform: **macOS 15 on Apple Silicon (M4), 16 GB unified memory.** The workflow is portable to Linux HPC (tested informally on omicas / LUSTRE); on Linux, Trinity can be resolved via bioconda-native instead of Docker.

### 3.3 Time budget for the full pipeline

| Stage | Wall time on M4 with `--cores 6` |
|:-----:|----------------------------------|
| 1     | ~2 min                           |
| 2     | ~5 min                           |
| 3     | ~15 min                          |
| 4     | ~3 h                             |
| 5     | ~4 h  (BLAST leakage is the bulk) |
| 6     | ~5 min                           |
| **Total end-to-end** | **~7–8 h**            |

Add ~30 min the first time for conda env solves and Docker image pulls.

---

## 4. Quick start

From a fresh clone, on macOS with Docker Desktop running:

```bash
# 0) One-time only on Apple Silicon
softwareupdate --install-rosetta --agree-to-license

# 1) Clone
git clone https://github.com/rjegr/ConotoxinBenchmark
cd ConotoxinBenchmark/_snakemake_redesign

# 2) Install Snakemake into a base env
mamba create -n snakemake -c conda-forge -c bioconda "snakemake>=9.0,<10" pyyaml
mamba activate snakemake

# 3) Pre-warm Docker images (one-time; ~500 MB)
open -a Docker
until docker info >/dev/null 2>&1; do sleep 3; done
docker pull --platform linux/amd64 biocontainers/trinityrnaseq:v2.6.6dfsg-6-deb_cv1
docker pull --platform linux/amd64 arnaudmeng/transrate:1.0.3

# 4) Pre-warm conda envs (one-time; ~15 min)
CONDA_SUBDIR=osx-64 snakemake --use-conda --conda-create-envs-only \
                              -s workflow/Snakefile stage6

# 5) End-to-end run (~7–8 h on M4 with 6 cores; use `caffeinate` to keep macOS awake)
caffeinate -is snakemake --cores 6 --use-conda --keep-going \
           --rerun-triggers mtime -s workflow/Snakefile stage6 \
           2>&1 | tee run_full.log
```

If you only want to render a subset of the pipeline, use one of the stage aliases:

```bash
snakemake --cores 6 --use-conda -s workflow/Snakefile stage3        # up to simulation
snakemake --cores 6 --use-conda -s workflow/Snakefile stage4_smoke  # single-fold sanity check (~30 min)
snakemake --cores 6 --use-conda -s workflow/Snakefile stage5        # add leakage + CIF
snakemake --cores 6 --use-conda -s workflow/Snakefile stage6        # full pipeline including publication artefacts
```

Every stage alias `stageN` depends transitively on all preceding stages; Snakemake will only re-execute what is out of date.

---

## 5. Repository layout

```
_snakemake_redesign/
├── config/
│   ├── config.yaml                        # single source of truth
│   └── schemas/config.schema.yaml         # JSON Schema (draft 2020-12)
├── workflow/
│   ├── Snakefile                          # entry point; wires all six stages
│   ├── rules/
│   │   ├── 01_curation.smk                # Stage 1
│   │   ├── 02_sampling.smk                # Stage 2 (S0 + S1 + S3)
│   │   ├── 03_simulation.smk              # Stage 3 (ART + FastQC + MultiQC)
│   │   ├── 04_assembly.smk                # Stage 4 (Trinity + rnaSPAdes + RNA-Bloom + TransRate)
│   │   ├── 05_accuracy.smk                # Stage 5 (BLAST leakage + CIF + three-way + gate)
│   │   └── 06_analysis.smk                # Stage 6 (stats + figures + manuscript snippets + gate)
│   ├── scripts/                           # 30+ atomic scripts (R / Python / shell)
│   └── envs/                              # one conda env per family (blast, r_loso, r_analysis, ...)
├── resources/conoserver/{version}/        # immutable per-snapshot ConoServer downloads
├── results/                               # reproducible outputs (git-ignored)
│   ├── 01_curation/{version}/
│   ├── 02_sampling/{version}/
│   ├── 03_simulation/{version}/
│   ├── 04_assembly/{version}/
│   ├── 05_accuracy/{version}/
│   └── 06_analysis/{version}/
├── context/                               # legacy scripts kept as reference (never executed)
│   ├── legacy_stage4/
│   ├── legacy_stage5/
│   └── legacy_stage6/
├── archive/                               # dated snapshots of retired scripts + docs
├── docs/                                  # execution guides + provenance notes
├── tests/                                 # unit + integration fixtures for CI
└── .github/                               # Actions workflows + issue/PR templates + CODEOWNERS
```

---

## 6. Stage-by-stage contracts

Each stage emits a canonical manifest that is the **only** interface exposed to the next stage. Every manifest has a companion `.sha256` file so downstream stages can freeze the checksum they consumed.

### Stage 1 — ConoServer curation

**Input:** `resources/conoserver/{version}/conoserver_nucleic.xml(.gz)`

**Outputs under `results/01_curation/{version}/`:**

```
curated_nuc.fasta                       # nucleotides, cleaned headers
curated_prot.fasta                      # matched protein sequences (same order, same IDs)
curated_metadata.tsv                    # sidecar keyed by 'hits'
filter_report.tsv                       # provenance of every discarded record
header_invariants.txt                   # PASS/FAIL gate
```

**Canonical filters (config.yaml → `filters:`):** `min_nucleotide_length=100`, `require_methionine_start=true`, `drop_patent_records=true`, `forbid_ambiguous_bases=true`.

### Stage 2 — Sampling (three anti-circularity regimes)

**Outputs under `results/02_sampling/{version}/{strategy}/`:**

```
sampling_manifest.tsv                   # 13 columns per fold
splits/{fold_id}/{train,test}_{nuc,prot}.fasta
```

**Fold cardinality:**

| Strategy         | Folds | `fold_id` convention             |
|------------------|:-----:|----------------------------------|
| `s0_vfold_random`| 12    | `Fold01` … `Fold12`              |
| `s1_loso`        | 20    | `Fold##_<SF>_superfamily`        |
| `s3_nri`         | 8     | `thr_0.40` … `thr_1.00`          |
| **Total**        | **40**| —                                |

### Stage 3 — ART Illumina simulation

Canonical parameters (Gomez-Reyes et al., in prep.): **HiSeq 2000 profile (HS20), 100 bp paired-end, m=300 s=50, ir=1e-4, dr=9e-5, seed = 20260630 + strategy_offset + fold_index + coverage.**

**Outputs under `results/03_simulation/{version}/`:**

```
simulation_manifest.tsv                 # 20 columns × 40 rows
{strategy}/{fold_id}/cov200/reads/{fold_id}_R{1,2}.fq.gz   # bit-deterministic
qc/simulation_invariants.txt            # two-anchor Q4-b band gate (PASS/FAIL)
qc/multiqc_report.html
qc/fastqc/                              # 80 reports (R1 + R2 × 40 folds)
```

Reads are byte-deterministic across runs (`pigz -n -p 1 -c`; see [Reproducibility](#7-reproducibility-guarantees)).

### Stage 4 — Assembly + TransRate scoring

**Outputs under `results/04_assembly/{version}/`:**

```
assembly_manifest.tsv                   # 26 columns × 120 rows (40 folds × 3 assemblers)
qc/assembly_invariants.txt              # non-empty contigs gate
{strategy}/{fold_id}/cov200/{assembler}/
├── contigs.fasta
├── run.summary.tsv
└── transrate/
    ├── contigs.csv                     # per-contig ref+reads metrics
    ├── assemblies.csv
    ├── run.summary.tsv
    └── *.blast                         # ready for Stage 5 leakage-check
```

Trinity 2.6.6 and TransRate 1.0.3 run inside Docker (`biocontainers/trinityrnaseq` and `arnaudmeng/transrate`) on Apple Silicon; the wrapper handles path translation host↔container.

### Stage 5 — Accuracy metrics + leakage-check + CIF

Two BLAST evidences per assembly, **complementary, never interchangeable**:

- **(a)** TransRate CRBB (contigs vs `test_nuc.fasta`) → reused via `contigs.csv:reference_coverage` for TP / FP at Behera 2022 §3.2 F1@90 %.
- **(b)** Leakage BLAST (contigs vs `train_ref`) → run in this stage for `FP_paralog` in the three-way decomposition.

**Outputs under `results/05_accuracy/{version}/`:**

```
accuracy_manifest.tsv                   # 46 columns × 120 rows
strategy_summary.tsv                    # 16 rows: base 9 + 3 assembler-marginal + 3 strategy-marginal + 1 grand-pool
leakage_summary.tsv                     # legacy schema (drop-in to three_way_classify)
qc/accuracy_invariants.txt              # 12 required + 2 advisory checks
qc/accuracy_verdict.ok                  # sentinel emitted on PASS
inputs/assembly_manifest.tsv.sha256     # immutable snapshot of Stage 4 handoff
```

New columns added on top of Stage 4's 26: leakage counts (`n_train_hits_total`, `n_train_hits_high`), the S1 sensitivity denominator (`input_n_seq_denominator`), Behera counts (`TP`, `FP`, `FP_partial`, `FP_nohit`, `TP_refs`, `FN`), classical metrics (`precision`, `sensitivity`, `F1`), the three-way decomposition (`FP_paralog`, `FP_spurious`, `precision_ood`, `precision_combined`, `CIF_assembly`), and two Grimm flags (`grimm_type_1_flag`, `grimm_type_2_flag`).

### Stage 6 — Statistical analysis + publication artefacts

**Outputs under `results/06_analysis/{version}/`:**

```
tables/                                 # five publication TSVs
├── table1_cif_per_assembler.tsv        # bootstrap 95% CI on mean_F1 and mean_CIF (R=10000, seed pinned)
├── table_wilcoxon_pairwise.tsv         # 9 rows: 3 strategy pairs × 3 assemblers, Holm-corrected
├── table_kruskal_wallis.tsv            # global assembler effect + Dunn post-hoc if p < 0.05
├── table_marginals_by_strategy_assembler.tsv
└── table_subgroup_by_superfamily.tsv   # S1-only, ≥5 folds per SF

figures/                                # six figures × two formats = twelve files
├── Fig02_precision_vs_sensitivity.{png,pdf}    (S1-only)
├── FigF1_by_superfamily.{png,pdf}              (S1-only)
├── FigCIF_per_assembler.{png,pdf}              (headline)
├── Fig_three_way_stack.{png,pdf}
├── Fig_leakage_distribution.{png,pdf}
└── Fig06_grimm_flag_heatmap.{png,pdf}          (new: 3×3, two panels, viridis + k/N annotation)

manuscript_snippets/                    # copy-paste-ready GigaScience-format Markdown
├── data_availability.md                # includes SHA-256 lineage + config MD5
└── availability_and_requirements.md    # env pins auto-extracted from workflow/envs/*.yaml

qc/analysis_invariants.txt              # 10 required + 2 advisory
qc/analysis_verdict.ok                  # sentinel emitted on PASS
```

Dunn's test is implemented **inline** (25 lines; Dunn 1964 + Dinno 2015 tie correction) rather than pulled from a missing conda package — see `workflow/scripts/stats_wilcoxon_kruskal.R::dunn_test_inline()`.

**Out of scope for Stage 6:** the 22 real published transcriptomes referenced in the manuscript's Fig 5 and Table 2 are deferred to a future Stage 7 (Real-World Validation) that will consume `resources/real_transcriptomes/real_assembly_stats.tsv` when it becomes available.

---

## 7. Reproducibility guarantees

The workflow is designed to produce **byte-identical outputs** given the same ConoServer snapshot, the same `config.yaml`, and the same conda-lock environments.

| Layer                    | Mechanism |
|--------------------------|-----------|
| Input snapshot           | `resources/conoserver/{version}/conoserver_nucleic.xml.gz` is checksummed in `config.yaml:conoserver.expected_sha256` |
| Config integrity         | `config.yaml` MD5 is embedded verbatim in `manuscript_snippets/data_availability.md` |
| Stage handoff integrity  | Every manifest emits a companion `.sha256`; Stage N+1 always captures the checksum it consumed under `inputs/…sha256` |
| RNG determinism          | ART seed formula `base + strategy_offset + fold_index + coverage`; bootstrap seed `20260717` pinned; `pigz -n -p 1 -c` strips mtime for gzip determinism |
| Software pinning         | Every conda env pins its critical packages; Docker images are pinned to specific tags (`biocontainers/trinityrnaseq:v2.6.6dfsg-6-deb_cv1`, `arnaudmeng/transrate:1.0.3`); Snakemake pinned to `>=9.0,<10` |
| Gate contract            | Every stage has a mandatory invariants gate that emits `verdict: PASS` in its report header; a downstream verdict-gate rule halts the DAG on `FAIL` while preserving the report on disk (see gotcha 5 below) |

To verify reproducibility on a fresh clone, compare the final `config.yaml` MD5 and the four handoff SHA-256s emitted in `results/06_analysis/{v}/manuscript_snippets/data_availability.md` against the published DOI archive.

---

## 8. Continuous integration

Two GitHub Actions workflows guard the pipeline on every pull request:

- **`.github/workflows/06_analysis.yml`** — Stage 6 lint + dry-run. Installs Snakemake into an Ubuntu runner, `py_compile` on every Stage 6 Python script, `snakemake --lint` on the whole workflow, fabricates empty placeholders for Stages 1–5 outputs, then runs `snakemake -n stage6`. Asserts that ≥ 8 `stage6_*` jobs are scheduled. Fast (~2 min), catches every structural regression.
- Additional per-stage lint workflows live under `.github/workflows/` and are triggered by path filters.

CI cannot run the full ~7-hour pipeline. Full end-to-end validation happens on the maintainer's M4 before every release; the resulting SHA-256 lineage is published in the release notes and mirrored to Zenodo.

---

## 9. Troubleshooting — known gotchas

Every gotcha below cost at least one debug cycle during development and is now documented in the code. If you hit one, the fix is already in the repository — this table exists so you know *which* symptom maps to *which* fix.

| # | Symptom | Root cause | Fix location |
|:-:|---------|------------|--------------|
| 1 | `SyntaxError: from __future__ imports must occur at the beginning of the file` | Snakemake `script:` injects its `snakemake` object above the module body | Do NOT use `from __future__ import annotations` in scripts loaded via `script:`. Python ≥ 3.11 supports PEP 585 generics natively |
| 2 | `zcat: can't stat foo.gz.Z` on macOS | BSD `/usr/bin/zcat` only reads `.Z`, not `.gz` | Use `pigz -dc` or `gunzip -c` in shell rules; `gzip.open` in Python. Never `zcat` |
| 3 | `cannot open the connection` when R script does `source(file.path(SCRIPT_DIR, "helper.R"))` | Snakemake copies the R script to `.snakemake/scripts/tmp*.R`; naive `sys.frame(1)$ofile` resolves to the temp dir | Use `snakemake@scriptdir` inside the `if (exists("snakemake"))` branch |
| 4 | `Rule parameter depends on checkpoint but checkpoint output is not defined as input file for the rule` | Snakemake 9 requires the checkpoint output as an explicit `input:` when `params:` reads from it | Add the checkpoint output to `input:` even if the script never opens it |
| 5 | Invariants gate reports FAIL and Snakemake deletes the report | Non-zero exit code triggers `Removing output files of failed job … since they might be corrupted` | Split the gate into two rules. First always exits 0 (verdict in the report header); the second `grep`s the header and exits 1 on FAIL — no output to auto-delete |
| 6 | Leakage BLAST reports more hits than there are contigs | `blastn -max_target_seqs 1` limits alignments *per subject*, not *per query*; multi-HSP alignments emit multiple lines | Dedupe by `qseqid` in the parser (first row wins — BLAST orders by bitscore) |
| 7 | `failed to load cairo DLL` when writing PDFs on Apple Silicon | Cairo requires XQuartz, which macOS does not ship by default | Do NOT force `device = grDevices::cairo_pdf` in `ggsave`; the default PostScript-based PDF device produces publication-quality output |
| 8 | `PackagesNotFoundError: r-<pkg>` for a package that exists on CRAN | Bioconda / conda-forge naming is not always `r-<dot_to_hyphen>`; some CRAN packages have no conda build at all for `osx-arm64` | Check both dot and hyphen variants on `anaconda.org/conda-forge/`; if absent, either pull a heavier alternative or vendor the algorithm inline |
| 9 | Env-solve time explodes just to get one function of an R stats package | Adding a heavy dep (`r-pmcmrplus`, `r-rstatix`) for a well-documented ~30-line algorithm | Vendor the algorithm in-script with a citation to the primary literature (example: `dunn_test_inline()` in `stats_wilcoxon_kruskal.R`) |

For deeper explanations and code references, see the persistent knowledge base under `context/` and the memory index in the project's maintainer notes.

---

## 10. Legacy artefact preservation

Every retired script from the pre-Snakemake pipeline is preserved verbatim under `context/legacy_stage{4,5,6}/` (read-only reference; never executed by the workflow). The corresponding archival index lives under `archive/<YYYY-MM-DD>/` and records the exact date and rationale of each retirement. This satisfies the project rule: **never delete an original without a dated backup**.

Notable archived items:

- `archive/2026-06-26/` — legacy Stage 2 (`LOSO_conoServerDB.R`, `Run_LOSO_pipeline.sh`, `LOSO_aggregate.R` v1)
- `archive/2026-06-30/` — legacy Stage 3 (`Simulate_rnaseq_loso.sh`, `Effort_v0.R`)
- `context/legacy_stage4/` — legacy Stage 4 (`Assemblers.sh`, `Assemblers_v2.sh`, `run_assembly_batches.sh`)
- `context/legacy_stage5/` — legacy Stage 5 (`Train_LOSO_pipeline.sh`, `Accuracy_v2.{sh,slurm}`, `LOSO_metrics_core.R`, `LOSO_io.R`, `LOSO_aggregate_v2.R`, `LOSO_viz.R`)
- `context/legacy_stage6/` — legacy Stage 6 (`LOSO_viz.R`, `Effort.R`, `Manuscript-Conotoxin-Benchmark.docx`, `ConotoxinBenchmark_LOSO_context.md`)
- `archive/2026-07-20/README_pre_stage6_backup.md` — the pre-rewrite version of this README

---

## 11. Contributing

See [`CONTRIBUTING.md`](CONTRIBUTING.md). Good first issues are tagged `good-first-issue` on the GitHub tracker.

Development conventions (short version):

- One config key = one rule parameter. Never hard-code a value inside a rule or a script — read it from `config["stageN"]["…"]`.
- One conda env per family of tools (`envs/blast.yaml`, `envs/r_loso.yaml`, `envs/r_analysis.yaml`, …). Do not overload envs.
- Every rule declares `threads:`, `resources: mem_mb, runtime:`, and a `log:` under `logs/`.
- Every new stage has a mandatory invariants gate split into `check_*` (always exits 0) + `verdict_gate` (halts on FAIL).
- Any legacy script that is refactored gets its original preserved under `context/legacy_stage{N}/` first.

---

## 12. Citation & license

- **Cite as:** see [`CITATION.cff`](CITATION.cff). Each tagged release gets its own Zenodo DOI (announced in GitHub Releases).
- **License:** [MIT](LICENSE).
- **Corresponding author:** Ricardo Gomez-Reyes ([rgomez41@uabc.edu.mx](mailto:rgomez41@uabc.edu.mx)) — Universidad Autónoma de Baja California (UABC).
- **Methodological collaborator:** Fernando Díaz (CICESE, [ferdiaz@cicese.edu.mx](mailto:ferdiaz@cicese.edu.mx)).
