# ConotoxinBenchmark

Reproducible, modular Snakemake workflow for the **systematic benchmark of de novo transcriptomic assemblers** on simulated conotoxin RNA-seq, with three independent sampling strategies to control for data circularity.

> **Resumen ejecutivo.** Este repositorio rediseña en Snakemake ≥ 9.0 un pipeline bioinformático de 6 etapas (curación ConoServer → muestreo → simulación ART → ensamblaje → métricas de precisión / leakage → análisis R) bajo principios FAIR y Open Science. Toda la parametrización vive en `config/config.yaml` (validada por JSON Schema); cada etapa es atómica, testeable en CI y trazable a su versión de datos. Licencia MIT, DOI vía Zenodo, indexación bio.tools.

## Snakemake version

El diseño inicial apuntaba a Snakemake **v3.10.1** (según el brief original). El 2026-06-26 se detectó que el host de desarrollo corre **Snakemake v9.23.1** con Python 3.14, y el project lead optó por migrar. Racional: v3.10.1 no tiene soporte desde 2018 y no se puede instalar limpiamente sobre Python moderno; v9 aporta validación de config vía JSON Schema, ejecutores modernos y una CI mantenible. El pipeline requiere `snakemake >= 9.0` (enforced vía `min_version("9.0")` en el Snakefile).

---

## Estado del rediseño (2026-07-14)

| Etapa | Componente | Estado | Contrato canónico |
|---|---|---|---|
| 1 | Limpieza / Curación ConoServer          | ✅ Cerrada (Agente 1) | `results/01_curation/{version}/curated_{nuc,prot}.fasta` |
| 2 | Sampling (S0 v-fold / S1 LOSO / S3 NRI) | ✅ Cerrada (Agente 2) | `results/02_sampling/{version}/{strategy}/sampling_manifest.tsv` — 13 cols, 40 folds |
| 3 | Simulación ART (PE200×)                 | ✅ Cerrada (Agente 3) | `results/03_simulation/{version}/simulation_manifest.tsv` — 20 cols, 40 datasets |
| 4 | Ensamblaje + TransRate                  | ✅ Cerrada (Agente 4) | `results/04_assembly/{version}/assembly_manifest.tsv` — 25 cols, **120 assemblies** (40 × 3 assemblers) |
| 5 | Precisión / Leakage-check               | ⏳ Pendiente (Agente 5) | `results/05_accuracy/…` (BLAST vs `train_ref` reusando `*.blast` de TransRate) |
| 6 | Análisis estadístico R                  | ⏳ Pendiente (Agente 6) | tablas + figuras publicables |

**Total de assemblies auditados en Etapa 4:** 120 (`{trinity, rnaspades, rnabloom} × {s0=12 + s1=20 + s3=8}` folds), todos con TransRate mode `both`, invariants gate `PASS`.

## Plataforma objetivo

El pipeline canónico corre en **macOS 15 sobre Apple Silicon (M4)**, 16 GB RAM, sin dependencias HPC:

- Assemblers vía **conda** local (RNA-Bloom nativo arm64; SPAdes/Trinity vía Rosetta 2).
- Trinity 2.6.6 y TransRate 1.0.3 se orquestan vía **Docker Desktop** (imágenes `biocontainers/trinityrnaseq` y `arnaudmeng/transrate`) — la ruta Bioconda de Trinity falla en Apple Silicon por un post-link segfault de `bioconductor-go.db`.
- Rosetta 2 requerido una única vez: `softwareupdate --install-rosetta --agree-to-license`.
- Reproducible byte-a-byte: `pigz -n -p 1` para gzip determinista, ART con semilla `base + strategy_offset + fold_index + coverage`.

Para HPC Linux (omicas) el pipeline es idéntico salvo que Trinity puede resolver vía Bioconda nativa (`conda install bioconda::trinity`) sin Docker. Ver `docs/stage4_tools.md` para los detalles.

## Arquitectura

```
_snakemake_redesign/
├── config/
│   ├── config.yaml                    # única fuente de verdad de parámetros
│   └── schemas/config.schema.yaml     # JSON Schema (draft 2020-12) que valida config
├── workflow/
│   ├── Snakefile                      # punto de entrada; wire de 4 etapas activas
│   ├── rules/
│   │   ├── 01_curation.smk            # Etapa 1
│   │   ├── 02_sampling.smk            # Etapa 2 (S0 + S1 + S3)
│   │   ├── 03_simulation.smk          # Etapa 3 (ART + FastQC + MultiQC)
│   │   └── 04_assembly.smk            # Etapa 4 (Trinity/rnaSPAdes/RNA-Bloom + TransRate)
│   ├── scripts/                       # 21 scripts atómicos (R / Python / shell)
│   └── envs/                          # 7 envs conda por etapa
├── resources/conoserver/{version}/    # snapshots inmutables por versión
├── results/                           # outputs reproducibles (gitignored)
│   ├── 01_curation/{version}/
│   ├── 02_sampling/{version}/
│   ├── 03_simulation/{version}/
│   └── 04_assembly/{version}/
├── archive/                           # scripts legacy preservados por fecha
│   ├── 2026-06-26/                    # legacy Etapa 2 (LOSO_*.R, Run_LOSO_pipeline.sh)
│   ├── 2026-06-30/                    # legacy Etapa 3 (Simulate_rnaseq*.sh, Effort_v0.R)
│   └── context/legacy_stage4/         # legacy Etapa 4 (Assemblers.sh, Run_*.sh, Accuracy_v2.*)
├── docs/                              # guías de ejecución + provenance por etapa
├── tests/                             # miniset + tests de integración para CI
└── .github/                           # Actions, plantillas Issue/PR, CODEOWNERS
```

## Ejecución rápida — todo el pipeline hasta Etapa 4

Desde el directorio del repositorio (donde vive `workflow/`, `config/`):

```bash
# 0) Requerido una única vez: Rosetta 2 (para Trinity + TransRate via Docker en Apple Silicon)
softwareupdate --install-rosetta --agree-to-license  # solo la primera vez

# 1) Arranca Docker Desktop (Trinity + TransRate corren en containers)
open -a Docker
until docker info >/dev/null 2>&1; do echo "Waiting for Docker..."; sleep 3; done

# 2) Pre-warm imágenes Docker (~500 MB, una única vez)
docker pull --platform linux/amd64 biocontainers/trinityrnaseq:v2.6.6dfsg-6-deb_cv1
docker pull --platform linux/amd64 arnaudmeng/transrate:1.0.3

# 3) Pre-warm envs conda (~15 min primera vez, cached después)
CONDA_SUBDIR=osx-64 snakemake --use-conda --conda-create-envs-only \
                              -s workflow/Snakefile stage4

# 4) Dry-run — planifica y verifica sin escribir nada
snakemake -n --cores 1 -s workflow/Snakefile stage4

# 5) Ejecución real hasta Etapa 4 (~3 h en M4 con --cores 6)
caffeinate -is snakemake --cores 6 --use-conda --keep-going \
           --rerun-triggers mtime -s workflow/Snakefile stage4 \
           2>&1 | tee run_stage4.log
```

`caffeinate -is` mantiene el Mac despierto durante la corrida overnight.

### Aliases por etapa

`stage1`, `stage2`, `stage3`, `stage4`, `stage3_smoke`, `stage4_smoke` son pseudo-rules. Corre solo hasta la etapa que quieras:

```bash
snakemake --cores 4 --use-conda -s workflow/Snakefile stage3        # hasta Etapa 3
snakemake --cores 6 --use-conda -s workflow/Snakefile stage4_smoke  # solo S0-Fold01 (~30 min)
```

## Outputs canónicos por etapa

### Etapa 1 — `results/01_curation/{version}/`

```
curated_nuc.fasta              # nucleótido, headers limpios, sin "|"
curated_prot.fasta             # proteína, mismo orden e IDs
curated_metadata.tsv           # sidecar por 'hits'
filter_report.tsv              # trazabilidad del descarte
header_invariants.txt          # invariantes verificadas
```

### Etapa 2 — `results/02_sampling/{version}/{strategy}/`

```
sampling_manifest.tsv          # 13 cols: strategy, fold_id, fold_index, seed,
                               # n_train, n_test, train_{nuc,prot}, test_{nuc,prot},
                               # is_baseline, notes
splits/{fold_id}/{train,test}_{nuc,prot}.fasta
```

40 folds totales: 12 (S0) + 20 (S1) + 8 (S3 NRI thresholds).

### Etapa 3 — `results/03_simulation/{version}/`

```
simulation_manifest.tsv        # 20 cols: heredadas Etapa 2 + coverage, art_seed,
                               # art_profile, read_length, fragment_{mean,sd},
                               # n_test_seqs_eligible, n_reads_{upper,lower},
                               # reads_r1, reads_r2, train_ref
sim_index.tsv                  # checkpoint output
{strategy}/{fold_id}/cov200/reads/{fold_id}_R{1,2}.fq.gz   # bit-deterministas
qc/simulation_invariants.txt   # PASS/FAIL gate
qc/multiqc_report.html
qc/fastqc/                     # 80 reportes (R1+R2 × 40)
```

Parámetros ART canónicos (Gomez-Reyes et al. en preparación): HS20 profile, `-l 100 -m 300 -s 50 -ir 0.0001 -ir2 0.0001 -dr 9e-05 -dr2 9e-05`, semilla `20260630 + strategy_offset + fold_index + coverage`.

### Etapa 4 — `results/04_assembly/{version}/`

```
assembly_manifest.tsv          # 25 cols: heredadas Etapa 3 + assembler,
                               # assembler_version, n_contigs, n_bases,
                               # contigs_fasta, transrate_score,
                               # p_good_contigs, ref_coverage_pct, n_ref_hits,
                               # n50, n90, mean_len, smallest, largest,
                               # transrate_dir
assembly_index.tsv             # checkpoint output
qc/assembly_invariants.txt     # PASS/FAIL gate
{strategy}/{fold_id}/cov200/{assembler}/
├── contigs.fasta
├── run.summary.tsv
└── transrate/
    ├── contigs.csv            # per-contig ref+reads metrics
    ├── assemblies.csv         # 1-line summary
    ├── run.summary.tsv
    └── *.blast                # ready para leakage-check Etapa 5
```

120 assemblies auditados (40 folds × 3 assemblers).

## Preservación de artefactos legacy

Todos los scripts históricos del pipeline pre-migración se preservan en `archive/<YYYY-MM-DD>/` con un `README.md` que documenta cada retirada. Ninguno se ejecuta desde el workflow nuevo; existen para diffs y trazabilidad. Ver `archive/2026-06-26/`, `archive/2026-06-30/` y `context/legacy_stage4/`.

## Cumplimiento FAIR

- **F**indable: DOI Zenodo por release + `CITATION.cff` + indexación bio.tools.
- **A**ccessible: descarga ConoServer versionada bajo `resources/conoserver/{version}/`, SHA256 fijo en `config.yaml`.
- **I**nteroperable: FASTA estándar, TSV tidy, metadatos clave-valor en sidecar. Reads `.fq.gz` con `pigz -n -p 1` (bit-determinista para Zenodo).
- **R**eusable: licencia MIT, envs conda pinneados, imágenes Docker pinneadas por tag específico, invariantes explícitos entre etapas.

## Contribuir

Lee [`CONTRIBUTING.md`](CONTRIBUTING.md). Buenos primeros Issues están etiquetados `good-first-issue`.

## Guías de ejecución detalladas

- [`docs/guia_ejecucion_etapas_1_2.md`](docs/guia_ejecucion_etapas_1_2.md) — Curación + sampling
- [`docs/guia_ejecucion_etapas_3_4.md`](docs/guia_ejecucion_etapas_3_4.md) — Simulación + ensamblaje + TransRate
- [`docs/stage3_tools.md`](docs/stage3_tools.md) *(embebido en la guía)* — Parámetros ART canónicos
- [`docs/stage4_tools.md`](docs/stage4_tools.md) — Trinity/rnaSPAdes/RNA-Bloom/TransRate + Docker deployment
- [`docs/stage4_troubleshooting.md`](docs/stage4_troubleshooting.md) — 10 fixes aplicados durante la puesta en producción

## Cita

Ver [`CITATION.cff`](CITATION.cff). El DOI de cada versión publicada se anuncia en GitHub Releases.

## Licencia

[MIT](LICENSE).
