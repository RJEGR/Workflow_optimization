# ConotoxinBenchmark

**Flujo de trabajo Snakemake reproducible y modular para el benchmark de ensambladores de novo sobre RNA-seq simulado de conotoxinas — con tres estrategias de muestreo independientes que controlan la circularidad de los datos, más un pipeline completo de análisis estadístico y reporting.**

*Read this in another language: **[English](README.md)**.*

> **Resumen ejecutivo.** Este repositorio implementa un pipeline bioinformático de seis etapas (curación ConoServer → muestreo → simulación ART → ensamblaje → precisión y leakage-check → análisis estadístico + artefactos de publicación) reescrito como flujo Snakemake ≥ 9.0 bajo principios FAIR y Ciencia Abierta. Toda la parametrización vive en `config/config.yaml` (validada por JSON Schema); cada etapa es trazable al snapshot ConoServer que la produjo mediante lineage SHA-256 por archivo. Licencia MIT, DOI vía Zenodo, indexación bio.tools.

---

## Tabla de contenido

1. [Estado](#1-estado-2026-07-20)
2. [Objetivo científico](#2-objetivo-científico)
3. [Requisitos](#3-requisitos)
4. [Ejecución rápida](#4-ejecución-rápida)
5. [Estructura del repositorio](#5-estructura-del-repositorio)
6. [Contratos por etapa](#6-contratos-por-etapa)
7. [Garantías de reproducibilidad](#7-garantías-de-reproducibilidad)
8. [Integración continua](#8-integración-continua)
9. [Solución de problemas — gotchas conocidos](#9-solución-de-problemas--gotchas-conocidos)
10. [Preservación de artefactos legacy](#10-preservación-de-artefactos-legacy)
11. [Cómo contribuir](#11-cómo-contribuir)
12. [Cita y licencia](#12-cita-y-licencia)

---

## 1. Estado (2026-07-20)

Las seis etapas están **CERRADAS con veredicto PASS** sobre el snapshot canónico de ConoServer `20062025`.

| Etapa | Componente                                        | Estado                | Deliverable |
|:-----:|---------------------------------------------------|-----------------------|-------------|
| 1     | Curación ConoServer                               | Cerrada 2026-06-25    | `results/01_curation/{v}/curated_{nuc,prot}.fasta` + metadatos + invariantes |
| 2     | Sampling (S0 v-fold / S1 LOSO / S3 NRI)           | Cerrada 2026-06-30    | `results/02_sampling/{v}/{strategy}/sampling_manifest.tsv` — **40 folds** (12+20+8) |
| 3     | Simulación Illumina con ART (PE200x)              | Cerrada 2026-06-30    | `results/03_simulation/{v}/simulation_manifest.tsv` — 20 cols, 40 datasets, reads bit-deterministas |
| 4     | Ensamblaje de novo + TransRate                    | Cerrada 2026-07-14    | `results/04_assembly/{v}/assembly_manifest.tsv` — 26 cols, **120 ensamblados** (40 folds × 3 assemblers) |
| 5     | Métricas de precisión + leakage-check + CIF       | Cerrada 2026-07-17    | `results/05_accuracy/{v}/accuracy_manifest.tsv` — 46 cols, 120 filas + strategy_summary + leakage_summary |
| 6     | Análisis estadístico + artefactos de publicación  | Cerrada 2026-07-20    | `results/06_analysis/{v}/` — 5 tablas TSV + 12 archivos de figuras + 2 snippets Markdown formato GigaScience |

**Cardinalidad del run canónico:** 40 folds × 3 assemblers = 120 ensamblados auditados de extremo a extremo, tres regímenes de muestreo contrastados por efectos de circularidad.

---

## 2. Objetivo científico

El pipeline compara tres ensambladores de novo (**Trinity**, **rnaSPAdes**, **RNA-Bloom**) sobre RNA-seq simulado de conotoxinas derivado de **ConoServer**, y cuantifica cuánto se infla la precisión de cada estrategia cuando la circularidad de los datos (homología intra-superfamilia) NO se controla. Se contrastan tres regímenes de muestreo:

- **S0 — v-fold aleatorio** (baseline con leak positivo; circularidad Grimm Type-1 + Type-2).
- **S1 — Leave-One-Superfamily-Out (LOSO)** (control Type-2 a nivel de familia génica).
- **S3 — Estratificado por NRI** (control Type-2 continuo mediante thresholds de identidad más cercana MMseqs2).

La métrica *headline* es el **Circularity Inflation Factor (CIF)**: `precision_combined / precision_OOD`, que cuantifica cuánto infla el CV aleatorio la precisión reportada para un ensamblador dado versus las estrategias anti-circularidad. Referencias publicadas que anclan la metodología: Grimm et al. (2015), Roberts et al. (2017), Behera et al. (2022), Bernett et al. (2024), Holding et al. (2018).

---

## 3. Requisitos

### 3.1 Software

| Herramienta       | Versión         | Notas |
|-------------------|-----------------|-------|
| Snakemake         | **≥ 9.0**       | Forzado vía `min_version("9.0")` en el Snakefile |
| Python            | ≥ 3.11          | Solo para el driver de Snakemake; cada regla usa su propio env conda |
| Conda / Mamba     | ≥ 23.11         | `mamba` recomendado por resolución más rápida de envs |
| Docker Desktop    | ≥ 4.30          | Requerido para Trinity 2.6.6 y TransRate 1.0.3 (ambos distribuidos como imágenes `linux/amd64`) |
| Rosetta 2         | (solo macOS)    | Requerido una vez en Apple Silicon: `softwareupdate --install-rosetta --agree-to-license` |
| git               | reciente        | Para clonar + provenance |

Todas las herramientas bioinformáticas (BLAST, R, tidyverse, boot, Biostrings, seqkit, MMseqs2, ART, FastQC, MultiQC, pigz, rnaSPAdes, RNA-Bloom) están declaradas en `workflow/envs/*.yaml` y son materializadas de forma perezosa por Snakemake con `--use-conda`.

### 3.2 Hardware

| Recurso        | Mínimo        | Recomendado       |
|----------------|---------------|-------------------|
| Núcleos CPU    | 4             | 6–8               |
| RAM            | 8 GB          | **16 GB**         |
| Disco (las 6 etapas) | 40 GB   | **200 GB libres** |
| GPU            | no requerida  | no se usa         |

Plataforma de referencia: **macOS 15 sobre Apple Silicon (M4), 16 GB de memoria unificada.** El workflow es portable a Linux HPC (probado informalmente en omicas / LUSTRE); en Linux, Trinity puede resolverse vía bioconda nativa en lugar de Docker.

### 3.3 Presupuesto de tiempo del pipeline completo

| Etapa | Wall time en M4 con `--cores 6`             |
|:-----:|---------------------------------------------|
| 1     | ~2 min                                      |
| 2     | ~5 min                                      |
| 3     | ~15 min                                     |
| 4     | ~3 h                                        |
| 5     | ~4 h  (el leakage-check BLAST es el grueso) |
| 6     | ~5 min                                      |
| **Total end-to-end** | **~7–8 h**                       |

Sumar ~30 min la primera vez por los solve de conda y las descargas de imágenes Docker.

---

## 4. Ejecución rápida

Desde un clone limpio, en macOS con Docker Desktop corriendo:

```bash
# 0) Una única vez en Apple Silicon
softwareupdate --install-rosetta --agree-to-license

# 1) Clonar
git clone https://github.com/rjegr/ConotoxinBenchmark
cd ConotoxinBenchmark/_snakemake_redesign

# 2) Instalar Snakemake en un env base
mamba create -n snakemake -c conda-forge -c bioconda "snakemake>=9.0,<10" pyyaml
mamba activate snakemake

# 3) Pre-warm de imágenes Docker (única vez; ~500 MB)
open -a Docker
until docker info >/dev/null 2>&1; do sleep 3; done
docker pull --platform linux/amd64 biocontainers/trinityrnaseq:v2.6.6dfsg-6-deb_cv1
docker pull --platform linux/amd64 arnaudmeng/transrate:1.0.3

# 4) Pre-warm de envs conda (única vez; ~15 min)
CONDA_SUBDIR=osx-64 snakemake --use-conda --conda-create-envs-only \
                              -s workflow/Snakefile stage6

# 5) Ejecución end-to-end (~7–8 h en M4 con 6 cores; `caffeinate` mantiene macOS despierto)
caffeinate -is snakemake --cores 6 --use-conda --keep-going \
           --rerun-triggers mtime -s workflow/Snakefile stage6 \
           2>&1 | tee run_full.log
```

Si solo quieres correr un subconjunto del pipeline, usa alguno de los alias por etapa:

```bash
snakemake --cores 6 --use-conda -s workflow/Snakefile stage3        # hasta simulación
snakemake --cores 6 --use-conda -s workflow/Snakefile stage4_smoke  # sanity check con un fold (~30 min)
snakemake --cores 6 --use-conda -s workflow/Snakefile stage5        # añade leakage + CIF
snakemake --cores 6 --use-conda -s workflow/Snakefile stage6        # pipeline completo incluyendo artefactos publicación
```

Cada alias `stageN` depende transitivamente de todas las etapas anteriores; Snakemake solo re-ejecuta lo que está desactualizado.

---

## 5. Estructura del repositorio

```
_snakemake_redesign/
├── config/
│   ├── config.yaml                        # única fuente de verdad de parámetros
│   └── schemas/config.schema.yaml         # JSON Schema (draft 2020-12)
├── workflow/
│   ├── Snakefile                          # punto de entrada; conecta las seis etapas
│   ├── rules/
│   │   ├── 01_curation.smk                # Etapa 1
│   │   ├── 02_sampling.smk                # Etapa 2 (S0 + S1 + S3)
│   │   ├── 03_simulation.smk              # Etapa 3 (ART + FastQC + MultiQC)
│   │   ├── 04_assembly.smk                # Etapa 4 (Trinity + rnaSPAdes + RNA-Bloom + TransRate)
│   │   ├── 05_accuracy.smk                # Etapa 5 (BLAST leakage + CIF + three-way + gate)
│   │   └── 06_analysis.smk                # Etapa 6 (stats + figuras + snippets manuscrito + gate)
│   ├── scripts/                           # 30+ scripts atómicos (R / Python / shell)
│   └── envs/                              # un env conda por familia de herramientas
├── resources/conoserver/{version}/        # descargas ConoServer inmutables por snapshot
├── results/                               # outputs reproducibles (git-ignored)
│   ├── 01_curation/{version}/
│   ├── 02_sampling/{version}/
│   ├── 03_simulation/{version}/
│   ├── 04_assembly/{version}/
│   ├── 05_accuracy/{version}/
│   └── 06_analysis/{version}/
├── context/                               # scripts legacy preservados como referencia (nunca se ejecutan)
│   ├── legacy_stage4/
│   ├── legacy_stage5/
│   └── legacy_stage6/
├── archive/                               # snapshots fechados de scripts + docs retiradas
├── docs/                                  # guías de ejecución + notas de provenance
├── tests/                                 # fixtures unitarias + de integración para CI
└── .github/                               # Actions + plantillas Issue/PR + CODEOWNERS
```

---

## 6. Contratos por etapa

Cada etapa emite un manifest canónico que es la **única** interfaz expuesta hacia la siguiente. Todo manifest tiene un `.sha256` compañero para que la etapa siguiente pueda congelar el checksum que consumió.

### Etapa 1 — Curación ConoServer

**Input:** `resources/conoserver/{version}/conoserver_nucleic.xml(.gz)`

**Outputs bajo `results/01_curation/{version}/`:**

```
curated_nuc.fasta                       # nucleótidos, headers limpios
curated_prot.fasta                      # secuencias proteicas emparejadas (mismo orden, mismos IDs)
curated_metadata.tsv                    # sidecar keyed por 'hits'
filter_report.tsv                       # provenance de cada registro descartado
header_invariants.txt                   # gate PASS/FAIL
```

**Filtros canónicos (config.yaml → `filters:`):** `min_nucleotide_length=100`, `require_methionine_start=true`, `drop_patent_records=true`, `forbid_ambiguous_bases=true`.

### Etapa 2 — Sampling (tres regímenes anti-circularidad)

**Outputs bajo `results/02_sampling/{version}/{strategy}/`:**

```
sampling_manifest.tsv                   # 13 columnas por fold
splits/{fold_id}/{train,test}_{nuc,prot}.fasta
```

**Cardinalidad de folds:**

| Strategy         | Folds | Convención `fold_id`             |
|------------------|:-----:|----------------------------------|
| `s0_vfold_random`| 12    | `Fold01` … `Fold12`              |
| `s1_loso`        | 20    | `Fold##_<SF>_superfamily`        |
| `s3_nri`         | 8     | `thr_0.40` … `thr_1.00`          |
| **Total**        | **40**| —                                |

### Etapa 3 — Simulación Illumina con ART

Parámetros canónicos (Gomez-Reyes et al., en preparación): **perfil HiSeq 2000 (HS20), 100 bp paired-end, m=300 s=50, ir=1e-4, dr=9e-5, seed = 20260630 + strategy_offset + fold_index + coverage.**

**Outputs bajo `results/03_simulation/{version}/`:**

```
simulation_manifest.tsv                 # 20 columnas × 40 filas
{strategy}/{fold_id}/cov200/reads/{fold_id}_R{1,2}.fq.gz   # bit-deterministas
qc/simulation_invariants.txt            # gate banda Q4-b (PASS/FAIL)
qc/multiqc_report.html
qc/fastqc/                              # 80 reportes (R1 + R2 × 40 folds)
```

Las reads son byte-deterministas entre ejecuciones (`pigz -n -p 1 -c`; ver [Reproducibilidad](#7-garantías-de-reproducibilidad)).

### Etapa 4 — Ensamblaje + TransRate

**Outputs bajo `results/04_assembly/{version}/`:**

```
assembly_manifest.tsv                   # 26 columnas × 120 filas (40 folds × 3 assemblers)
qc/assembly_invariants.txt              # gate non-empty contigs
{strategy}/{fold_id}/cov200/{assembler}/
├── contigs.fasta
├── run.summary.tsv
└── transrate/
    ├── contigs.csv                     # métricas ref+reads por contig
    ├── assemblies.csv
    ├── run.summary.tsv
    └── *.blast                         # listos para el leakage-check de Etapa 5
```

Trinity 2.6.6 y TransRate 1.0.3 corren dentro de Docker (`biocontainers/trinityrnaseq` y `arnaudmeng/transrate`) en Apple Silicon; el wrapper maneja la traducción de paths host↔container.

### Etapa 5 — Precisión + leakage-check + CIF

Dos evidencias BLAST por ensamblado, **complementarias, nunca intercambiables**:

- **(a)** CRBB de TransRate (contigs vs `test_nuc.fasta`) → reusada vía `contigs.csv:reference_coverage` para TP / FP a Behera 2022 §3.2 F1@90 %.
- **(b)** BLAST de leakage (contigs vs `train_ref`) → se ejecuta en esta etapa para `FP_paralog` en la descomposición three-way.

**Outputs bajo `results/05_accuracy/{version}/`:**

```
accuracy_manifest.tsv                   # 46 columnas × 120 filas
strategy_summary.tsv                    # 16 filas: base 9 + 3 asm-marginal + 3 strat-marginal + 1 grand-pool
leakage_summary.tsv                     # schema legacy (drop-in a three_way_classify)
qc/accuracy_invariants.txt              # 12 checks REQUIRED + 2 ADVISORY
qc/accuracy_verdict.ok                  # sentinel emitido al PASS
inputs/assembly_manifest.tsv.sha256     # snapshot inmutable del handoff Etapa 4
```

Nuevas columnas sobre las 26 de Etapa 4: conteos de leakage (`n_train_hits_total`, `n_train_hits_high`), denominador S1 (`input_n_seq_denominator`), conteos Behera (`TP`, `FP`, `FP_partial`, `FP_nohit`, `TP_refs`, `FN`), métricas clásicas (`precision`, `sensitivity`, `F1`), descomposición three-way (`FP_paralog`, `FP_spurious`, `precision_ood`, `precision_combined`, `CIF_assembly`) y dos flags de Grimm (`grimm_type_1_flag`, `grimm_type_2_flag`).

### Etapa 6 — Análisis estadístico + artefactos de publicación

**Outputs bajo `results/06_analysis/{version}/`:**

```
tables/                                 # cinco TSV listos para publicación
├── table1_cif_per_assembler.tsv        # CI bootstrap 95% de mean_F1 y mean_CIF (R=10000, seed fijo)
├── table_wilcoxon_pairwise.tsv         # 9 filas: 3 pares × 3 assemblers, corrección Holm
├── table_kruskal_wallis.tsv            # efecto assembler global + post-hoc Dunn si p < 0.05
├── table_marginals_by_strategy_assembler.tsv
└── table_subgroup_by_superfamily.tsv   # solo S1, ≥5 folds por SF

figures/                                # seis figuras × dos formatos = doce archivos
├── Fig02_precision_vs_sensitivity.{png,pdf}    (solo S1)
├── FigF1_by_superfamily.{png,pdf}              (solo S1)
├── FigCIF_per_assembler.{png,pdf}              (headline)
├── Fig_three_way_stack.{png,pdf}
├── Fig_leakage_distribution.{png,pdf}
└── Fig06_grimm_flag_heatmap.{png,pdf}          (nueva: 3×3, dos paneles, viridis + anotación k/N)

manuscript_snippets/                    # Markdown copy-paste listo para GigaScience
├── data_availability.md                # incluye lineage SHA-256 + MD5 del config
└── availability_and_requirements.md    # pins de envs auto-extraídos de workflow/envs/*.yaml

qc/analysis_invariants.txt              # 10 REQUIRED + 2 ADVISORY
qc/analysis_verdict.ok                  # sentinel emitido al PASS
```

El test de Dunn está implementado **inline** (25 líneas; Dunn 1964 + corrección de empates Dinno 2015) en lugar de depender de un paquete conda faltante — ver `workflow/scripts/stats_wilcoxon_kruskal.R::dunn_test_inline()`.

**Fuera de scope de Etapa 6:** los 22 transcriptomas reales publicados referenciados en Fig 5 y Table 2 del manuscrito se difirieron a una futura Etapa 7 (Real-World Validation) que consumirá `resources/real_transcriptomes/real_assembly_stats.tsv` cuando esté disponible.

---

## 7. Garantías de reproducibilidad

El workflow está diseñado para producir **outputs byte-idénticos** dado el mismo snapshot ConoServer, el mismo `config.yaml`, y los mismos environments conda-lock.

| Capa                     | Mecanismo |
|--------------------------|-----------|
| Snapshot de entrada      | `resources/conoserver/{version}/conoserver_nucleic.xml.gz` con checksum en `config.yaml:conoserver.expected_sha256` |
| Integridad del config    | El MD5 de `config.yaml` se embebe verbatim en `manuscript_snippets/data_availability.md` |
| Integridad handoff etapas| Cada manifest emite un `.sha256` compañero; la Etapa N+1 siempre captura el checksum consumido bajo `inputs/…sha256` |
| Determinismo RNG         | Fórmula de seed ART `base + strategy_offset + fold_index + coverage`; seed de bootstrap `20260717` fijo; `pigz -n -p 1 -c` remueve mtime para gzip determinista |
| Pinning de software      | Cada env conda pinnea sus paquetes críticos; imágenes Docker pinneadas a tags específicos (`biocontainers/trinityrnaseq:v2.6.6dfsg-6-deb_cv1`, `arnaudmeng/transrate:1.0.3`); Snakemake pinneado a `>=9.0,<10` |
| Contrato de gate         | Cada etapa tiene un gate mandatorio que emite `verdict: PASS` en su cabecera; una regla downstream verdict-gate detiene el DAG en `FAIL` mientras el reporte sobrevive en disco (ver gotcha 5) |

Para verificar reproducibilidad en un clone limpio, compara el MD5 final de `config.yaml` y los cuatro SHA-256 de handoff emitidos en `results/06_analysis/{v}/manuscript_snippets/data_availability.md` contra el archivo publicado en el DOI.

---

## 8. Integración continua

Dos workflows de GitHub Actions vigilan el pipeline en cada pull request:

- **`.github/workflows/06_analysis.yml`** — lint + dry-run de Etapa 6. Instala Snakemake en un runner Ubuntu, corre `py_compile` sobre cada script Python de Etapa 6, `snakemake --lint` sobre el workflow entero, fabrica placeholders vacíos para outputs de Etapas 1–5, y luego corre `snakemake -n stage6`. Verifica que se schedulen ≥ 8 jobs `stage6_*`. Rápido (~2 min), detecta cualquier regresión estructural.
- Workflows adicionales por-etapa viven bajo `.github/workflows/` y se disparan por path filters.

CI no puede correr el pipeline completo (~7 horas). La validación end-to-end sucede en el M4 del maintainer antes de cada release; el lineage SHA-256 resultante se publica en las release notes y se espeja en Zenodo.

---

## 9. Solución de problemas — gotchas conocidos

Cada gotcha abajo costó al menos un ciclo de debug durante el desarrollo y ahora está documentado en el código. Si te topas con uno, el fix ya está en el repositorio — esta tabla existe para que sepas *qué* síntoma mapea a *cuál* fix.

| # | Síntoma | Causa raíz | Ubicación del fix |
|:-:|---------|------------|-------------------|
| 1 | `SyntaxError: from __future__ imports must occur at the beginning of the file` | Snakemake `script:` inyecta su objeto `snakemake` arriba del cuerpo del módulo | NO usar `from __future__ import annotations` en scripts cargados vía `script:`. Python ≥ 3.11 soporta genéricos PEP 585 nativos |
| 2 | `zcat: can't stat foo.gz.Z` en macOS | BSD `/usr/bin/zcat` solo lee `.Z`, no `.gz` | Usar `pigz -dc` o `gunzip -c` en reglas shell; `gzip.open` en Python. Nunca `zcat` |
| 3 | `cannot open the connection` cuando script R hace `source(file.path(SCRIPT_DIR, "helper.R"))` | Snakemake copia el script R a `.snakemake/scripts/tmp*.R`; el ingenuo `sys.frame(1)$ofile` resuelve al dir temp | Usar `snakemake@scriptdir` dentro de la rama `if (exists("snakemake"))` |
| 4 | `Rule parameter depends on checkpoint but checkpoint output is not defined as input file for the rule` | Snakemake 9 requiere el output del checkpoint como `input:` explícito cuando `params:` lo lee | Añadir el output del checkpoint a `input:` aunque el script nunca lo abra |
| 5 | El gate reporta FAIL y Snakemake borra el reporte | Exit code non-zero dispara `Removing output files of failed job … since they might be corrupted` | Partir el gate en dos reglas. La primera siempre sale con 0 (veredicto en la cabecera del reporte); la segunda `grep`ea la cabecera y sale con 1 en FAIL — sin outputs que auto-borrar |
| 6 | El BLAST de leakage reporta más hits que contigs existentes | `blastn -max_target_seqs 1` limita alineamientos *por sujeto*, no *por query*; alineamientos multi-HSP emiten varias líneas | Deduplicar por `qseqid` en el parser (primera fila gana — BLAST ordena por bitscore) |
| 7 | `failed to load cairo DLL` al escribir PDFs en Apple Silicon | Cairo requiere XQuartz, que macOS no incluye por default | NO forzar `device = grDevices::cairo_pdf` en `ggsave`; el device PDF por default (PostScript) produce output publicable |
| 8 | `PackagesNotFoundError: r-<pkg>` para un paquete que existe en CRAN | La convención de nombres de bioconda / conda-forge no siempre es `r-<dot_to_hyphen>`; algunos paquetes CRAN no tienen build conda para `osx-arm64` | Verificar tanto la variante con punto como con guión en `anaconda.org/conda-forge/`; si no existe, pull una alternativa más pesada o vendor el algoritmo inline |
| 9 | El tiempo de solve de conda explota solo para obtener una función de un paquete R | Añadir una dep pesada (`r-pmcmrplus`, `r-rstatix`) para un algoritmo bien documentado de ~30 líneas | Vendor el algoritmo in-script con cita a la literatura primaria (ejemplo: `dunn_test_inline()` en `stats_wilcoxon_kruskal.R`) |

Para explicaciones profundas y referencias de código, ver la base de conocimiento persistente bajo `context/` y el índice de memoria en las notas del maintainer del proyecto.

---

## 10. Preservación de artefactos legacy

Cada script retirado del pipeline pre-Snakemake se preserva verbatim bajo `context/legacy_stage{4,5,6}/` (referencia read-only; nunca ejecutado por el workflow). El índice de archivo correspondiente vive bajo `archive/<YYYY-MM-DD>/` y registra la fecha exacta y el racional de cada retirada. Esto satisface la regla del proyecto: **nunca borrar un original sin un backup fechado**.

Items archivados destacados:

- `archive/2026-06-26/` — legacy Etapa 2 (`LOSO_conoServerDB.R`, `Run_LOSO_pipeline.sh`, `LOSO_aggregate.R` v1)
- `archive/2026-06-30/` — legacy Etapa 3 (`Simulate_rnaseq_loso.sh`, `Effort_v0.R`)
- `context/legacy_stage4/` — legacy Etapa 4 (`Assemblers.sh`, `Assemblers_v2.sh`, `run_assembly_batches.sh`)
- `context/legacy_stage5/` — legacy Etapa 5 (`Train_LOSO_pipeline.sh`, `Accuracy_v2.{sh,slurm}`, `LOSO_metrics_core.R`, `LOSO_io.R`, `LOSO_aggregate_v2.R`, `LOSO_viz.R`)
- `context/legacy_stage6/` — legacy Etapa 6 (`LOSO_viz.R`, `Effort.R`, `Manuscript-Conotoxin-Benchmark.docx`, `ConotoxinBenchmark_LOSO_context.md`)
- `archive/2026-07-20/README_pre_stage6_backup.md` — la versión previa a esta re-escritura del README

---

## 11. Cómo contribuir

Ver [`CONTRIBUTING.md`](CONTRIBUTING.md). Los primeros issues buenos están etiquetados `good-first-issue` en el tracker de GitHub.

Convenciones de desarrollo (versión corta):

- Una clave de config = un parámetro de regla. Nunca hardcodear un valor dentro de una regla o script — leerlo desde `config["stageN"]["…"]`.
- Un env conda por familia de herramientas (`envs/blast.yaml`, `envs/r_loso.yaml`, `envs/r_analysis.yaml`, …). No sobrecargar envs.
- Cada regla declara `threads:`, `resources: mem_mb, runtime:` y un `log:` bajo `logs/`.
- Cada etapa nueva tiene un gate de invariantes obligatorio partido en `check_*` (siempre exit 0) + `verdict_gate` (halts en FAIL).
- Cualquier script legacy que se refactorice tiene su original preservado bajo `context/legacy_stage{N}/` primero.

---

## 12. Cita y licencia

- **Cita:** ver [`CITATION.cff`](CITATION.cff). Cada release taggeado obtiene su propio DOI Zenodo (anunciado en GitHub Releases).
- **Licencia:** [MIT](LICENSE).
- **Autor de correspondencia:** Ricardo Gomez-Reyes ([rgomez41@uabc.edu.mx](mailto:rgomez41@uabc.edu.mx)) — Universidad Autónoma de Baja California (UABC).
- **Colaborador metodológico:** Fernando Díaz (CICESE, [ferdiaz@cicese.edu.mx](mailto:ferdiaz@cicese.edu.mx)).
