# Guía de ejecución — Etapas 3 y 4

Continúa desde [`guia_ejecucion_etapas_1_2.md`](guia_ejecucion_etapas_1_2.md).
Presupone que ya generaste los `sampling_manifest.tsv` de Etapa 2.

---

## Etapa 3 — Simulación NGS con ART (Illumina)

**Genera:** reads paired-end `.fq.gz` bit-deterministas + manifest unificado + reportes QC.

**Contrato de salida (Ricardo Gomez-Reyes et al., in prep.):** HiSeq 2000, 100 bp PE, m=300, s=50, cobertura 200×, semilla determinista.

### Parámetros ART canónicos (`config.yaml → simulation.art`)

| Parámetro | Valor | Flag ART | Nota |
|---|---|---|---|
| `seq_sys` | `HS20` | `-ss HS20` | HiSeq 2000 100 bp built-in profile |
| `read_length` | 100 | `-l 100` | Coherente con `min_nucleotide_length=100` |
| `paired_end` | `true` | `-p` | Emite R2 |
| `mean_fragment` | 300 | `-m 300` | Manuscrito (era 350 en legacy) |
| `sd_fragment` | 50 | `-s 50` | Manuscrito (era 200 en legacy — irrealista) |
| `insertion_rate_r1/r2` | 0.0001 | `-ir/-ir2 0.0001` | Simétrico R1↔R2 (auditabilidad) |
| `deletion_rate_r1/r2` | 0.00009 | `-dr/-dr2 9e-05` | Simétrico R1↔R2 |
| `mask_n_freq` | 1 | `-nf 1` | Default; Etapa 1 ya filtra Ns |
| `no_aln` | `true` | `-na` | No emite ALN files |
| `emit_sam` | `false` | — | Solo `true` en titración opt-in |

**Semilla:** `art_seed = base + strategy_offset + fold_index + coverage` con `base=20260630`, `strategy_offset = {s0: 100000, s1: 200000, s3: 300000}`. Garantiza reads bit-idénticos entre corridas (sha256 estable si `pigz -n -p 1`).

### 1. Dry-run

```bash
snakemake -n --cores 1 -s workflow/Snakefile stage3
```

Espera: 37 jobs planificados (Etapas 1-3, incluye 1 checkpoint `stage3_sim_index` + 40 simulate_reads + 40 fastqc + aggregation + invariants + multiqc).

### 2. Ejecución real

```bash
snakemake --cores 4 --use-conda --rerun-triggers mtime \
          -s workflow/Snakefile stage3 2>&1 | tee run_stage3.log
```

Presupuesto: **~30 min** con `--cores 4`. Cada `simulate_reads` toma ~2s de ART + ~10s de FastQC.

### 3. Verificación del gate

```bash
cat  results/03_simulation/20062025/qc/simulation_invariants.txt | head -10
# Esperado: PASS con 0 failures sobre 40 rows
wc -l results/03_simulation/20062025/simulation_manifest.tsv
# Esperado: 41 (1 header + 40 rows)
```

Invariantes verificados (Q4-b two-sided band):
- (a) R1 y R2 presentes por cada fila
- (b) `n_r1_lower·0.9 ≤ n_r1_emitido ≤ n_r1_upper·1.05` — con `lower` = CDF-Normal-weighted per-transcript, `upper` = fórmula ingenua ideal PE
- (b') `n_r1 > 0`
- (c) `n_r1 == n_r2` estricto (paired-end parity)
- (d) `seqkit stats` aggregate report

### 4. Bit-determinismo (opcional)

Corriendo dos veces el mismo fold produce sha256 idénticos:

```bash
sha256sum results/03_simulation/20062025/s0_vfold_random/Fold01/cov200/reads/Fold01_R1.fq.gz
# Esperado: fcd0564f77635adc40c7d1d4bfe2e768eab3a9c664e06ff2c6865543d3114e26
snakemake --cores 1 --use-conda --rerun-triggers mtime -s workflow/Snakefile stage3 >/dev/null 2>&1
sha256sum results/03_simulation/20062025/s0_vfold_random/Fold01/cov200/reads/Fold01_R1.fq.gz
# Debe ser el mismo hash
```

### 5. Sub-workflow opcional — titración

Reproduce la Figura S1 (curva de saturación de cobertura). Activa `simulation.titration.enabled: true` en `config.yaml`:

```bash
snakemake --cores 4 --use-conda -s workflow/Snakefile \
          results/03_simulation/20062025/titration/figure_s1_coverage_saturation.pdf
```

Sweep sobre coverages `[5, 10, ..., 500]` para S0 (12 folds × 18 coberturas = 216 datasets).

---

## Etapa 4 — Ensamblaje + TransRate

**Genera:** contigs por assembler × fold + métricas TransRate mode `both` + manifest unificado.

### Prerequisitos Docker (una única vez)

```bash
# 1. Rosetta 2 (Apple Silicon)
softwareupdate --install-rosetta --agree-to-license

# 2. Docker Desktop instalado y corriendo
open -a Docker
until docker info >/dev/null 2>&1; do echo "Waiting for Docker..."; sleep 3; done

# 3. Pre-warm imágenes
docker pull --platform linux/amd64 biocontainers/trinityrnaseq:v2.6.6dfsg-6-deb_cv1
docker pull --platform linux/amd64 arnaudmeng/transrate:1.0.3
```

Verifica:

```bash
docker run --rm --platform linux/amd64 biocontainers/trinityrnaseq:v2.6.6dfsg-6-deb_cv1 Trinity --help | head -1
docker run --rm --platform linux/amd64 arnaudmeng/transrate:1.0.3 transrate --help | head -3
```

### Pre-warm envs conda (una única vez)

```bash
CONDA_SUBDIR=osx-64 snakemake --use-conda --conda-create-envs-only \
                              -s workflow/Snakefile stage4
```

Se crean 4 envs bajo `.snakemake/conda/<hash>_/`:
- `assembly_trinity`  — solo helpers (Trinity vive en Docker)
- `assembly_rnaspades` — SPAdes 4.x native
- `assembly_rnabloom` — RNA-Bloom 2.0.1 native (osx-arm64 sin Rosetta)
- `transrate`         — solo helpers (TransRate vive en Docker)

Toma ~15 min primera vez. Cached en subsecuentes.

### Assemblers configurados (`config.yaml → assembly.assemblers`)

| Assembler | Deployment | Memoria | Threads | Comando canónico |
|---|---|---:|---:|---|
| Trinity 2.6.6 | Docker `biocontainers/trinityrnaseq:v2.6.6dfsg-6-deb_cv1` | 8 GB | 6 | `Trinity --seqType fq --left R1 --right R2 --max_memory 8G --CPU 6 --no_normalize_reads --output ... --full_cleanup` |
| rnaSPAdes 4.3 | Conda `spades>=3.15` (Rosetta 2) | 6 GB | 6 | `rnaspades.py -1 R1 -2 R2 -o OUTDIR -t 6 -m 6` |
| RNA-Bloom 2.0.1 | Conda `rnabloom>=2.0` (arm64 nativo) | 4 GB | 6 | `rnabloom -l R1 -r R2 -t 6 -mem 4 -outdir OUTDIR` |

### TransRate (`config.yaml → assembly.transrate`)

- Modo `both` (reference + reads en un solo pase)
- `sanitize_reads: true` (obligatorio — ART emite headers `.../1` `.../2` que SNAP rechaza sin sanitize)
- `docker_image: arnaudmeng/transrate:1.0.3`
- `docker_platform: linux/amd64`

Comando dentro del container:
```
transrate --assembly contigs.fasta --reference test_nuc.fasta \
          --left R1.fq --right R2.fq \
          --output <parent_dir> --threads 4
```

### 1. Smoke test (S0-Fold01, 3 assemblers, ~30 min)

```bash
snakemake --cores 6 --use-conda --rerun-triggers mtime \
          -s workflow/Snakefile stage4_smoke 2>&1 | tee run_stage4_smoke.log
```

Espera 7 jobs (3 assemble_* + 3 transrate_score + 1 stage4_smoke aggregator).

Reporta los summary tsv:
```bash
for f in results/04_assembly/20062025/s0_vfold_random/Fold01/cov200/*/transrate/run.summary.tsv; do
    echo "--- $f ---"; cat "$f"
done
```

### 2. DAG completo (120 assemblies, ~3 h)

```bash
caffeinate -is snakemake --cores 6 --use-conda --keep-going \
           --rerun-triggers mtime -s workflow/Snakefile stage4 \
           2>&1 | tee run_stage4.log
```

**Notas críticas:**

- `--keep-going`: no aborta si un fold degrada (ej. rnaSPAdes en LOSO M_superfamily emite `scaffolds.fasta` en vez de `transcripts.fasta` — el wrapper acepta ambos)
- `--rerun-triggers mtime`: no re-corre por cambio de config MD5; solo por mtime del input
- `caffeinate -is`: mantiene el Mac despierto durante la corrida
- Docker Desktop debe estar arriba durante toda la corrida

### 3. Verificación del gate

```bash
cat results/04_assembly/20062025/qc/assembly_invariants.txt
# Esperado:
# # rows_audited: 120
# # rows_by_assembler: {'trinity': 40, 'rnaspades': 40, 'rnabloom': 40}
# # failures: 0
# PASS

wc -l results/04_assembly/20062025/assembly_manifest.tsv
# Esperado: 121 (1 header + 120 rows)
```

Invariantes verificados:
- (a) `contigs.fasta` presente por cada fila
- (b) contigs no-vacío (si `require_non_empty_contigs: true`)
- (c) `n_contigs >= min_contigs_per_assembly` (default 1)
- (d) TransRate `contigs.csv` presente y no-vacío

### 4. Interpretación por-assembler (smoke S0-Fold01)

| Assembler | n_contigs | N50 | p_good_contigs | ref_coverage | TRANSRATE_SCORE |
|---|---:|---:|---:|---:|---:|
| rnaSPAdes 4.3.0 | 108 | **512** | 0.837 | 0.412 | **0.381** |
| Trinity 2.6.6 | 132 | 422 | 0.708 | **0.515** | 0.279 |
| RNA-Bloom 2.0.1 | 194 | 380 | 0.822 | 0.409 | 0.136 |

Historia biológica (para el paper):
- **rnaSPAdes gana el score compuesto** — filtra agresivo, 99% CRBB hits, alta selectividad
- **Trinity recupera más genes completos** — `cov95=80/147 (54%)` vs 31% de los otros
- **RNA-Bloom over-fragmenta** — 30% de contigs sin CRBB, típico del Bloom-filter approach en libraries cortas

---

## Troubleshooting

Ver [`stage4_troubleshooting.md`](stage4_troubleshooting.md) para los 10 fixes aplicados durante la puesta en producción (Docker daemon, seqkit v2.8 naming, ART `/1` `/2` suffixes, TransRate `assemblies.csv` en cwd, etc.).

Errores comunes y respuestas rápidas:

| Síntoma | Causa | Fix |
|---|---|---|
| `docker daemon not reachable` | Docker Desktop no corriendo | `open -a Docker` |
| `Snap unmatched read IDs` | ART emite `/1 /2` suffixes | Confirma `sanitize_reads: true` en config |
| `assemblies.csv would be overwritten` | Residual de intento anterior | Wrapper pre-limpia; verifica que estás corriendo la versión actual |
| `rnaSPAdes produced no transcripts.fasta` | Degradó a genome-mode en LOSO chico | Ya cubierto: wrapper acepta `scaffolds.fasta` como fallback |
| Trinity `returned non-zero exit status 1` | Trinity 2.6.6 `--full_cleanup` bug | Ya cubierto: wrapper valida por presencia del fasta, no por rc |
