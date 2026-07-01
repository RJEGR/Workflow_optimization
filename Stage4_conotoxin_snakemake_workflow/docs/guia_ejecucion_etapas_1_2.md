# Guía de ejecución — Etapas 1 y 2

Desde el directorio raíz del workflow (`_snakemake_redesign/`).

---

## Prerequisitos

```bash
# Verificar versión de Snakemake (requiere >= 9.0)
snakemake --version

# Verificar que conda/mamba está disponible
conda --version
```

---

## Etapa 1 — Curación ConoServer

**Genera:** FASTAs curados (nucleótido + proteína), metadatos y reporte de filtros.

### 1. Dry-run (planificación sin escribir nada)

```bash
snakemake -n --use-conda --configfile config/config.yaml
```

Revisa el DAG impreso. Si ves las 5 reglas de Stage 1 listadas, está listo.

### 2. Ejecución real

```bash
snakemake --use-conda --cores 4 --configfile config/config.yaml \
  results/01_curation/20062025/curated_nuc.fasta \
  results/01_curation/20062025/curated_prot.fasta \
  results/01_curation/20062025/curated_metadata.tsv \
  results/01_curation/20062025/filter_report.tsv \
  results/01_curation/20062025/header_invariants.txt
```

> **Nota:** El XML local ya está configurado en `config/config.yaml` bajo  
> `conoserver.local_source: "../conoserver_nucleic_20062025.xml"` — no requiere descarga.

### Outputs esperados

```
results/01_curation/20062025/
├── curated_nuc.fasta
├── curated_prot.fasta
├── curated_metadata.tsv
├── filter_report.tsv
└── header_invariants.txt
```

---

## Etapa 2 — Sampling (S0 / S1 / S3)

**Genera:** manifiestos de partición train/test para las tres estrategias de muestreo.  
Requiere que Etapa 1 esté completa.

### 1. Dry-run

```bash
snakemake -n --use-conda --configfile config/config.yaml
```

Verifica que las reglas `s0_vfold_random_split`, `s1_loso_split` y `s3_nri_split` aparecen en el plan.

### 2. Ejecución real (las tres estrategias)

```bash
snakemake --use-conda --cores 8 --configfile config/config.yaml
```

O para ejecutar ambas etapas (1 + 2) en una sola llamada, simplemente omite targets explícitos — el `rule all` cubre ambas.

### Outputs esperados

```
results/02_sampling/20062025/
├── s0_vfold_random/
│   ├── sampling_manifest.tsv
│   └── split_invariants.txt
├── s1_loso/
│   ├── sampling_manifest.tsv
│   ├── split_invariants.txt
│   ├── loso_power_diagnostics.tsv
│   └── superfamily_distribution.tsv
├── s3_nri/
│   ├── sampling_manifest.tsv
│   ├── split_invariants.txt
│   └── nearest_reference_identity.tsv
└── cross_strategy_invariants.txt
```

---

## Comandos de diagnóstico

```bash
# Ver el DAG completo como imagen (requiere graphviz)
snakemake --dag --configfile config/config.yaml | dot -Tpng > dag.png

# Ver log de una regla específica
cat logs/01_curation/20062025/download.log

# Forzar re-ejecución de una regla (sin borrar outputs)
snakemake --forcerun filter_records --use-conda --cores 4 --configfile config/config.yaml
```

---

## Solución de problemas frecuentes

| Síntoma | Causa probable | Acción |
|---|---|---|
| `MissingInputException` en Stage 2 | Stage 1 no completó | Revisar logs en `logs/01_curation/` |
| `conda environment not found` | Primer run tarda en crear envs | Esperar; agregar `--conda-frontend mamba` para acelerar |
| SHA256 mismatch en descarga | XML descargado corrupto | Usar `local_source` en `config.yaml` |
| Stage 2 S3 muy lento | MMseqs2 en CPU única | Aumentar `--cores` (recomendado: 8+) |
| `ValidationError` al iniciar | Campo requerido faltante en `config.yaml` | Revisar `config/schemas/config.schema.yaml` | Acciones recomendadas |
