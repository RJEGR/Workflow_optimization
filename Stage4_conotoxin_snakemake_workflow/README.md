# ConotoxinBenchmark

Reproducible, modular Snakemake workflow for the **systematic benchmark of de novo transcriptomic assemblers** on simulated conotoxin RNA-seq, with three independent sampling strategies to control for data circularity.

> **Resumen ejecutivo.** Este repositorio rediseña en Snakemake ≥ 9.0 un pipeline bioinformático de 6 etapas (curación ConoServer → muestreo → simulación ART → ensamblaje → métricas TransRate → análisis R) bajo principios FAIR y Open Science. Toda la parametrización vive en `config/config.yaml` (validada por JSON Schema); cada etapa es atómica, testeable en CI y trazable a su versión de datos. Licencia MIT, DOI vía Zenodo, indexación bio.tools.

## Snakemake version

The initial design targeted Snakemake **v3.10.1** (as specified in the project brief). On 2026-06-26 we detected that the development host runs **Snakemake v9.23.1** with Python 3.14, and the project lead opted to migrate. Rationale: v3.10.1 has been unsupported since 2018 and cannot be installed cleanly on modern Python; v9 brings JSON-Schema config validation, modern executors, and a maintainable CI footprint. The pipeline now requires `snakemake >= 9.0` (enforced via `min_version("9.0")` in the Snakefile).

---

## Estado del rediseño

| Etapa | Componente | Estado |
|---|---|---|
| 1 | Limpieza/Curación ConoServer | ✅ Rediseñada (Agente 1) |
| 2 | Sampling (v-fold / LOSO / MMseqs2) | ⏳ Pendiente (Agente 2) |
| 3 | Simulación ART | ⏳ Pendiente (Agente 3) |
| 4 | Ensambladores (sweep k-mer × depth) | ⏳ Pendiente (Agente 4) |
| 5 | Métricas TransRate / Accuracy | ⏳ Pendiente (Agente 5) |
| 6 | Análisis estadístico R | ⏳ Pendiente (Agente 6) |

## Arquitectura

```
ConotoxinBenchmark/
├── config/                  # YAML único de parámetros del pipeline
├── workflow/
│   ├── Snakefile            # punto de entrada
│   ├── rules/               # una sub-Snakefile por etapa (01_…06_)
│   ├── scripts/             # scripts atómicos (R/Python/shell)
│   └── envs/                # ambientes conda por etapa
├── resources/conoserver/    # snapshots inmutables por versión
├── results/                 # outputs reproducibles (gitignored)
├── tests/                   # miniset + tests de integración para CI
└── .github/                 # Actions, plantillas Issue/PR, CODEOWNERS
```

## Ejecución rápida (Etapa 1)

Desde el directorio del repositorio (donde vive `workflow/`, `config/`, `tests/`):

```bash
# 1) Dry-run: SÓLO planifica, NO escribe nada. El flag -n significa --dry-run.
snakemake -n --use-conda --configfile config/config.yaml

# 2) Ejecución real (esto sí genera resultados):
snakemake --use-conda --cores 4 --configfile config/config.yaml
```

> **Aviso.** `snakemake -n …` nunca produce salidas — sólo muestra el DAG que se ejecutaría. Si no ves archivos bajo `results/01_curation/<version>/` después de un dry-run, es esperado. Para generar archivos, omite `-n`.

### Modo offline / snapshot pre-validado

Si ya tienes el XML de ConoServer descargado, deja la clave `conoserver.local_source` en `config/config.yaml` apuntando al archivo (`.xml` o `.xml.gz`). La regla `download_conoserver` lo detecta y omite la descarga.

Output canónico de Etapa 1 que consume Etapa 2:

```
results/01_curation/{version}/
├── curated_nuc.fasta              # nucleótido, headers limpios, sin "|"
├── curated_prot.fasta             # proteína, mismo orden e IDs
├── curated_metadata.tsv           # sidecar por 'hits'
├── filter_report.tsv              # trazabilidad del descarte
└── header_invariants.txt          # invariantes verificadas
```

## Cumplimiento FAIR

- **F**indable: DOI Zenodo por release + `CITATION.cff` + indexación bio.tools.
- **A**ccessible: descarga ConoServer versionada bajo `resources/conoserver/{version}/`, SHA256 fijo en `config.yaml`.
- **I**nteroperable: FASTA estándar, TSV tidy, metadatos clave–valor en sidecar.
- **R**eusable: licencia MIT, ambientes conda pinneados, invariantes explícitos entre etapas.

## Contribuir

Lee [`CONTRIBUTING.md`](CONTRIBUTING.md). Buenos primeros Issues están etiquetados `good-first-issue`.

## Cita

Ver [`CITATION.cff`](CITATION.cff). El DOI de cada versión publicada se anuncia en GitHub Releases.

## Licencia

[MIT](LICENSE).
