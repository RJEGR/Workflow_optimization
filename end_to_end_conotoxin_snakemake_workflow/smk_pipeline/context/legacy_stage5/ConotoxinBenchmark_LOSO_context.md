# ConotoxinBenchmark — Contexto LOSO + Anti-circularidad

**Última actualización:** 25 de junio de 2026
**Autor del proyecto:** Ricardo (UABC / colaborador: Fernando Díaz, CICESE — ferdiaz@cicese.edu.mx)
**Ubicación del proyecto:** `/Users/rjegr/Documents/GitHub/ConotoxinBenchmark/`
**Revista objetivo principal:** GigaScience (alternativas: *Briefings in Bioinformatics*, *Toxins*, *Marine Drugs*)

---

## 1. Visión general del manuscrito

**Título:** *Comparative Evaluation of de novo Assemblers and a Confidence-Based Annotation Strategy for Conotoxin Identification*

**Resumen del estudio:**
Benchmark de 12 ensambladores de transcriptoma *de novo* (Trinity, rnaSPAdes, IDBA, MEGAHIT, RNA-Bloom, PLASS/PinguiN, StringTie, Trans-ABySS, Bridger, BinPacker, SOAP-denovo, Cstone, TransLiG) sobre un catálogo simulado de conotoxinas derivado de ConoServer. Se valida sobre 22 transcriptomas públicos publicados + 3 transcriptomas novedosos generados in-house (*Conus brunneus*, *C. nux*, *C. princeps*).

**Diseño actual:** validación cruzada aleatoria de 12 *folds* (`group_vfold_cv` estratificada por superfamilia).

**Aporte metodológico nuevo (en desarrollo):** Leave-One-Superfamily-Out (LOSO) Cross-Validation como estrategia para eliminar circularidad compuesta tipo-2 (Grimm et al., 2015; Bernett et al., 2024).

---

## 2. Hallazgo científico central

> **La vulnerabilidad de circularidad principal en el pipeline de transcriptómica de conotoxinas se localiza en la etapa de anotación, no en la etapa de ensamblaje.**

- Bajo LOSO, IDBA (0.96) y MEGAHIT (0.92) retienen la mayor precisión OOD; bajo CV aleatorio ningún ensamblador supera ~50% de precisión al umbral 90% de identidad.
- El paper se reposiciona como extensión metodológica de Holding et al. (2018), no como reemplazo.

**Métrica novedosa propuesta:** **Circularity Inflation Factor (CIF)**
- CIF = precision_combined / precision_ood
- Cuantifica cuánto inflaba el CV aleatorio la precisión reportada, por ensamblador.

---

## 3. Resultados LOSO (estado actual)

### Marginales por ensamblador (OOD)

| Ensamblador | Precisión OOD media ± SD | n SFs | Mediana contigs/fold | Mediana cobertura ref. |
|---|---|---|---|---|
| **IDBA** | 0.959 ± 0.078 | 20 | 9.5 | 0.936 |
| **MEGAHIT** | 0.919 ± 0.140 | 20 | 8.0 | 0.942 |
| **rnaSPAdes** | 0.905 ± 0.089 | 10 | 55.5 | 0.917 |
| Trinity | 0.760 ± 0.192 | 22 | 20 | 0.941 |
| RNA-Bloom | 0.667 ± 0.203 | 22 | 15.5 | 0.943 |
| PLASS / PinguiN | 0.108 ± 0.034 | 22 | 2,943 | 0.936 |

### Interpretación clave

- Las superfamilias grandes con especialización por presa (A, O1, M, T, D) muestran las mayores caídas de precisión (Trinity Δ=0.28, MEGAHIT Δ=0.20).
- PLASS está mal evaluado con métrica nucleotídica — produce proteínas; corregir antes de publicar.
- rnaSPAdes solo corrió en 10 SFs (no en 20–22 como los demás) → corregir desbalance antes de comparar.

---

## 4. Strategy 1 — Leave-One-Superfamily-Out (LOSO) CV

### Diseño operativo

```
test_<sf>.fasta   →  reads simulados  →  ensamblaje  →  TransRate vs test_<sf>.fasta
train_<sf>.fasta  →  NUNCA visto por ensamblador ni por scorer (solo auditoría leakage)
```

### Implementación actual

- `rsample::group_vfold_cv` con `v = n_distinct(genesuperfamily)` y `MIN_SF_SIZE = 5` filtra SFs con < 5 secuencias.
- Total de folds eligibles: 22 superfamilias.
- Cada fold: simula reads con ART, ensambla con cada herramienta, califica con TransRate CRBB contra `test_<sf>.fasta` solamente.

### Estado del consejo LLM (advisor panel)

**Recomendación adoptada (Executor + First Principles framing):**

1. Re-calificar ensambles LOSO usando F1@90%-identity-full-length (la misma métrica del §3.2 del manuscrito).
2. Restringir tabla cross-tool LOSO a las 10 SFs donde los 6 ensambladores corrieron.
3. Añadir figura única: paired random-CV vs LOSO F1 por ensamblador con Wilcoxon p-values.
4. Reportar CIF por tool.
5. Añadir ~600 palabras en Métodos (§2.1.1) y Resultados (§3.X). Definir "compound circularity" en primera mención. Citar Roberts et al. (2017), Bernett et al. (2024), Grimm et al. (2015).
6. Usar los 22 transcriptomas reales como árbitro empírico: ¿qué esquema CV predice mejor el ranking real?
7. **PLASS/PinguiN fuera de la tabla principal de precisión** o calificada en eje protein-level separado.
8. NO pivotar a un "methods paper" — añadir LOSO como sección dedicada dentro del benchmark existente.

---

## 5. Calibración del ensamblador con `train_<sf>.fasta`

### Regla fundamental
El ensamblador no puede ver `train_<sf>.fasta` en ningún momento en que esa información pueda fluir hasta la decisión de qué contig emitir para el fold `<sf>`.

### Opciones legítimas (por orden de invasividad)

| Opción | Qué calibra | Legitimidad | Coste |
|---|---|---|---|
| **3a. Calibración pre-fold única** | Hiperparámetros del ensamblador (k-mer, min_contig) sobre conjunto disjunto a todos los folds | ✅ Roberts et al. (2017) §"Step 5" | Bajo |
| **3b. Calibración de post-procesado por fold** | Umbrales de ConoSorter / TransDecoder / SignalP sobre `train_<sf>.fasta` simulado, aplicado a `test_<sf>.fasta` | ✅ Bernett et al. (2024) Q7 — equivalente a nested CV | Medio (recomendado) |
| **3c. Calibración suave (soft guidance)** | HMMs por fold de ConoSorter usando solo `train_<sf>.fasta` | ✅ El más riguroso pero requiere conocer arquitectura interna de ConoSorter | Alto |

### Lo que NO puede hacerse
- ❌ Pasar `train_<sf>.fasta` como `--genome_guided_bam` al ensamblador del fold `<sf>`
- ❌ Seleccionar k-mer óptimo por fold contra `train_<sf>.fasta`
- ❌ Filtrar contigs por similitud a train SI reemplaza la métrica (sí si solo audita)

### Límites duros (no resolubles por calibración)
- PLASS 0.108 → métrica equivocada, no calibración.
- Trinity en B1 a 0.35 → enumeración exhaustiva de caminos en grafo con n_train muy pequeño.
- RNA-Bloom en conodipine a 0.33 → asunción de coverage tipo single-cell.

---

## 6. Framework R modular (entregado en sesión actual)

### Archivos producidos (ubicación: `/mnt/user-data/outputs/`)

| Archivo | Líneas | Responsabilidad |
|---|---|---|
| `LOSO_metrics_core.R` | 278 | Funciones puras: `read_contigs()`, `calculate_metrics()`, `three_way_classify()`, `compute_cif()` |
| `LOSO_io.R` | 160 | I/O: discovery de paths, loaders de manifest/metadata/leakage, conteo FASTA via Biostrings |
| `LOSO_viz.R` | 235 | 5 funciones de plot (ggplot objects, sin ggsave) |
| `LOSO_aggregate_v2.R` | 241 | Orquestador CLI con `optparse`, 6 pasos numerados |
| `_smoke_test.R` | 81 | Test sintético end-to-end (assertions pasan en R 4.3) |

### Decisiones de diseño consolidadas

**1. Métrica §3.2 reproducida verbatim.** Behera et al. (2022): FP = "partial + no-hit" colapsados. TP y FP cuentan contigs; sensibilidad usa TP_refs distintos / InputNsequences.

**2. Clasificación tres-vías usando `leakage_summary.tsv` tal cual:**
```
FP_paralog  = min(rawcontigs - TP, n_leak_high)    # cap conservador
FP_spurious = rawcontigs - TP - FP_paralog
precision_ood      = TP                / rawcontigs
precision_combined = (TP + FP_paralog) / rawcontigs
CIF (per assembly) = precision_combined / precision_ood
```

**3. Modular por concerns, no por datos.** Toda función en `core` toma tibble y devuelve tibble; toda función en `viz` toma tibble y devuelve ggplot.

### Comando de ejecución

```bash
Rscript LOSO_aggregate_v2.R \
  --loso_dir /Users/rjegr/Documents/GitHub/ConotoxinBenchmark/INPUTS/vfolds_loso_resampling_dir \
  --sim_dir  /Users/rjegr/Documents/GitHub/ConotoxinBenchmark/INPUTS/vfolds_loso_resampling_dir/transrate_contigs_dir \
  --out_dir  LOSO_summary_v2 \
  --threshold 0.90
```

### Outputs esperados

**TSVs:**
- `LOSO_per_fold_metrics_v2.tsv` — un row por assembly × threshold
- `LOSO_three_way_classification.tsv` — + columnas FP_paralog/spurious, precision_ood/combined
- `LOSO_per_superfamily_summary_v2.tsv` — promedios por (SF × tool)
- `LOSO_cif_per_tool.tsv` — **tabla principal anti-circularidad**
- `LOSO_leakage_summary_v2.tsv` — auditoría de leakage por SF

**PNGs (300 dpi):**
- `LOSO_precision_vs_sensitivity.png` — scatter faceteado por tool
- `LOSO_F1_by_superfamily.png` — line plot
- `LOSO_CIF_per_tool.png` — barra con línea horizontal en CIF=1
- `LOSO_three_way_stack.png` — stacked bar
- `LOSO_leakage_distribution.png` — boxplot QC

---

## 7. Bloqueadores activos para submission a GigaScience

| # | Bloqueador | Estado |
|---|---|---|
| 1 | Secciones obligatorias "Data and Materials" y "Availability and Requirements" | Borradas con placeholders por Claude |
| 2 | Conclusión (§5), Keywords, Author Contributions (CRediT) | Pendiente |
| 3 | PinguiN sensitivity 0.9±0.002 (Results) vs 0.85±0.002 (Discussion) | Por verificar |
| 4 | Sección 3.3 faltante (numeración no secuencial) | Pendiente |
| 5 | Placeholder literal `(formula)` en Methods 2.2.1 | Por resolver |
| 6 | Cita sospechosa "Ramírez-Sánchez et al. (2026)" — futura | Por verificar |
| 7 | ~13 citas en texto sin entrada en bibliografía (Behera 2022, Simão 2015 BUSCO, Kaas 2011/2012, Natsidis 2019, Nachtigall 2020, Hernández-Pérez 2022, Koua 2021, etc.) | Por completar |
| 8 | Gilly et al. — 2010 en texto, 2011 en referencias | Discrepancia |
| 9 | "Phoung et al., 2016" → typo de Phuong et al. | Correción |
| 10 | Formato APA → numerado secuencial GigaScience `[1], [2-4]` | Pendiente |

---

## 8. Top 5 referencias clave para LOSO/anti-circularidad

1. **Bernett, J., et al. (2024).** Guiding questions to avoid data leakage in biological machine learning applications. *Nature Methods*, *21*(8), 1444–1453.
2. **Roberts, D. R., et al. (2017).** Cross-validation strategies for data with temporal, spatial, hierarchical, or phylogenetic structure. *Ecography*, *40*(8), 913–929.
3. **Grimm, D. G., et al. (2015).** The evaluation of tools used to predict the impact of missense variants is hindered by two types of circularity. *Human Mutation*, *36*(5), 513–523.
4. **Conticello, S. G., et al. (2001).** Mechanisms for evolving hypervariability: The case of conopeptides. *Mol. Biol. Evol.*, *18*(2), 120–131.
5. **Steinegger, M., Mirdita, M., & Söding, J. (2019).** Protein-level assembly increases protein sequence recovery from metagenomic samples manyfold. *Nature Methods*, *16*(7), 603–606.
6. **Hölzer, M., & Marz, M. (2019).** De novo transcriptome assembly: A comprehensive cross-species comparison of short-read RNA-Seq assemblers. *GigaScience*, *8*(5), giz039.

---

## 9. Preferencias de estilo del autor

- **Idioma:** Inglés para submission; español para discusión conceptual y notas de planificación.
- **Gaps:** Marcar con `[UPPERCASE]` en notación de bracket, no rellenar silenciosamente.
- **Sin alucinaciones:** ninguna referencia inventada bajo ninguna circunstancia.
- **Decisiones:** preferir entrega con racional explícito (tablas comparativas, paneles multi-perspectiva tipo `/llm-council`).
- **Outputs:** preferir código de producción listo y documentos formateados, no outlines.
- **Lenguaje analítico:** R y bash primarios; Python para extracción de datos cuando se necesite.

---

## 10. Próximos pasos sugeridos (orden de prioridad)

1. **[Inmediato]** Correr `LOSO_aggregate_v2.R` sobre los datos reales y verificar que `LOSO_cif_per_tool.tsv` produce CIFs interpretables.
2. **[Esta semana]** Restringir tabla LOSO a las 10 SFs compartidas por los 6 ensambladores; resolver desbalance rnaSPAdes.
3. **[Esta semana]** Decidir: ¿PLASS fuera de tabla principal, o eje protein-level separado?
4. **[Este mes]** Implementar Bloque 3b (calibración de post-procesado por fold sobre ConoSorter umbrales).
5. **[Este mes]** Comparar ranking LOSO vs ranking en los 22 transcriptomas reales — el árbitro empírico.
6. **[Antes de submission]** Resolver los 10 bloqueadores GigaScience listados en §7.
