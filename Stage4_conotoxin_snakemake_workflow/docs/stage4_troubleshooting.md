# Stage 4 — Troubleshooting log (2026-07-01 → 2026-07-14)

Bitácora de los **10 problemas** encontrados durante la puesta en producción del pipeline de ensamblaje + TransRate en Apple Silicon M4 con 16 GB RAM, y sus fixes definitivos. Todos los fixes están ya aplicados en el código actual; este documento es historia + referencia para contribuidores futuros que encuentren errores similares.

Contexto: Etapa 4 arrancó con la premisa "solo conda local, sin Docker" (2026-07-01). Terminó cerrando (2026-07-14) con Trinity y TransRate vía Docker por razones que se documentan abajo, y con RNA-Bloom + rnaSPAdes vía conda como planeado inicialmente.

---

## 1. Trinity Bioconda ➜ `bioconductor-go.db` segfault en osx-arm64

**Síntoma.**
```
ERROR conda.core.link:_execute(1033): An error occurred while installing package
'bioconda::bioconductor-go.db-3.20.0-r44hdfd78af_0'.
*** caught segfault *** address 0x0, cause 'invalid permissions'
```

**Causa.** Trinity ≥ 2.15 en Bioconda pulls transitivamente `bioconductor-goseq → bioconductor-go.db`. Su post-link script invoca `R CMD INSTALL`, que en Apple Silicon usa el R nativo del sistema (`/Library/Frameworks/R.framework/…`) — arm64 — pero intenta cargar librerías Bioconductor compiladas para x86_64 (bajo `CONDA_SUBDIR=osx-64`) o pathológicamente segfaultea al byte-compile en arm64 nativo.

**Fixes intentados y descartados.**
- Downgrade a `trinity=2.13.2` (pre-goseq) — Bioconda ya no lo tiene disponible en las builds actuales.
- Compilación nativa desde GitHub — requiere `cmake + autoconf + automake + libtool + gcc@14` via Homebrew, más `git clone --recursive` (submodules); parked por yak-shaving excesivo.

**Fix definitivo.** Trinity 2.6.6 vía Docker (`biocontainers/trinityrnaseq:v2.6.6dfsg-6-deb_cv1`). La versión es más antigua (2018) pero core stable; se documenta en Métodos como constraint de la M4-portable run vs la HPC run (donde Trinity ≥ 2.15 sí resuelve en Bioconda Linux).

---

## 2. TransRate Bioconda ➜ `PackagesNotFoundError`

**Síntoma.**
```
PackagesNotFoundError: The following packages are not available from current channels:
  - transrate
```

**Causa.** El paquete `transrate` fue eliminado de Bioconda ~2026-06 (la dep Ruby 2.2 ya no resolvía en canales modernos). El paquete que queda, `bioconductor-transrate`, es un R package distinto (name collision).

**Fix.** TransRate vía Docker (`arnaudmeng/transrate:1.0.3`, fork mantenido). El CLI y el output-file schema son idénticos al original de Smith-Unna. Pin a `:1.0.3` (no `:latest`) para reproducibilidad.

---

## 3. Docker daemon no corriendo ➜ fail-fast del wrapper

**Síntoma.**
```
ERROR: docker daemon not reachable. Start Docker Desktop.
```
Exit code 11.

**Causa.** El wrapper 16/19 verifica `docker info` antes de correr. Si Docker Desktop está apagado, aborta con mensaje claro.

**Fix (usuario).**
```bash
open -a Docker
until docker info >/dev/null 2>&1; do sleep 3; done
```

Recomendable en macOS: `caffeinate -is snakemake ...` para que el Mac no se duerma durante corridas de varias horas.

---

## 4. Trinity 2.6.6 `--full_cleanup` ➜ rc=1 aunque el fasta esté OK

**Síntoma.**
```
Butterfly assemblies are written to /work/.../Trinity_out_dir.Trinity.fasta
CMD: get_Trinity_gene_to_trans_map.pl ...
[wrapper] docker exit code: 1
```

Trinity emite el fasta correctamente pero el helper `get_Trinity_gene_to_trans_map.pl` retorna 1 al final. Bug conocido de Trinity 2.6.6.

**Fix.** Wrapper 16 captura el exit code sin `set -e` y valida por presencia del artefacto (`Trinity_out_dir.Trinity.fasta` no-vacío), no por rc.

```bash
set +e
"${DOCKER_CMD[@]}"
DOCKER_RC=$?
set -e
# ...
if [[ -s "$NATIVE_OUT_HOST" ]]; then
    if [[ "$DOCKER_RC" -ne 0 ]]; then
        echo "[warn] Trinity exited rc=$DOCKER_RC but assembly is present; treating as SUCCESS"
    fi
fi
```

---

## 5. `Trinity --version` no existe en 2.6.6 ➜ pipe con pipefail explota

**Síntoma.** Wrapper falla silenciosamente tras el `docker exit code: 0` sin llegar al `mv`.

**Causa.** La línea que consultaba versión:
```bash
VERSION_STR=$(docker run ... Trinity --version 2>&1 | sed -n '...' | head -1)
```
tiene tres problemas: (a) Trinity 2.6.6 no soporta `--version`, retorna != 0; (b) `head -1` puede cerrar el pipe con SIGPIPE; (c) `pipefail` propaga el fallo → `set -e` mata todo el script.

**Fix.** La versión sale del tag del Docker image (que ya está pinneado):
```bash
VERSION_STR="${DOCKER_IMAGE##*:}"
```

Bonus: ahorra ~30-60s por assembly (×80 = ~1h del DAG).

---

## 6. TransRate ➜ Assembly fasta en `/scratch` no visible (symlink absoluto)

**Síntoma.**
```
[ERROR] Assembly fasta file does not exist: /scratch/trinity.fa
```

**Causa.** El wrapper 19 creaba `${SCRATCH_HOST}/trinity.fa` como **symlink absoluto** apuntando al contigs.fasta host. Dentro del container, ese path host no existe.

**Fix.** `cp` en vez de `ln -s`. Costo: ~30 KB de I/O por assembly.

---

## 7. TransRate ➜ subdir de output no coincide con outputs Snakemake

**Síntoma.** TransRate escribe a `<output>/<query_stem>/{contigs,assemblies}.csv`, pero Snakemake declara los outputs bajo `.../{assembler}/transrate/`. Sin coincidencia.

**Causa.** El stem del assembly (nombre del `.fa` pasado a `--assembly`) determina el subdir emitido. Estaba siendo `${assembler}` (trinity/rnaspades/rnabloom).

**Fix.** Stem hard-coded a la constante `"transrate"` — la identidad del assembler ya se encoded en el parent path.

```bash
STEM="transrate"   # antes: STEM="${snakemake_wildcards[assembler]}"
QUERY_LINK_HOST="${SCRATCH_HOST}/${STEM}.fa"
```

---

## 8. TransRate ➜ `assemblies.csv would be overwritten` tras fallo previo

**Síntoma.**
```
[ERROR] assemblies.csv would be overwritten in /work/.../. please choose a different output directory
```

**Causa.** TransRate escribe `assemblies.csv` **en el `--output` dir directamente** (no en el subdir del stem), y hace un pre-check que aborta si detecta uno preexistente. Snakemake solo limpia sus `output:` declared en el rule; un fallo previo dejaba `assemblies.csv` residual fuera de ese scope.

**Fix.** Wrapper 19 pre-limpia:
```bash
TR_OUTPUT_LEVEL_STRAYS=(
    "${TR_OUTPUT_PARENT_HOST}/assemblies.csv"
    "${TR_OUTPUT_PARENT_HOST}/contigs.csv"
    "${HOST_WORKDIR}/assemblies.csv"
    "${HOST_WORKDIR}/contigs.csv"
)
for stray in "${TR_OUTPUT_LEVEL_STRAYS[@]}"; do
    [[ -e "$stray" ]] && rm -f "$stray"
done
```

Y añade rescate multi-path después del docker (move `assemblies.csv` del `--output` dir o del cwd al lugar canónico).

---

## 9. rnaSPAdes ➜ `scaffolds.fasta` en vez de `transcripts.fasta` en LOSO chico

**Síntoma.**
```
* None of paired reads aligned properly. Please, check orientation of your read pairs.
* Insert size was not estimated for any of the paired libraries
ERROR: rnaSPAdes produced no transcripts.fasta
```

**Causa biológica.** En LOSO folds pequeños (ej. `s1_loso/Fold11_M_superfamily`, con ~10 test seqs), ART produce reads dispersos que no cumplen las expectativas de biblioteca PE de rnaSPAdes. El pipeline degrada a modo genome, emitiendo `scaffolds.fasta` en vez de `transcripts.fasta`. **Es un signal biológico legítimo, no un bug** — el benchmark quiere capturar exactamente estos edge cases.

**Fix.** Wrapper 17 acepta `scaffolds.fasta` como fallback y registra `source_fasta` en el summary:
```bash
for candidate in transcripts.fasta scaffolds.fasta; do
    if [[ -s "${OUTDIR}/${candidate}" ]]; then
        NATIVE_OUT="${OUTDIR}/${candidate}"
        FALLBACK_KIND="$candidate"
        break
    fi
done
```

Para el paper: reportar frecuencia de este failure mode por (assembler × strategy) como observación complementaria — es lo que el LOSO design está diseñado para exponer.

---

## 10. ART emite headers `.../1` `.../2` ➜ `seqkit pair` produce 0 pares → SNAP "unmatched read IDs"

**Síntoma.**
```
[ERROR] Snap found unmatched read IDs in input fastq files
Left  contained read id 'N00932-292/1'
Right contained read id 'N00932-292/2'.
at the same position in the file
```

Y con `sanitize_reads: true` activado inicialmente:
```
[INFO] 0 paired-end reads saved to R1_sana.fq and R2_sana.fq
```

**Causa.** ART emite reads con IDs terminados en `/1` y `/2`:
- R1: `@N00932-292/1`
- R2: `@N00932-292/2`

seqkit pair matchea por **ID completo** por default. Nunca los ve como el mismo par → 0 pares. Sin sanitize, SNAP (dentro de TransRate) también rechaza los pares.

**Fix.** Antes de `seqkit pair`, strip los sufijos con awk (solo toca la línea header de cada record FASTQ):
```bash
awk 'NR%4==1 { sub(/\/[12]$/, "") } { print }' R1.fq > R1_stripped.fq
awk 'NR%4==1 { sub(/\/[12]$/, "") } { print }' R2.fq > R2_stripped.fq
seqkit pair -1 R1_stripped.fq -2 R2_stripped.fq -O paired/
```

`NR%4==1` garantiza que solo se modifica la línea header (línea 1, 5, 9…), nunca la de calidad.

Nota metodológica para el paper: "ART reads carry `/1` `/2` mate suffixes; we strip them before TransRate/SNAP invocation to satisfy the aligner's pairwise-ID constraint, preserving the biological pairing encoded by ART."

---

## Fixes adicionales que no llegaron a bloquear

- **`from __future__` imports en scripts Python cargados por `script:`** — Snakemake prepend el objeto `snakemake` al inicio del módulo, empujando el `__future__` past "beginning of file". Solución: no usar `from __future__ import annotations` en scripts `.py` cargados vía `script:`. Ver [[snakemake_script_gotchas]] en memoria persistente.
- **`pigz` embebe mtime en gzip header** — dos corridas a wall-clock times distintos producen sha256 distintos aunque el payload sea idéntico. Solución: `pigz -n -p 1 -c` (suprime mtime + single-thread para bit-determinismo). Crítico para checksums Zenodo.
- **macOS `zcat` no lee `.gz`** — es el BSD original que solo maneja `.Z`. En scripts bash usar `pigz -dc` o `gunzip -c`. En Python usar `gzip.open`.

---

## Cronología

| Fecha | Evento |
|---|---|
| 2026-07-01 | Ronda 1: config + envs + esqueleto smk + doc (7 archivos escritos) |
| 2026-07-01 | Ronda 2: 7 wrappers escritos, dry-run OK |
| 2026-07-01 | Bug #1 (goseq segfault) — Trinity descartado temporalmente (Plan C) |
| 2026-07-02 | Docker rescue — Trinity y TransRate via imágenes; Plan C revertido |
| 2026-07-10 | Smoke test S0-Fold01 CLOSED (bugs #3-#8 resueltos en iteración de ~30 min) |
| 2026-07-13 | DAG completo iniciado — bugs #9, #10 emergen en folds LOSO/NRI |
| 2026-07-14 | DAG completo CLOSED — 120/120 assemblies PASS |

Total de iteraciones: 6 retries del smoke, 2 retries del DAG completo, 10 fixes definitivos aplicados.
