# archive/2026-06-30/ — Stage 3 (simulation) archival snapshot

Copies of the legacy simulation scripts, preserved before Stage 3 was rewritten
for Snakemake ≥ 9.0. All files here are read-only historical references.

| File | Legacy location | Retirement reason |
|---|---|---|
| `Simulate_rnaseq_v0.sh`      | `1_Simulation_step/Simulate_rnaseq.sh`               | Non-reproducible `${md5sum}_dir` output naming (uses `date +%s%N`); iterates ALL `*.fasta` in the input dir with no strategy awareness; uses single-value `-rs 123` seed for all folds and coverages; hardcoded LUSTRE paths (`/LUSTRE/...`); coverage list drifted historically across three variants (`[5 10]`, `[10..1000]`, `[5..500]`). |
| `Simulate_rnaseq_loso_v0.sh` | `0_Data_selection/0_LOSO_dir/Simulate_rnaseq_loso.sh` | Same non-reproducibility and hardcoded-path issues as above; only difference is a `test_*` prefix filter and a `LOSO_metadata.tsv` sidecar with `train_ref`. Superseded by the unified `simulation_manifest.tsv` schema that spans S0/S1/S3. |
| `Simulate_analysis_v0.md`    | `1_Simulation_step/Simulate_analysis.md`              | Documented the legacy `Step 1` through `Step 6` sequence; superseded by the Snakemake rules module `workflow/rules/03_simulation.smk` and by `docs/guia_ejecucion_etapas_1_2.md` (extended for Etapa 3 in this commit). |
| `Effort_v0.R`                | (working file, not in the repo pre-migration)         | Windows-hardcoded paths (`C:/Users/...`, `//wsl.localhost/...`); assumes a specific coverage-level factor `[10, 20, 50, 100, 200, 500, 700, 1000]`. Reworked as `workflow/scripts/13_plot_titration_curve.R` with Snakemake I/O bindings and CLI-driven coverage levels sourced from `config["simulation"]["titration"]["coverages"]`. |

## Reconciliation with the manuscript in preparation

Cross-check against the manuscript Methods (Gomez-Reyes et al., in prep.) surfaced
4 parameter discrepancies between what the scripts encoded and what the paper
reports. All were resolved in favour of the manuscript on 2026-06-30 (see PR
#stage-3 for the audit table):

| Parameter | Legacy scripts | Manuscript (canonical) | Resolution |
|---|---|---|---|
| Fragment mean (`-m`) | 350 bp | **300 bp** | Manuscript wins |
| Fragment SD  (`-s`) | 200 bp | **50 bp**  | Manuscript wins; `s=200` was unrealistic Illumina PE physics |
| R1 insertion rate (`-ir`) | ART default (9e-5) | **1e-4** | Explicit in `config.yaml` |
| R1 deletion  rate (`-dr`) | ART default (11e-5) | **9e-5** | Explicit in `config.yaml` |
| R2 insertion rate (`-ir2`) | ART default (15e-5) | not specified | Symmetrised to R1 (1e-4) for auditability |
| R2 deletion  rate (`-dr2`) | ART default (23e-5) | not specified | Symmetrised to R1 (9e-5) for auditability |

The Snakemake rewrite pins all six values explicitly in the `art_illumina`
command line, so the emitted reads are immune to future changes in ART default
profiles.

## Related archival entries

See also `archive/2026-06-26/README.md` for the Stage 2 archival snapshot.
