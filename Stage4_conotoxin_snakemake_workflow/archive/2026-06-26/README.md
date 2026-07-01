# archive/2026-06-26/

Three scripts retired during the Stage 2 closure (Agent 2). They are kept here for historical context and bug-archaeology; they MUST NOT be sourced or executed by the live workflow.

| File | Reason for retirement | Replaced by |
|---|---|---|
| `LOSO_calculate_metrics.R` | WIP v0. `read_contigs()` returns prematurely; `count_false()` callable without args; refs `opt$sim_dir` with no optparse setup — effectively dead code. | `LOSO_metrics_core.R` (Stage 5 framework, to be staged by Agent 5) |
| `LOSO_aggregate.R` (v1) | Redefines `read_csv` locally → infinite recursion if called; `summarise_assembly()` exits before computing; `precision_est` ignores the coverage threshold; `setwd()` overrides the CLI. | `LOSO_aggregate_v2.R` |
| `Run_LOSO_pipeline.sh` | Duplicates the BLAST leakage logic that lives in `Train_LOSO_pipeline.sh`; relies on `ls -td *_loso_dir \| head -1` making the run non-reproducible. | Production uses the step-by-step order with `Train_LOSO_pipeline.sh` as the leakage-check; see CONTRIBUTING.md "Stage-5 production order" (to be added by Agent 5). |

If you need to reproduce a historical run that used any of these scripts, do so from this directory **in isolation**, never from the live `workflow/`.

Decision recorded: 2026-06-26.
