# Pull Request

## What does this PR change?

<!-- One concise paragraph. Reference the Issue: closes #NNN -->

## Affected stage(s)

- [ ] stage:01-curation
- [ ] stage:02-sampling
- [ ] stage:03-simulation
- [ ] stage:04-assembly
- [ ] stage:05-accuracy
- [ ] stage:06-analysis
- [ ] cross-cutting (CI, docs, governance)

## Reproducibility checklist

- [ ] All new parameters live in `config/config.yaml`, not in scripts.
- [ ] No hardcoded absolute paths.
- [ ] `snakemake -n --configfile config/config.yaml` still succeeds.
- [ ] CI is green (lint + Stage 1 miniset test, when applicable).
- [ ] If touching Stage 1 invariants: `header_invariants.txt` still asserts TRUE everywhere.

## Documentation

- [ ] README updated if the user-facing CLI changed.
- [ ] CHANGELOG entry added (when project switches to versioned releases).
