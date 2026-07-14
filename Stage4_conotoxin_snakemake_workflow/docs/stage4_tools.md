# Stage 4 — De Novo Assembly & TransRate Scoring: Tools & Installation

Stage 4 depends on four Bioconda-hosted tools. All are installed automatically
by Snakemake when the workflow is invoked with `--use-conda`; there is no
manual `conda install` step for end-users. This document exists to make each
tool's provenance, license, and behaviour auditable, and to explain what
Snakemake will do on first invocation.

## Tools

| Tool | Purpose | Deployment | Upstream | Install |
|---|---|---|---|---|
| Trinity | De novo transcriptome assembler; overlap-layout-consensus + de Bruijn hybrid | **Docker** `biocontainers/trinityrnaseq:v2.6.6dfsg-6-deb_cv1` | [github.com/trinityrnaseq/trinityrnaseq](https://github.com/trinityrnaseq/trinityrnaseq) | `docker pull --platform linux/amd64 biocontainers/trinityrnaseq:v2.6.6dfsg-6-deb_cv1` |
| rnaSPAdes | De novo RNA-seq assembler; de Bruijn (part of the SPAdes toolkit) | Conda `spades>=3.15` | [github.com/ablab/spades](https://github.com/ablab/spades) | `conda install bioconda::spades` |
| RNA-Bloom | Lightweight Bloom-filter based transcriptome assembler | Conda `rnabloom>=2.0` | [github.com/BirolLab/RNA-Bloom](https://github.com/BirolLab/RNA-Bloom) | `conda install -c bioconda rnabloom` |
| TransRate | Assembly quality scoring (reference-based + read-based metrics) | **Docker** `arnaudmeng/transrate:1.0.3` | [github.com/arnaudmeng/transrate](https://github.com/arnaudmeng/transrate) — arnaudmeng fork of the Smith-Unna 2016 original | `docker pull --platform linux/amd64 arnaudmeng/transrate:1.0.3` |

### Why the arnaudmeng fork of TransRate, and via Docker?

The upstream Smith-Unna TransRate (`hibberdlab/transrate`) has been unmaintained
since 2018. Its Bioconda listing depends on Ruby 2.2, which no longer solves in
modern conda channels — Bioconda dropped the package entirely on 2026-07 (the
solver raises `PackagesNotFoundError: transrate`).

The `arnaudmeng/transrate` fork keeps the algorithm and CLI identical while
modernising the runtime, and is distributed as a Docker image on Docker Hub.
Command lines and output-file schema are fully backward compatible with the
original — including `contigs.csv`, `assemblies.csv`, and the `*.blast`
reference alignment used by Stage 5's leakage-check.

**Prerequisite: Docker Desktop running on the host.** On Apple Silicon (M4)
the wrapper `19_transrate_score.sh` passes `--platform linux/amd64` to force
x86_64 emulation (Docker Desktop handles this transparently via Rosetta 2 /
QEMU). Configure image + platform in `config.yaml`:

```yaml
assembly:
  transrate:
    docker_image:    "arnaudmeng/transrate:latest"
    docker_platform: "linux/amd64"
```

**Pre-warm the image once:**

```bash
docker pull --platform linux/amd64 arnaudmeng/transrate:latest
docker run --rm --platform linux/amd64 arnaudmeng/transrate:latest transrate --help
```

**Path model inside the container** (used by `19_transrate_score.sh`):

- `$PWD` (host workdir) → `/work` inside container
- scratch tmpdir (host) → `/scratch` inside container
- `docker run` is invoked with `-u $(id -u):$(id -g)` so emitted files land
  under the invoking user, not root, on the host filesystem.

## What Snakemake does on first invocation

The `--use-conda` flag makes Snakemake introspect each rule's `conda:` field
and behave as follows:

1. Compute a stable hash of the env YAML (`workflow/envs/assembly_*.yaml` or
   `workflow/envs/transrate.yaml`).
2. Check whether `.snakemake/conda/<hash>_/` already exists on disk.
3. If it exists, **reuse** it (nothing is downloaded or built).
4. If it does not exist, invoke `conda env create -f <env.yaml> -p <path>` to
   materialise it. On success the env persists for future runs.

There is no separate "install step" for the user — running the pipeline is
sufficient. To pre-warm all envs without executing any rule:

```bash
snakemake --use-conda --conda-create-envs-only -s workflow/Snakefile stage4
```

The initial solve of the four Stage-4 envs takes ~10-15 minutes on a M4 with a
warm conda cache (all four envs solve together at ~2-4 GB combined disk).

## Apple Silicon (M4) notes

Native `osx-arm64` support in Bioconda for these tools (verified 2026-07-01):

| Tool | osx-arm64 native | Fallback |
|---|:---:|---|
| Trinity   | No  | Rosetta 2 (`CONDA_SUBDIR=osx-64` at env create) |
| SPAdes    | No  | Rosetta 2 |
| RNA-Bloom | Yes (noarch Java) | — |
| TransRate | No (bundles x86_64 SNAP) | Rosetta 2 |

If your Mac has never emulated x86_64 before, install Rosetta once:

```bash
softwareupdate --install-rosetta --agree-to-license
```

Then override the subdir either per-run:

```bash
CONDA_SUBDIR=osx-64 snakemake --use-conda --cores 4 -s workflow/Snakefile stage4
```

or persistently for the whole conda installation:

```bash
conda config --env --set subdir osx-64
```

Rosetta overhead is small during assembly (Trinity is I/O and Java-bound, not
SIMD) and negligible for TransRate (also mostly wall-clock waiting on SNAP).

## Recording exact versions

After the first successful `stage4` run, capture the resolved versions for the
paper's reproducibility section:

```bash
for env in assembly_trinity assembly_rnaspades assembly_rnabloom transrate; do
    p=$(ls -d .snakemake/conda/*_${env}* 2>/dev/null | head -1)
    [[ -z "$p" ]] && continue
    echo "=== $env ==="
    conda list -p "$p" | grep -E '^(trinity|spades|rnabloom|transrate|openjdk|seqkit|pigz) '
done > resources/versions/stage4_env_lock.txt
```

Commit `resources/versions/stage4_env_lock.txt` alongside the release. Any
future contributor can then recreate the same versions with
`conda env create -f workflow/envs/*.yaml`.

## Command lines applied (from `config.yaml` and `workflow/rules/04_assembly.smk`)

**Trinity** (`workflow/scripts/15_run_trinity.sh`):

```bash
Trinity --seqType fq \
        --left  <R1.fq.gz> --right <R2.fq.gz> \
        --max_memory <config.assembly.assemblers.trinity.max_memory_gb>G \
        --CPU <config.assembly.assemblers.trinity.threads> \
        --no_normalize_reads \
        --output  <OUTDIR>/Trinity_out_dir \
        --full_cleanup
```

**rnaSPAdes** (`workflow/scripts/16_run_rnaspades.sh`):

```bash
rnaspades.py -1 <R1.fq.gz> -2 <R2.fq.gz> \
             -o <OUTDIR> \
             -t <config.assembly.assemblers.rnaspades.threads> \
             -m <config.assembly.assemblers.rnaspades.max_memory_gb>
```

**RNA-Bloom** (`workflow/scripts/17_run_rnabloom.sh`):

```bash
rnabloom -l <R1.fq.gz> -r <R2.fq.gz> \
         -t <config.assembly.assemblers.rnabloom.threads> \
         -mem <config.assembly.assemblers.rnabloom.max_memory_gb> \
         -outdir <OUTDIR>
```

**TransRate** in mode `both` (`workflow/scripts/18_transrate_score.sh`):

```bash
transrate --assembly  <contigs.fasta> \
          --reference <test_nuc.fasta> \
          --left <R1.fq.gz> --right <R2.fq.gz> \
          --output    <transrate_dir> \
          --threads   <config.assembly.transrate.threads>
```

## Licensing summary (for the paper's Data Availability statement)

| Tool | License | Citation |
|---|---|---|
| Trinity | BSD-3-Clause | Grabherr et al., *Nat. Biotechnol.* 2011 |
| SPAdes / rnaSPAdes | GPL-2.0 | Bushmanova et al., *GigaScience* 2019 |
| RNA-Bloom | GPL-3.0 | Nip et al., *Genome Res.* 2020 |
| TransRate (arnaudmeng fork) | MIT (inherited from Smith-Unna) | Smith-Unna et al., *Genome Res.* 2016 |

All four are open source and redistributable; the ConotoxinBenchmark repository
itself is MIT, matching TransRate's terms and keeping the outermost workflow
license compatible with each dependency.
