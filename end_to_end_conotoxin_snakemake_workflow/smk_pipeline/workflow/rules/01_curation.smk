# =============================================================================
# 01_curation.smk  -  Stage 1: ConoServer curation
# Owner: Agent 1 (Data Curation & FAIR)
# Snakemake >= 9.0
# =============================================================================
# Pipeline:
#   download_conoserver  ->  parse_conoserver_xml  ->  filter_records
#                                                  ->  emit_paired_fasta
#
# Contract delivered to Stage 2:
#   results/01_curation/{version}/curated_nuc.fasta    (DNA, FASTA)
#   results/01_curation/{version}/curated_prot.fasta   (AA,  FASTA, same N, same IDs)
#   results/01_curation/{version}/curated_metadata.tsv (sidecar keyed by 'hits')
#   results/01_curation/{version}/header_invariants.txt
#   results/01_curation/{version}/filter_report.tsv
# =============================================================================

# ---- 1.1  Reproducible, versioned download (with local fallback) -----------
# If config["conoserver"]["local_source"] is set AND the file exists, the rule
# stages it (gzipping on the fly if it's plain XML) instead of going to the
# network. Otherwise it curls the upstream URL and pins the sha256.
rule download_conoserver:
    output:
        xml_gz = "resources/conoserver/{version}/conoserver_nucleic.xml.gz",
        sha256 = "resources/conoserver/{version}/conoserver_nucleic.xml.gz.sha256",
    params:
        url          = config["conoserver"]["url"],
        expected     = config["conoserver"].get("expected_sha256", ""),
        local_source = config["conoserver"].get("local_source", ""),
    log:
        "logs/01_curation/{version}/download.log",
    threads: 1
    conda:
        "../envs/curation.yaml"
    shell:
        r"""
        set -euo pipefail
        mkdir -p $(dirname {output.xml_gz})
        : > {log}

        src="{params.local_source}"
        if [ -n "$src" ] && [ -e "$src" ]; then
            echo "[$(date -Is)] Using local source: $src" >> {log}
            case "$src" in
                *.gz)  cp "$src" {output.xml_gz} ;;
                *)     gzip -c "$src" > {output.xml_gz} ;;
            esac
        else
            echo "[$(date -Is)] Downloading {params.url}" >> {log}
            curl -fsSL --retry 3 "{params.url}" -o {output.xml_gz} 2>> {log}
        fi

        # macOS uses 'shasum -a 256', Linux uses 'sha256sum'. Pick whichever exists.
        if command -v sha256sum >/dev/null 2>&1; then
            sha256sum {output.xml_gz} > {output.sha256}
        else
            shasum -a 256 {output.xml_gz} > {output.sha256}
        fi

        actual=$(awk '{{print $1}}' {output.sha256})
        echo "[$(date -Is)] sha256=$actual" >> {log}
        if [ -n "{params.expected}" ] && [ "$actual" != "{params.expected}" ]; then
            echo "ERROR: sha256 mismatch (got $actual, expected {params.expected})" >> {log}
            exit 2
        fi
        """

# ---- 1.2  XML -> tidy TSV (no filtering, no recoding) ----------------------
rule parse_conoserver_xml:
    input:
        xml_gz = "resources/conoserver/{version}/conoserver_nucleic.xml.gz",
    output:
        raw_tsv  = "results/01_curation/{version}/conoserver_raw.tsv",
        manifest = "results/01_curation/{version}/parse_manifest.json",
    log:
        "logs/01_curation/{version}/parse.log",
    threads: 2
    resources:
        mem_mb = 2000,
    conda:
        "../envs/curation.yaml"
    script:
        "../scripts/01_parse_conoserver_xml.R"

# ---- 1.3  Apply the four confirmed filters ---------------------------------
rule filter_records:
    input:
        raw_tsv = "results/01_curation/{version}/conoserver_raw.tsv",
    output:
        filtered_tsv  = "results/01_curation/{version}/conoserver_filtered.tsv",
        filter_report = "results/01_curation/{version}/filter_report.tsv",
    params:
        min_nuc_len       = config["filters"]["min_nucleotide_length"],
        require_M_start   = config["filters"]["require_methionine_start"],
        drop_patent       = config["filters"]["drop_patent_records"],
        forbid_ambiguous  = config["filters"]["forbid_ambiguous_bases"],
    log:
        "logs/01_curation/{version}/filter.log",
    threads: 1
    resources:
        mem_mb = 1500,
    conda:
        "../envs/curation.yaml"
    script:
        "../scripts/02_filter_records.R"

# ---- 1.4  Paired FASTA (nuc + prot) with joint dedup -----------------------
rule emit_paired_fasta:
    input:
        filtered_tsv = "results/01_curation/{version}/conoserver_filtered.tsv",
    output:
        nuc_fa     = "results/01_curation/{version}/curated_nuc.fasta",
        prot_fa    = "results/01_curation/{version}/curated_prot.fasta",
        meta_tsv   = "results/01_curation/{version}/curated_metadata.tsv",
        invariants = "results/01_curation/{version}/header_invariants.txt",
    log:
        "logs/01_curation/{version}/emit_paired_fasta.log",
    threads: 1
    resources:
        mem_mb = 1500,
    conda:
        "../envs/curation.yaml"
    script:
        "../scripts/03_emit_paired_fasta.R"
