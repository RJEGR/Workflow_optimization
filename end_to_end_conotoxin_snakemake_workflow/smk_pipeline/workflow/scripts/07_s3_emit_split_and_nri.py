#!/usr/bin/env python3
# =============================================================================
# 07_s3_emit_split_and_nri.py
# Stage 2 - Strategy S3: emit paired (train/test) nuc+prot FASTAs and compute
# the exact nearest-reference-identity (NRI) at BOTH nucleotide and protein
# axes for each held-out sequence.
#
# Why both axes?
# Conotoxin mature peptides are hypervariable and synonymous-site saturation
# compresses nucleotide identity into a narrow 70-85% band, losing resolution.
# Protein NRI spans the full 30-100% range cleanly and is the primary axis
# for the Strategy 3 recovery-vs-NRI curves (see STRATEGY_1_AND_3_CONTEXT
# section 3.3).
# =============================================================================
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

snakemake = globals().get("snakemake")  # noqa: F821

nuc_fa_path        = Path(snakemake.input["nuc_fa"])
prot_fa_path       = Path(snakemake.input["prot_fa"])
ref_ids_path       = Path(snakemake.input["ref_ids"])
test_ids_path      = Path(snakemake.input["test_ids"])
cluster_split_path = Path(snakemake.input["cluster_split"])

train_nuc_path  = Path(snakemake.output["train_nuc"])
train_prot_path = Path(snakemake.output["train_prot"])
test_nuc_path   = Path(snakemake.output["test_nuc"])
test_prot_path  = Path(snakemake.output["test_prot"])
nri_nuc_path    = Path(snakemake.output["nri_nuc"])
nri_prot_path   = Path(snakemake.output["nri_prot"])

threads = int(snakemake.threads)
log_path = Path(snakemake.log[0])
log_path.parent.mkdir(parents=True, exist_ok=True)


def read_fasta(p):
    """Return ordered dict {id: sequence}. Headers MUST be Stage-1 clean."""
    records: "dict[str, list[str]]" = {}
    cur = None
    with p.open() as fh:
        for line in fh:
            line = line.rstrip()
            if not line:
                continue
            if line.startswith(">"):
                cur = line[1:].split()[0]
                records[cur] = []
            else:
                if cur is None:
                    raise ValueError(f"Sequence data before any header in {p}")
                records[cur].append(line)
    return {k: "".join(v) for k, v in records.items()}


def write_fasta(records, ids, p):
    p.parent.mkdir(parents=True, exist_ok=True)
    with p.open("w") as fh:
        for i in ids:
            fh.write(f">{i}\n{records[i]}\n")


def run(cmd, log_fh):
    log_fh.write(f"+ {' '.join(map(str, cmd))}\n")
    log_fh.flush()
    subprocess.run(cmd, check=True, stdout=log_fh, stderr=log_fh)


def mmseqs_nri(query_fa, target_fa, is_protein, threads, log_fh):
    """Return dict {query_id: (target_id, fident, alnlen)}.

    BUG-G fix (2026-06-29). The original signature used a `dbtype` int with
    the meaning REVERSED from MMseqs2's convention. The actual MMseqs2 CLI
    encoding (verified against mmseqs 15.6f452 and from the error message of
    `mmseqs search`):

        --dbtype 1       -> Aminoacid (protein)
        --dbtype 2       -> Nucleotide
        --search-type 1  -> amino acid
        --search-type 2  -> translated
        --search-type 3  -> nucleotide
        --search-type 4  -> translated nucleotide backtrace

    We expose an explicit `is_protein` boolean so the call sites read clearly
    and so the dbtype/search-type pairing cannot drift again.

    Sequences with no detectable hit are not in the dict; the caller emits
    NRI = 0 for them ("maximally novel").
    """
    dbtype      = 1 if is_protein else 2
    search_type = "1" if is_protein else "3"
    tmp = Path(tempfile.mkdtemp(prefix="mmseqs_nri_"))
    try:
        q_db, t_db, r_db, work = tmp/"q", tmp/"t", tmp/"r", tmp/"work"
        work.mkdir()
        run(["mmseqs", "createdb", str(query_fa),  str(q_db), "--dbtype", str(dbtype)], log_fh)
        run(["mmseqs", "createdb", str(target_fa), str(t_db), "--dbtype", str(dbtype)], log_fh)
        run([
            "mmseqs", "search", str(q_db), str(t_db), str(r_db), str(work),
            "--search-type", search_type, "-s", "7.5", "--threads", str(threads),
        ], log_fh)
        out = tmp / "res.tsv"
        run([
            "mmseqs", "convertalis", str(q_db), str(t_db), str(r_db), str(out),
            "--format-output", "query,target,fident,alnlen,evalue,bits",
        ], log_fh)
        best = {}
        with out.open() as fh:
            for line in fh:
                q, t, fident, alnlen, ev, bits = line.rstrip("\n").split("\t")
                fident = float(fident)
                alnlen = int(alnlen)
                if q not in best or (fident, alnlen) > (best[q][1], best[q][2]):
                    best[q] = (t, fident, alnlen)
        return best
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def write_nri_table(test_ids, best, cluster_of, threshold, out_path):
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w") as fh:
        fh.write("threshold\ttest_id\tcluster_id\tnearest_ref_id\tnri\taln_len\n")
        for tid in sorted(test_ids):
            cid = cluster_of.get(tid, "NA")
            if tid in best:
                t, fident, alnlen = best[tid]
                fh.write(f"{threshold}\t{tid}\t{cid}\t{t}\t{fident:.4f}\t{alnlen}\n")
            else:
                fh.write(f"{threshold}\t{tid}\t{cid}\tNA\t0.0000\t0\n")


def main():
    threshold = snakemake.wildcards["threshold"]
    with log_path.open("w") as log_fh:
        log_fh.write(f"threshold={threshold} threads={threads}\n")

        nuc_records  = read_fasta(nuc_fa_path)
        prot_records = read_fasta(prot_fa_path)
        assert set(nuc_records.keys()) == set(prot_records.keys()), \
            "nuc/prot FASTA IDs do not match - Stage 1 contract broken"

        ref_ids  = [i for i in ref_ids_path.read_text().splitlines() if i]
        test_ids = [i for i in test_ids_path.read_text().splitlines() if i]

        write_fasta(nuc_records,  ref_ids,  train_nuc_path)
        write_fasta(prot_records, ref_ids,  train_prot_path)
        write_fasta(nuc_records,  test_ids, test_nuc_path)
        write_fasta(prot_records, test_ids, test_prot_path)

        cluster_of = {}
        with cluster_split_path.open() as fh:
            next(fh)
            for line in fh:
                cid, rep, test, size = line.rstrip("\n").split("\t")
                if test != "NA":
                    cluster_of[test] = cid

        log_fh.write(f"n_ref={len(ref_ids)} n_test={len(test_ids)}\n")

        # FIX-D: skip NRI search if EITHER side is empty.
        #   - test_ids == [] occurs at extreme thresholds where every cluster
        #     is a singleton (no member to donate).
        #   - ref_ids  == [] is pathological (would only happen on miniature
        #     test datasets) but must not crash mmseqs createdb with an empty
        #     FASTA. Both cases emit empty NRI tables with just the header so
        #     the downstream join in 08_s3_aggregate_manifest.R stays safe.
        if not test_ids or not ref_ids:
            log_fh.write("skipping NRI: empty ref_ids or test_ids\n")
            write_nri_table([], {}, {}, threshold, nri_nuc_path)
            write_nri_table([], {}, {}, threshold, nri_prot_path)
            return

        best_nuc  = mmseqs_nri(test_nuc_path,  train_nuc_path,  is_protein=False, threads=threads, log_fh=log_fh)
        best_prot = mmseqs_nri(test_prot_path, train_prot_path, is_protein=True,  threads=threads, log_fh=log_fh)

        write_nri_table(test_ids, best_nuc,  cluster_of, threshold, nri_nuc_path)
        write_nri_table(test_ids, best_prot, cluster_of, threshold, nri_prot_path)

        log_fh.write("done\n")


if __name__ == "__main__":
    main()
