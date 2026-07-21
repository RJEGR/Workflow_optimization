#!/usr/bin/env python3
# =============================================================================
# 06_s3_pick_held_out.py
# Stage 2 - Strategy S3: deterministic held-out member picker.
#
# For each multi-member cluster: representative + (size-1) other members go
# to the reference set; ONE randomly chosen non-rep member is pulled out as
# the held-out test sequence. Singletons stay in reference (cannot donate a
# test seq).
#
# Seed is perturbed per threshold so different thresholds draw independent
# held-out members (matches the legacy cluster_toxins_mmseqs.sh behaviour).
# =============================================================================
import collections
import random
import sys
from pathlib import Path

snakemake = globals().get("snakemake")  # noqa: F821  (injected by Snakemake)

clu_tsv_path       = Path(snakemake.input["clu_tsv"])
ref_ids_path       = Path(snakemake.output["ref_ids"])
test_ids_path      = Path(snakemake.output["test_ids"])
cluster_split_path = Path(snakemake.output["cluster_split"])
log_path           = Path(snakemake.log[0])
seed_base          = int(snakemake.params["seed"])
threshold_str      = str(snakemake.wildcards["threshold"])

log_path.parent.mkdir(parents=True, exist_ok=True)
log = log_path.open("w")

# Threshold-specific but reproducible seed
threshold_int = int(round(float(threshold_str) * 100))
rnd = random.Random(seed_base + threshold_int)
log.write(f"effective_seed={seed_base + threshold_int}\n")

clusters: "collections.OrderedDict[str, list[str]]" = collections.OrderedDict()
with clu_tsv_path.open() as fh:
    for line in fh:
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 2:
            continue
        rep, member = parts[0], parts[1]
        clusters.setdefault(rep, []).append(member)

ref_ids: list[str] = []
test_ids: list[str] = []

cluster_split_path.parent.mkdir(parents=True, exist_ok=True)
with cluster_split_path.open("w") as mh:
    mh.write("cluster_id\trep_id\ttest_id\tcluster_size\n")
    for rep, members in clusters.items():
        non_rep = [m for m in members if m != rep]
        if non_rep:
            chosen = rnd.choice(non_rep)
            test_ids.append(chosen)
            ref_ids.extend(m for m in members if m != chosen)
            mh.write(f"{rep}\t{rep}\t{chosen}\t{len(members)}\n")
        else:
            ref_ids.extend(members)
            mh.write(f"{rep}\t{rep}\tNA\t{len(members)}\n")

ref_ids = sorted(set(ref_ids))
test_ids = sorted(set(test_ids))

ref_ids_path.write_text("\n".join(ref_ids) + ("\n" if ref_ids else ""))
test_ids_path.write_text("\n".join(test_ids) + ("\n" if test_ids else ""))

log.write(
    f"n_clusters={len(clusters)} "
    f"n_ref={len(ref_ids)} n_test={len(test_ids)}\n"
)
log.close()
