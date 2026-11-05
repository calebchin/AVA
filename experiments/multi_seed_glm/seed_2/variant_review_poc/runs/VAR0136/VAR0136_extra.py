#!/usr/bin/env python
"""VAR0136 supplementary read-level views. Read-only; uses bam_access helper."""
import json, os, sys, statistics as st
import collections
SCRIPTS_DIR = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS_DIR)
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr10", 1363721, "G", "A"
POS0 = POS1 - 1

out = {}

def nm_of(aln):
    try:
        return int(aln.get_tag("NM"))
    except KeyError:
        return None

for sample in ("tumor", "normal"):
    bam = bam_access.open_tumor() if sample == "tumor" else bam_access.open_normal()
    # ---- 1. ref-read NM background + per-read mismatch detail at site ----
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = aln.query_sequence[qpos].upper() if (qpos is not None and aln.query_sequence) else None
            bq = int(aln.query_qualities[qpos]) if (qpos is not None and aln.query_qualities is not None) else None
            rows.append(dict(base=base, bq=bq, mapq=int(aln.mapping_quality),
                             rev=bool(aln.is_reverse), nm=nm_of(aln),
                             dup=bool(aln.is_duplicate),
                             start=int(aln.reference_start),
                             qname=aln.query_name))
    prim = [r for r in rows if r["base"] is not None and not r["dup"]]
    ref_nm = [r["nm"] for r in prim if r["base"] == REF and r["nm"] is not None]
    out[sample] = dict(
        ref_nm_hist=dict(collections.Counter(ref_nm)),
        ref_nm_median=float(st.median(ref_nm)) if ref_nm else None,
        alt_reads=[r for r in prim if r["base"] == ALT],
        all_reads_n=len(rows),
    )
    bam.close()

# alt read names / starts for tumor, to judge duplicate relation
t_alt = out["tumor"]["alt_reads"]
qnames = [r["qname"] for r in t_alt]
out["tumor"]["alt_qnames"] = qnames
out["tumor"]["alt_starts"] = sorted(r["start"] for r in t_alt)
dup_names = set(qnames) if len(set(qnames)) < len(qnames) else None
out["tumor"]["alt_read_name_dup"] = bool(dup_names)

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0136/extra_views.json", "w") as fh:
    json.dump(out, fh, indent=2, default=str)

print("TUMOR ref NM hist:", out["tumor"]["ref_nm_hist"])
print("NORMAL ref NM hist:", out["normal"]["ref_nm_hist"])
print("TUMOR alt reads:")
for r in t_alt:
    print("  ", r)
print("alt read-name duplicate pair:", out["tumor"]["alt_read_name_dup"])