#!/usr/bin/env python
"""Follow-up stats for VAR0218."""
import os, sys, json
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr1", 17845756
POS0 = POS1 - 1

def sample_stats(bam, tag, out):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            qp = pr.query_position
            if qp is None or a.query_sequence is None:
                continue
            try:
                nm = int(a.get_tag("NM"))
            except KeyError:
                nm = None
            rows.append(dict(base=a.query_sequence[qp].upper(),
                             rev=bool(a.is_reverse), r1=bool(a.is_read1), r2=bool(a.is_read2),
                             dup=bool(a.is_duplicate), qlen=a.query_length, qpos=qp,
                             start=int(a.reference_start), nm=nm))
    prim = [r for r in rows if not (r["dup"])]
    by_cat = {}
    for r in prim:
        key = f"{'+/' if not r['rev'] else '-/'}{'r1' if r['r1'] else 'r2'}"
        d = by_cat.setdefault(key, dict(n=0, alt=0, nm_ge4=0, nms=[]))
        d["n"] += 1
        if r["base"] == "G":
            d["alt"] += 1
        if r["nm"] is not None:
            d["nms"].append(r["nm"])
            if r["nm"] >= 4:
                d["nm_ge4"] += 1
    for k, d in by_cat.items():
        d["nm_mean"] = round(sum(d["nms"]) / len(d["nms"]), 2) if d["nms"] else None
        del d["nms"]
    qlens = sorted(set(r["qlen"] for r in prim))
    out[tag] = {"primary_non-dup": len(prim),
                "strand_x_read": by_cat,
                "qlens_present": qlens[:20],
                "alt_qnames": [(r["start"], r["rev"], 'r1' if r['r1'] else 'r2', r["nm"]) for r in prim if r["base"] == "G"]}

out = {}
tn = bam_access.open_tumor()
sample_stats(tn, "tumor", out)
tn.close()
nb = bam_access.open_normal()
sample_stats(nb, "normal", out)
nb.close()

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence_ext2.json"), "w") as fh:
    json.dump(out, fh, indent=2)
print(json.dumps(out, indent=2))