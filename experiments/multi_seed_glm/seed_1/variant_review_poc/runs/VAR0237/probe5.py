#!/usr/bin/env python
"""Probe 5: per-read NM cross-tab with hap1 (+1 base) for VAR0237 locus."""
import json, sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr20", 29359345
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0237/probe5_out.json"

result = {}
for samp in ("tumor", "normal"):
    bam = bam_access.open_tumor() if samp == "tumor" else bam_access.open_normal()
    rows = []
    for a in bam.fetch(CHROM, POS0 - 100, POS0 + 10):
        if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
            continue
        if a.query_sequence is None:
            continue
        def base_at(rp):
            for qp, p in a.get_aligned_pairs(matches_only=True):
                if p == rp:
                    bq = a.query_qualities[qp] if a.query_qualities is not None else 0
                    return a.query_sequence[qp].upper(), int(bq)
            return None, None
        b0, _ = base_at(POS0)
        if b0 is None:
            continue
        b1, q1 = base_at(POS0 + 1)
        nm = int(a.get_tag("NM")) if a.has_tag("NM") else None
        rows.append(dict(b0=b0, b1=b1, q1=q1, nm=nm, mapq=int(a.mapping_quality), rev=a.is_reverse))
    bam.close()
    by_b1 = {}
    for b in ("G", "A", None):
        grp = [r for r in rows if r["b1"] == b]
        nms = [r["nm"] for r in grp if r["nm"] is not None]
        by_b1[str(b)] = dict(n=len(grp),
                             nm_med=(sorted(nms)[len(nms)//2] if nms else None),
                             nm_mean=(round(sum(nms)/len(nms), 2) if nms else None),
                             nm_hist=dict(collections.Counter(nms)),
                             mapq_med=(sorted(r["mapq"] for r in grp)[len(grp)//2] if grp else None),
                             mapqs=sorted(r["mapq"] for r in grp),
                             rev=sum(1 for r in grp if r["rev"]), fwd=sum(1 for r in grp if not r["rev"]),
                             b0=dict(collections.Counter(r["b0"] for r in grp)))
    # NM of alt reads vs ref reads (b0)
    by_b0 = {}
    for b in ("G", "T"):
        grp = [r for r in rows if r["b0"] == b]
        nms = [r["nm"] for r in grp if r["nm"] is not None]
        by_b0[b] = dict(n=len(grp), nm_hist=dict(collections.Counter(nms)),
                        mapqs=sorted(r["mapq"] for r in grp),
                        b1=dict(collections.Counter(r["b1"] for r in grp)))
    result[samp] = dict(by_b1=by_b1, by_b0=by_b0, n_reads=len(rows))

with open(OUT, "w") as fh:
    json.dump(result, fh, indent=1)
print(json.dumps(result, indent=1))