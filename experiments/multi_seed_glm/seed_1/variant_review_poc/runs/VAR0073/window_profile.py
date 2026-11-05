#!/usr/bin/env python
"""Follow-up analysis: per-position mismatch profile in +/-30bp window, both samples,
plus per-read mismatch positions via MD tags when present."""
import os, sys, json
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr15", 70449440
pos0 = POS1 - 1
HALF = 30
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0073/window_profile.json"
res = {}

for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    # consensus per position
    cov = {}
    for col in bam.pileup(CHROM, pos0 - HALF, pos0 + HALF + 1, truncate=True,
                          stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        b = {}
        for pr in col.pileups:
            a = pr.alignment
            if pr.query_position is None or a.query_sequence is None:
                continue
            if a.is_duplicate or a.is_secondary or a.is_supplementary:
                continue
            x = a.query_sequence[pr.query_position].upper()
            bq = int(a.query_qualities[pr.query_position]) if a.query_qualities is not None else None
            b[x] = b.get(x, [])
            b[x].append(bq)
        cov[p] = b
    mism = []
    for p in sorted(cov):
        bases = cov[p]
        if not bases:
            continue
        total = sum(len(v) for v in bases.values())
        cons = max(bases, key=lambda k: len(bases[k]))
        for x, v in bases.items():
            if x != cons:
                mism.append(dict(offset=p - pos0, cons=cons, non=x, count=len(v),
                                 frac=round(len(v) / total, 4),
                                 bq_mean=round(sum(v) / len(v), 1),
                                 bq_min=min(v), bq_max=max(v)))
    # mismatch rate at the 4 consensus bases near locus
    mism.sort(key=lambda d: -d["frac"])
    res[label] = {"windows": mism[:60], "locus_consensus": cov[pos0]}
    bam.close()

with open(OUT, "w") as fh:
    json.dump(res, fh, indent=2)

for label in ("tumor", "normal"):
    print(f"== {label} locus pileup:", json.dumps(res[label]["locus_consensus"]))
    print(f"   top mismatched window positions (offset, cons>non, n, frac, bqMean):")
    for m in res[label]["windows"][:25]:
        print(f"     {m['offset']:+d} {m['cons']}>{m['non']} n={m['count']} frac={m['frac']} bqMean={m['bq_mean']} bqMin={m['bq_min']}")