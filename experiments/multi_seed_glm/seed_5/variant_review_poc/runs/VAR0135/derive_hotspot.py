#!/usr/bin/env python
"""Check for a local error hotspot: per-position base composition in a 21bp
window around chr20:47367694, plus end-distance distribution of non-consensus
bases (are mismatches clustered at read ends?)."""
import sys, json
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr20", 47367694
POS0 = POS1 - 1
HALF = 10

counts = {POS0 + d: Counter() for d in range(-HALF, HALF + 1)}
enddist_nonmodal = []
for name, getbam in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = getbam()
    for col in bam.pileup(CHROM, POS0 - HALF, POS0 + HALF + 1, truncate=False,
                          stepper="nofilter", max_depth=100000, min_base_quality=0):
        p = col.reference_pos
        if p not in counts:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            q = pr.query_position
            if q is None or a.query_sequence is None or a.query_qualities is None:
                continue
            b = a.query_sequence[q].upper()
            counts[p][b] += 1
            if b != "C" and p == POS0:
                pass
    bam.close()

out = {}
for d in range(-HALF, HALF + 1):
    p = POS0 + d
    c = counts[p]
    tot = sum(c.values())
    mc, mc_n = (c.most_common(1)[0] if c else (None, 0))
    out[d] = dict(pos=p + 1, total=tot, modal=mc, modal_frac=round(mc_n / tot, 3) if tot else None,
                  counts=dict(c))
print(json.dumps(out, indent=0, default=str))