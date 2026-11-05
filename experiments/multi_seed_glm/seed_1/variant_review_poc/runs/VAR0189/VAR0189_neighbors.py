#!/usr/bin/env python
"""Custom context check: pileup at neighboring mismatch sites seen on alt reads."""
import os, sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

SITES = [(10259681, "G", "C"), (10259769, "C", "T"), (10259793, "C", "T")]

def pileup(bam, pos1, ref, alt):
    pos0 = pos1 - 1
    cnt = dict(base={}, strand={}, bq=[], mapq=[])
    for col in bam.pileup("chr12", pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            q = pr.query_position
            if q is None or a.query_sequence is None:
                continue
            b = a.query_sequence[q].upper()
            cnt["base"][b] = cnt["base"].get(b, 0) + 1
            key = ("alt" if b == alt else "ref" if b == ref else "oth") + ("_f" if not a.is_reverse else "_r")
            cnt["strand"][key] = cnt["strand"].get(key, 0) + 1
            if b == alt:
                cnt["bq"].append(int(a.query_qualities[q]) if a.query_qualities else None)
                cnt["mapq"].append(int(a.mapping_quality))
    return cnt

out = {}
for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    out[label] = {}
    for pos, r, a in SITES:
        c = pileup(bam, pos, r, a)
        out[label][f"{pos}_{r}>{a}"] = c
    bam.close()

path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence_neighbors.json")
with open(path, "w") as f:
    json.dump(out, f, indent=1)
print(json.dumps(out, indent=1))