#!/usr/bin/env python
"""Cross-tab per-read bases at 10259769 (candidate) x 10259793 (germline het)."""
import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

P1, P2 = 10259769 - 1, 10259793 - 1

def crosstab(bam):
    tab = {}
    for col in bam.pileup("chr12", min(P1, P2), max(P1, P2) + 1, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        p = col.reference_pos
        if p not in (P1, P2):
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            q = pr.query_position
            if q is None or a.query_sequence is None:
                continue
            b = a.query_sequence[q].upper()
            key = a.query_name + "|" + str(a.reference_start)
            d = tab.setdefault(key, {})
            if b != "N":
                # keep first observation; overlap-reconciled reads
                d.setdefault(p, b)
    ct = {}
    for key, d in tab.items():
        if P1 in d and P2 in d:
            k = d[P1] + "/" + d[P2]
            ct[k] = ct.get(k, 0) + 1
    return ct

out = {}
for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    out[label] = crosstab(bam)
    bam.close()

print(json.dumps(out, indent=1))