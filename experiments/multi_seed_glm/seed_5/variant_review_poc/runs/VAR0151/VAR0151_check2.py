#!/usr/bin/env python
"""Check actual read bases/BQ at 4536760-4536768 for alt vs ref reads (tumor)."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

ALT_NAMES = {"K00139:315:HKKFGBBXX:1:2116:9993:16699", "K00139:315:HKKFGBBXX:3:1207:30110:23766", "K00139:315:HKKFGBBXX:3:2113:7435:15926"}
TARGETS = [4536760, 4536761, 4536762, 4536763, 4536764, 4536765, 4536766, 4536768]

t = bam_access.open_tumor()
from collections import defaultdict
counts = defaultdict(lambda: defaultdict(int))  # refpos -> readbase -> n (primary nondup)
alt_detail = []
for aln in t.fetch("chr20", 4536755, 4536771):
    if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
        continue
    seq, quals = aln.query_sequence, aln.query_qualities
    if seq is None:
        continue
    qp_by_rp = {}
    for qp, rp in aln.get_aligned_pairs():
        if qp is not None and rp is not None:
            qp_by_rp[rp] = qp
    if aln.query_name in ALT_NAMES:
        row = dict(name=aln.query_name, rev=aln.is_reverse, start=int(aln.reference_start),
                   bases={p: (seq[qp_by_rp[p]].upper(), int(quals[qp_by_rp[p]])) for p in TARGETS if p in qp_by_rp})
        alt_detail.append(row)
    for p in TARGETS:
        if p in qp_by_rp:
            counts[p][seq[qp_by_rp[p]].upper()] += 1
t.close()

print("per-ref-pos base counts over tumor primary reads:")
for p in TARGETS:
    print(p, dict(counts[p]))
print("\nalt read bases/BQ at targets:")
for row in alt_detail:
    print(row)