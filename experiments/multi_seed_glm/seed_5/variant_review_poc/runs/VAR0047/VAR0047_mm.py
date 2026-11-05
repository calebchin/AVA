#!/usr/bin/env python
"""Mismatch position detail for alt reads within +/-30bp (my copy)."""
import sys
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS0, REF, ALT = "chr8", 70554019 - 1, "A", "T"

bt = bam_access.open_tumor()
reads = {}   # qname -> {pos: base}
for col in bt.pileup(CHROM, POS0-30, POS0+31, truncate=False, stepper="nofilter",
                     max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    p = col.reference_pos
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        if pr.query_position is None or aln.query_sequence is None:
            continue
        reads.setdefault(aln.query_name, {})[p] = aln.query_sequence[pr.query_position].upper()
bt.close()

cons = {}
for p in range(POS0-30, POS0+31):
    c = Counter()
    for qn, d in reads.items():
        if p in d:
            c[d[p]] += 1
    cons[p] = c.most_common(1)[0][0]

alts = {qn: d for qn, d in reads.items() if d.get(POS0) == ALT}
refr = {qn: d for qn, d in reads.items() if d.get(POS0) == REF}
print("ALT reads mismatch detail:")
for qn, d in alts.items():
    mm = [(p-POS0, d[p], cons[p]) for p in sorted(d)
          if p != POS0 and POS0-30 <= p <= POS0+30 and d[p] != cons[p]]
    print(f"  {qn[-20:]} start={min(p for p in d)}-… mismatches@relpos(base/ref): {mm}")
print("REF reads with any mismatch:")
for qn, d in refr.items():
    mm = [(p-POS0, d[p], cons[p]) for p in sorted(d)
          if p != POS0 and POS0-30 <= p <= POS0+30 and d[p] != cons[p]]
    if mm:
        print(f"  {qn[-20:]} mismatches: {mm}")
# alt T at neighbouring positions in any read (poly-T slippage check)
nearT = Counter()
for qn, d in reads.items():
    for p, b in d.items():
        if b == "T" and p != POS0 and cons[p] != "T":
            nearT[p-POS0] += 1
print("spurious-T counts by relpos (cons !=T):", dict(sorted(nearT.items())))