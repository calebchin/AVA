#!/usr/bin/env python
"""Print consensus sequence context +/-20bp around chr11:64774081 (tumor pileup)."""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

POS0 = 64774080
cons = {}
for col in bam_access.open_tumor().pileup(
        "chr11", POS0 - 25, POS0 + 26, stepper="nofilter", max_depth=1_000_000,
        min_base_quality=0, ignore_overlaps=False):
    cnt = collections.Counter()
    for pr in col.pileups:
        q = pr.query_position
        if q is None or pr.alignment.is_secondary or pr.alignment.is_supplementary \
           or pr.alignment.is_duplicate:
            continue
        cnt[pr.alignment.query_sequence[q].upper()] += 1
    cons[col.reference_pos] = (cnt.most_common(1)[0][0] if cnt else ".")

lo = POS0 - 20
seq = "".join(cons.get(p, ".") for p in range(lo, POS0 + 21))
mark = "".join("^" if p == POS0 else ("*" if p == POS0 - 1 else " ")
               for p in range(lo, POS0 + 21))
print("context:", seq)
print("        ", mark, " (^=A>T site, *=adjacent T>C)")
print("consensus at site:", cons.get(POS0), "at pos-1:", cons.get(POS0 - 1))