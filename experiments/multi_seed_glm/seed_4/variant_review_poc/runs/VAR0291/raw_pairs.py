#!/usr/bin/env python
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr6", 64138234
QNAME = "K00139:315:HKKFGBBXX:3:2225:16062:37233"

bam = bam_access.open_tumor()
for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0):
    if col.reference_pos != POS0:
        continue
    for pr in col.pileups:
        a = pr.alignment
        if a.query_name != QNAME:
            continue
        for rp, qp, base in a.get_aligned_pairs(with_seq=True):
            if rp is None or qp is None:
                continue
            if 64138225 <= rp <= 64138245:
                qb = a.query_sequence[qp] if qp < len(a.query_sequence) else "?"
                print(rp + 1, qp, "q", qb, "ref", repr(base))
bam.close()