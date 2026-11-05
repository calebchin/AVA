#!/usr/bin/env python
"""Reference-context consensus (from ref reads) around VAR0059 site."""
import sys, json
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr11", 63614859 - 1
W = 25

def consensus(bam, label):
    cols = {}
    for col in bam.pileup(CHROM, POS0 - W, POS0 + W + 1, truncate=False, stepper="nofilter",
                          max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        c = Counter()
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            q = pr.query_position
            if q is None or aln.query_sequence is None:
                continue
            c[aln.query_sequence[q].upper()] += 1
        cols[col.reference_pos] = c.most_common(3)
    seq = []
    alt_only_mm = []
    for p in sorted(cols):
        c = cols[p]
        top = c[0][0] if c else "?"
        n = c[0][1] if c else 0
        seq.append(f"{p-POS0:+d}:{top}({n})")
        if abs(p - POS0) <= W:
            nonC = sum(v for b, v in c if b != "C")
            if nonC > 0:
                alt_only_mm.append(f"{p-POS0:+d}:{dict(c)}")
    print(f"== {label} window consensus (offset:base(count)) ==")
    print(" ".join(seq))
    print(f"-- {label} positions with non-C signal: {len(alt_only_mm)}")
    for s in alt_only_mm[:60]:
        print("   ", s)

bt = bam_access.open_tumor(); consensus(bt, "tumor"); bt.close()
bn = bam_access.open_normal(); consensus(bn, "normal"); bn.close()