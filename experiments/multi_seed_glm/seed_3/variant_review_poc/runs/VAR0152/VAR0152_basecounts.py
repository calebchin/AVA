#!/usr/bin/env python
"""Correct-orientation base counts at 17903637 (candidate) and 17903630 (neighbor)
for both samples; check the T->C neighbor mismatch frequency."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

def counts_at(bam, chrom, pos0):
    from collections import Counter
    c = Counter()
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            if pr.query_position is None:
                continue
            fwd = aln.get_forward_sequence()  # ref-oriented
            # query_position indexes the RAW read; mirror it for reverse reads
            qpos_fwd = pr.query_position if not aln.is_reverse else len(fwd) - 1 - pr.query_position
            base = fwd[qpos_fwd].upper()
            bq = aln.query_qualities[pr.query_position]
            c[base] += 1
            if base not in ("C", "T"):
                continue
        # single column only
    return dict(c)

for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    for p in (17903637, 17903630):
        print(label, "pos1=", p + 1, "bases(fwd-orient):", counts_at(bam, "chr17", p))
    bam.close()
