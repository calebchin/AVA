#!/usr/bin/env python
"""Check neighboring-base support: does any read show T at chr7:115563237 (the
second mismatch in the sole alt read), and how do BQs / NM look there."""
import sys
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

for label, bam in (("tumor", bam_access.open_tumor()),
                   ("normal", bam_access.open_normal())):
    for pos in (115563237, 115563235, 115563238):
        pit = bam.pileup("chr7", pos - 1, pos, truncate=True, stepper="nofilter",
                         max_depth=1_000_000, min_base_quality=0)
        for col in pit:
            if col.reference_pos != pos - 1:
                continue
            counts, bqs = {}, []
            for pr in col.pileups:
                a = pr.alignment
                if a.is_secondary or a.is_supplementary or a.is_duplicate:
                    continue
                qp = pr.query_position
                if qp is None or a.query_sequence is None:
                    continue
                b = a.query_sequence[qp].upper()
                counts[b] = counts.get(b, 0) + 1
                if b == "T":
                    bqs.append(int(a.query_qualities[qp]))
            print(label, pos, counts, "T-BQs:", bqs)