#!/usr/bin/env python
"""Base qualities at the -2/-1 mismatch positions on alt reads (my copy)."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr8", 70554019 - 1
bt = bam_access.open_tumor()
for col in bt.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter",
                     max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0:
        continue
    for pr in col.pileups:
        aln = pr.alignment
        qp = pr.query_position
        if qp is None or aln.query_sequence is None:
            continue
        if aln.query_sequence[qp].upper() != "T":
            continue
        q = aln.query_qualities
        seq = aln.query_sequence
        n = len(seq)
        def rep(off):
            j = qp + off
            if 0 <= j < n:
                return f"{seq[j]}:{int(q[j])}"
            return "x"
        print(aln.query_name[-12:], "varBQ=", int(q[qp]),
              " -3:", rep(-3), " -2:", rep(-2), " -1:", rep(-1),
              " +6:", rep(6))
bt.close()