#!/usr/bin/env python
"""CIGAR + mismatch context of the 5 alt reads (my copy)."""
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
        if pr.query_position is None or aln.query_sequence is None:
            continue
        base = aln.query_sequence[pr.query_position].upper()
        if base == "T":
            print(aln.query_name[-15:], "cigar=", aln.cigarstring,
                  "mapq=", aln.mapping_quality,
                  "seq@-6..+6=", aln.query_sequence[pr.query_position-6:pr.query_position+7],
                  "bq@0=", int(aln.query_qualities[pr.query_position]))
bt.close()