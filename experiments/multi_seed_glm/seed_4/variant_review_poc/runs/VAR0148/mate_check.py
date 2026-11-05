#!/usr/bin/env python
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access
CHROM, POS1 = "chr13", 110954574
for tag, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = opener()
    fr1 = fr2 = rr1 = rr2 = 0
    for col in bam.pileup(CHROM, POS1-1, POS1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS1-1: continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail: continue
            if not a.is_reverse:
                fr1 += a.is_read1; fr2 += a.is_read2
            else:
                rr1 += a.is_read1; rr2 += a.is_read2
    print(f"{tag}: forward R1={fr1} R2={fr2}; reverse R1={rr1} R2={rr2}")
    bam.close()
