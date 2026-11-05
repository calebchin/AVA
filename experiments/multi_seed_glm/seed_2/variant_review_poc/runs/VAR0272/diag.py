#!/usr/bin/env python
"""Diagnostic for VAR0272: check bam_access mode, try small fetch from tumor."""
import os, sys, time
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import pysam
import bam_access

print("env TUMOR_BAM:", os.environ.get("TUMOR_BAM"), "NORMAL_BAM:", os.environ.get("NORMAL_BAM"))
print("source_kind:", bam_access.source_kind())
print("pysam version:", pysam.__version__)

chrom, start0, end0 = "chr15", 94446506, 94446507
for attempt in range(1, 4):
    try:
        bam = bam_access.open_tumor()
        n = 0
        for aln in bam.fetch(chrom, start0, end0):
            n += 1
        print(f"tumor fetch ok, {n} reads overlapping {chrom}:{start0+1}")
        bam.close()
        break
    except Exception as e:
        print(f"tumor fetch attempt {attempt} failed: {type(e).__name__}: {e}")
        time.sleep(10)