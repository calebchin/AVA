#!/usr/bin/env python
"""Probe 3 for VAR0087: pileup the NORMAL (and tumor) at the linked-haplotype positions
found on tumor alt reads, to see if the alternate alleles appear in the normal."""
import sys
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM = "chr3"
POS0 = 75808337 - 1
LINKED = [(-62, "A"), (-51, "C"), (-48, "T"), (-31, "C"), (67, "C"), (75, "C"), (92, "T"), (99, "A")]

def pileup_at(bam, p0):
    c = Counter()
    for col in bam.pileup(CHROM, p0, p0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        if col.reference_pos != p0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if aln.is_duplicate:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            c[aln.query_sequence[qpos].upper()] += 1
    return c

def run(bam, label):
    print(f"== {label}")
    for off, allele in LINKED:
        c = pileup_at(bam, POS0 + off)
        tot = sum(c.values())
        print(f"  offset {off:+4d} (hap allele {allele}): {dict(c)} total={tot} frac={c[allele]/tot if tot else 0:.3f}")

bt = bam_access.open_tumor()
run(bt, "tumor"); bt.close()
bn = bam_access.open_normal()
run(bn, "normal"); bn.close()