#!/usr/bin/env python
"""Probe 4: for NORMAL and TUMOR reads carrying a linked-haplotype allele (e.g. T at +67),
does the same read also carry the focal A at chr3:75808337? Plus strand split of the
linked-allele reads."""
import sys
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM = "chr3"
POS0 = 75808337 - 1
LINKED = [(-62, "G", "A"), (-51, "T", "C"), (-48, "C", "T"), (-31, "A", "C"),
          (67, "T", "C"), (75, "A", "C"), (92, "C", "T"), (99, "T", "A")]  # (off, hapq, ref)

def run(bam, label):
    print(f"== {label}")
    # reads spanning both focal pos and each linked pos
    reads = {}
    for aln in bam.fetch(CHROM, POS0 + 67, POS0 + 100):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        seq = aln.query_sequence.upper()
        pairs = dict((rpos, qpos) for qpos, rpos in aln.get_aligned_pairs(matches_only=True))
        fq = pairs.get(POS0)
        bq67 = pairs.get(POS0 + 67)
        if fq is not None and bq67 is not None:
            key = aln.query_name + ("R1" if aln.is_read1 else "R2")
            reads[key] = (seq[fq], seq[bq67], aln.is_reverse, aln.mapping_quality)
    c = Counter((f, l) for _, (f, l, _, _) in reads.items())
    print(f"  (focal_base, +67_base) joint counts over spanning reads: {dict(c)}")
    for (f, l, rev, mq) in set(reads.values()):
        pass
    strands = Counter(("rev" if r else "fwd") for (_, _, r, _) in reads.values() if l == "T")
    print(f"  strand of reads with +67=T: {dict(strands)}")

bt = bam_access.open_tumor()
run(bt, "tumor"); bt.close()
bn = bam_access.open_normal()
run(bn, "normal"); bn.close()