#!/usr/bin/env python
"""Orientation/read-number baseline at the variant site (my copy)."""
import sys, json
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS0, REF, ALT = "chr8", 70554019 - 1, "A", "T"

def orient(bam, label):
    c = Counter()
    fr_starts = []
    for col in bam.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            base = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
            rn = 2 if aln.is_read2 else 1
            st = "-" if aln.is_reverse else "+"
            c[(("ALT" if base == ALT else "REF") if base in (REF, ALT) else "OTHER", rn, st)] += 1
            if base == REF:
                fr_starts.append((aln.reference_start, aln.next_reference_start))
    print(label, dict(sorted(c.items())))

    # fragment orientation stats on REF reads: standard pairs are F with mate to the right
    fwd_read1 = f = r = 0
    for s, ms in fr_starts:
        if ms > s:
            f += 1
        else:
            r += 1
    print(f"{label} REF fragments: read_to_left_of_mate(fwd-read1-like)={f} read_to_right={r}")

bt = bam_access.open_tumor(); orient(bt, "TUMOR"); bt.close()
bn = bam_access.open_normal(); orient(bn, "NORMAL"); bn.close()