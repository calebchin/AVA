#!/usr/bin/env python
"""Custom context view for VAR0307: mini-pileup for +/-25bp around the locus.

Derived from extract_pileup_features.py (uses the same bam_access helper).
Only alignment files are opened. Prints per-position base counts for TUMOR and
NORMAL so we can see neighboring mismatch/indel patterns and any strand
structure that a single-position report would miss.
"""
import sys, os
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM = "chr3"
POS   = 127405597       # 1-based
FLANK = 25

def minipileup(bam, label):
    print(f"== {label} ==")
    print("pos    ref?  A   C   G   T  ins del depth f-r")
    for p in range(POS - FLANK, POS + FLANK + 1):
        counts = {"A": 0, "C": 0, "G": 0, "T": 0}
        ins = 0
        dele = 0
        strands = []
        for col in bam.pileup(CHROM, p - 1, p, truncate=True, stepper="nofilter",
                              max_depth=1000000, min_base_quality=0,
                              ignore_overlaps=False):
            if col.reference_pos != p - 1:
                continue
            for pr in col.pileups:
                qpos = pr.query_position
                aln = pr.alignment
                if qpos is None or aln.query_sequence is None:
                    continue
                b = aln.query_sequence[qpos].upper()
                if b not in counts:
                    continue
                counts[b] += 1
                strands.append("-" if aln.is_reverse else "+")
            # indel probe
            for pr in col.pileups:
                if pr.indel > 0:
                    ins += 1
                elif pr.indel < 0:
                    dele += 1
        total = sum(counts.values())
        f = strands.count("+"); r = strands.count("-")
        flag = " <-- CANDIDATE" if p == POS else ""
        print(f"{p}  {counts['A']:3d} {counts['C']:3d} {counts['G']:3d} {counts['T']:3d}"
              f"  {ins:3d} {dele:3d} {total:5d}  {f}/{r}{flag}")
    print()


for f in ("open_tumor", "open_normal"):
    opener = getattr(bam_access, f)
    bam = opener()
    minipileup(bam, f)
    bam.close()