#!/usr/bin/env python
"""VAR0020: dump per-alt-read mismatch positions vs ref genome behavior.
Question: do the 11 alt reads share a common non-ALT mismatch pattern (artifact
family / contamination) or are their extra mismatches scattered random errors?"""
import os, sys, statistics as st
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0020")
import bam_access  # noqa: E402

CHROM, POS1 = "chr17", 79215474
POS0 = POS1 - 1

bam = bam_access.open_tumor()
# build ref-consensus from all reads with NM==0 at each covered position of the
# alt reads' span, then align alt reads against it
for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0:
        continue
    alt_pus = [pu for pu in col.pileups
               if not (pu.alignment.is_unmapped or pu.alignment.is_secondary
                       or pu.alignment.is_supplementary or pu.alignment.is_duplicate)
               and pu.query_position is not None
               and pu.alignment.query_sequence
               and pu.alignment.query_sequence[pu.query_position] == "A"]
    print(f"alt reads: {len(alt_pus)}")
    mismatch_patterns = []
    for pu in alt_pus:
        aln = pu.alignment
        qseq = aln.query_sequence
        refpos0 = aln.reference_start
        mp = None
        if aln.has_tag("MD"):
            mp = aln.get_tag("MD")
        nm = aln.get_tag("NM") if aln.has_tag("NM") else None
        # parse MD to get mismatch positions (reference coords) and alt bases
        mm = []
        if mp:
            num = ""
            i = 0
            refp = refpos0
            while i < len(mp):
                c = mp[i]
                if c.isdigit():
                    num += c; i += 1; continue
                if c in "ACGTN":
                    mm.append((refp + int(num or 0) + 1, c)); refp += int(num or 0) + 1
                    num = ""
                elif c == "^":
                    i += 1
                    while i < len(mp) and mp[i].isalpha():
                        i += 1
                    num = ""
                i += 1
        seq_part = "; ".join(f"{p}:{b}" for p, b in mm)
        print(f"  strand={'+' if not aln.is_reverse else '-'} start={refpos0} NM={nm} "
              f"MMs={seq_part}")
        mismatch_patterns.append(tuple(mm))
    # common pattern (excluding the ALT base itself)
    non_alt = Counter()
    for mm in mismatch_patterns:
        for p, b in mm:
            if p != POS1:
                non_alt[(p, b)] += 1
    print("\nnon-ALT mismatch site counts across 11 alt reads:")
    for (p, b), n in sorted(non_alt.items()):
        print(f"  {CHROM}:{p} -> {b} : {n}/11 alt reads")
shared = Counter()
print("\n(read-level check: which sites are hit by >1 alt read, excluding locus)")
bam.close()