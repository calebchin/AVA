#!/usr/bin/env python
"""VAR0033 follow-up 2: indel burden and mismatch context in +/-20bp window."""
import os, sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM = "chr10"
POS1 = 129752541
W0, W1 = POS1 - 21, POS1 + 20  # 1-based window

for label, bam in (("TUMOR", bam_access.open_tumor()), ("NORMAL", bam_access.open_normal())):
    print(f"=== {label} ===")
    indel_events = collections.Counter()
    mm_events = collections.Counter()  # (pos -> base) for mismatches inside window
    aln_by_ref = dict()
    for aln in bam.fetch(CHROM, W0 - 1, W1):
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
            continue
        if aln.cigartuples:
            for op, ln in aln.cigartuples:
                if op == 1:
                    pos = aln.reference_start
                    indel_events[f"I{ln}"] += 1
                elif op == 2:
                    indel_events[f"D{ln}"] += 1
        if aln.has_tag("MD") and aln.has_tag("NM") and aln.get_tag("NM") > 0:
            md = aln.get_tag("MD")
            # parse ref offsets
            refpos = aln.reference_start
            num = ""
            for ch in md:
                if ch.isdigit():
                    num += ch
                else:
                    refpos += int(num or 0) if num else 0
                    num = ""
                    if ch in "ACGTN":
                        mm_events[refpos + 1] += 1  # count mismatch at pos
                    refpos += 1  # consume mismatched ref base
                    # deletion part like ^AT: handle below
                    pass
            # deletion parsing omitted: count only SNV-level mismatches
    print("indel ops in window:", dict(indel_events))
    ps = sorted(mm_events.items())
    print("mismatch positions (1-based) with counts:", ps[:40])
print("done")