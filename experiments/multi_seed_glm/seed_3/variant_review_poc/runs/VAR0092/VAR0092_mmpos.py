#!/usr/bin/env python
"""Auxiliary blind view for VAR0092: where the other mismatches fall inside the 4 alt
tumor reads, plus quality decay profile along those reads. Reads only the tumor BAM."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

POS0 = 108864493 - 1
bam = bam_access.open_tumor()
for col in bam.pileup("chr11", POS0, POS0 + 1, truncate=True, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0:
        continue
    for pr in col.pileups:
        a = pr.alignment
        q = pr.query_position
        if q is None or a.query_sequence is None or a.query_sequence[q].upper() != "T":
            continue
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        qs = a.query_sequence.upper()
        quals = list(a.query_qualities) if a.query_qualities is not None else []
        mm = []
        for p in a.get_aligned_pairs(with_seq=True):
            if p[0] is None or p[1] is None:
                continue
            if qs[p[0]] != p[2].upper():
                mm.append(dict(readidx=p[0], dist_from_alt=q - p[0],
                               bp=p[2].upper(), read=qs[p[0]],
                               bq=int(quals[p[0]]) if quals else None))
        tailq = quals[-8:] if quals else []
        headq = quals[:8] if quals else []
        print(a.query_name, "qlen", len(qs), "altidx", q, "altBQ", quals[q] if quals else None,
              "headQ", headq, "tailQ", tailq)
        for m in mm:
            print("   mm:", m)
bam.close()