#!/usr/bin/env python
"""Round 3: which reads carry A at neighboring positions 21756070/73 — same reads as the locus?"""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access  # noqa: E402

bam = bam_access.open_tumor()
locus_names = set()
for p1 in (21756070, 21756072, 21756073):
    p0 = p1 - 1
    names = []
    for col in bam.pileup("chr19", p0, p0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != p0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if pr.query_position is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[pr.query_position].upper()
            if b == "A" and not (aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail):
                names.append((aln.query_name, int(aln.reference_start), aln.is_reverse,
                              int(aln.query_qualities[pr.query_position]) if aln.query_qualities else None))
    if p1 == 21756072:
        locus_names = {n for n, *_ in names}
    print(f"pos {p1}: {len(names)} A-reads")
    for n in names:
        print("   ", n)
bam.close()