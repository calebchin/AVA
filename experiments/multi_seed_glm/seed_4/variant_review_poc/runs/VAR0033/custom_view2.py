#!/usr/bin/env python
"""VAR0033 follow-up: MD/NM tags, mismatch positions of alt reads, and
strand composition of reads overlapping this locus by read length."""
import os, sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr10", 129752540

def summarize(bam, name):
    print(f"=== {name} ===")
    fwd, rev = 0, 0
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            if pr.query_position is None:
                continue
            base = aln.query_sequence[pr.query_position].upper()
            strand = "-" if aln.is_reverse else "+"
            md = aln.get_tag("MD") if aln.has_tag("MD") else None
            nm = aln.get_tag("NM") if aln.has_tag("NM") else None
            if base == "T":
                print(f"ALT {aln.query_name[:30]} {strand} len={aln.query_length} NM={nm} MD={md} start={aln.reference_start} end={aln.reference_end}")
            else:
                if strand == "+": fwd += 1
                else: rev += 1
                md = aln.get_tag("MD") if aln.has_tag("MD") else None
                if md not in (None, "148", "151", "149", "150") or nm:
                    # ref read with some mismatch: print only NM>=1
                    if nm:
                        print(f"REF nm>0 {aln.query_name[:30]} {strand} len={aln.query_length} NM={nm} MD={md} base={base} start={aln.reference_start} end={aln.reference_end}")
    print(f"ref fwd/rev: {fwd}/{rev}")

summarize(bam_access.open_tumor(), "TUMOR")
summarize(bam_access.open_normal(), "NORMAL")