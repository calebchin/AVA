#!/usr/bin/env python
"""Check whether VAR0279 alt reads are overcounted overlapping mate pairs."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

POS0 = 115906968 - 1

for label, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    with opener() as bam:
        seen = []
        for col in bam.pileup("chr12", POS0, POS0 + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != POS0:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                if aln.query_sequence and pr.query_position is not None and \
                        aln.query_sequence[pr.query_position].upper() == "G" and \
                        not aln.is_secondary and not aln.is_supplementary and not aln.is_duplicate:
                    seen.append(aln)
        print(f"== {label}: {len(seen)} alt alignments ==")
        for a in seen:
            print(a.query_name,
                  "rev:", a.is_reverse,
                  "start:", a.reference_start + 1,
                  "mate_pos:", (a.next_reference_start + 1) if a.next_reference_start else None,
                  "mate_rev:", a.mate_is_reverse,
                  "template_len:", a.template_length,
                  "read1:", a.is_read1, "read2:", a.is_read2,
                  "proper:", a.is_proper_pair,
                  "len:", a.query_length)