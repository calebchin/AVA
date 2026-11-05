#!/usr/bin/env python
"""Mate concordance check for the 8 alt reads at chr8:126623823 G>T."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr8", 126623823
POS0 = POS1 - 1
ALT = "T"

bam = bam_access.open_tumor()
alt_reads = []
for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0:
        continue
    for pr in col.pileups:
        a = pr.alignment
        if pr.query_position is None or a.query_sequence is None:
            continue
        if a.query_sequence[pr.query_position].upper() == ALT and not (
                a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail):
            alt_reads.append(a)

print(f"{len(alt_reads)} alt reads; checking mates...")
for a in alt_reads:
    mate_start = a.next_reference_start
    mate_rev = a.mate_is_reverse
    name = a.query_name
    # mate read length: use template length as rough guide; scan a window around mate start
    found = None
    if mate_start is not None:
        for rec in bam.fetch(CHROM, max(0, mate_start - 5), mate_start + 400):
            if rec.query_name == name and rec.reference_start == mate_start and rec.is_reverse == mate_rev:
                if rec.reference_start <= POS0 < rec.reference_end:
                    for qp, rp in rec.get_aligned_pairs(matches_only=True):
                        if rp == POS0 and qp is not None and qp < len(rec.query_sequence):
                            b = rec.query_sequence[qp].upper()
                            bq = int(rec.query_qualities[qp]) if rec.query_qualities else None
                            found = dict(base=b, bq=bq, mapq=rec.mapping_quality)
                else:
                    found = {"covers_locus": False, "mate_span": [rec.reference_start, rec.reference_end]}
                break
    print(f"  {name} mate_start={mate_start} mateRev={int(mate_rev)} -> {found}")
bam.close()