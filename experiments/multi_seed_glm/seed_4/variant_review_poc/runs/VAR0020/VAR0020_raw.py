#!/usr/bin/env python
"""VAR0020: raw CIGAR/MD dump for one suspect alt read."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM = "chr17"
LOCI = (79215399, 79215474)
bam = bam_access.open_tumor()
target = None
for col in bam.pileup(CHROM, 79215373, 79215474, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0):
    if col.reference_pos != 79215473:
        continue
    for pu in col.pileups:
        aln = pu.alignment
        if aln.reference_start == 79215330 and pu.query_position is not None and aln.query_sequence[pu.query_position] == "A":
            target = aln
            break
    if target:
        break

aln = target
print("name:", aln.query_name)
print("CIGAR:", aln.cigarstring)
print("MD:", aln.get_tag("MD") if aln.has_tag("MD") else None)
print("NM:", aln.get_tag("NM") if aln.has_tag("NM") else None)
print("len:", len(aln.query_sequence), "ref_start:", aln.reference_start)
for rp, qp in aln.get_aligned_pairs(matches_only=True):
    if rp is not None and (LOCI[0] - 6 <= rp <= LOCI[0] + 6 or LOCI[1] - 6 <= rp <= LOCI[1] + 6):
        print(f"  ref {rp + 1}\tqpos={qp}\tread_base={aln.query_sequence[qp]}\tbq={aln.query_qualities[qp]}")
bam.close()