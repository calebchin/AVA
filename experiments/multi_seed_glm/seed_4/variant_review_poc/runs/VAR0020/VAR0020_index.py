#!/usr/bin/env python
"""VAR0020: direct index math (149M cigar => query index = refpos - ref_start)."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM = "chr17"
bam = bam_access.open_tumor()
found = []
for col in bam.pileup(CHROM, 79215473, 79215474, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0):
    if col.reference_pos != 79215473:
        continue
    for pu in col.pileups:
        aln = pu.alignment
        if pu.query_position is None or not aln.query_sequence:
            continue
        if aln.query_sequence[pu.query_position] != "A":
            continue
        found.append(aln)

print(f"alt reads: {len(found)}")
for aln in found:
    seq = aln.query_sequence
    rs = aln.reference_start
    cigar = aln.cigarstring
    md = aln.get_tag("MD") if aln.has_tag("MD") else None
    nm = aln.get_tag("NM") if aln.has_tag("NM") else None
    # for pure-M read, direct index math
    if cigar.strip().endswith("M") and "," not in cigar and all(op == 0 for op, l in aln.cigartuples):
        q398 = seq[79215398 - rs] if 0 <= 79215398 - rs < len(seq) else None
        q473 = seq[79215473 - rs] if 0 <= 79215473 - rs < len(seq) else None
        bq399 = aln.query_qualities[79215398 - rs] if q398 else None
        bq474 = aln.query_qualities[79215473 - rs] if q473 else None
        print(f"strand={'+' if not aln.is_reverse else '-'} start({rs}) cigar={cigar} MD={md} NM={nm} "
              f"read[79215399]={q398}(bq={bq399}) read[79215474]={q473}(bq={bq474})")
    else:
        print(f"strand={'+' if not aln.is_reverse else '-'} start({rs}) cigar={cigar} MD={md} NM={nm} (non-M cigar)")
bam.close()