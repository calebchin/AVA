#!/usr/bin/env python
"""VAR0020: direct per-read base verification at 79215399 for the 4 suspect reads
and ref-read end-dist baseline in the tumor."""
import os, sys
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM, POS1 = "chr17", 79215474
POS0 = POS1 - 1
TGT = 79215399
SUSPECTS = {"79215330": None, "79215365": None, "79215390": None, "79215394": None}

bam = bam_access.open_tumor()
for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0:
        continue
    for pu in col.pileups:
        aln = pu.alignment
        if pu.is_del or pu.is_refskip or pu.query_position is None or not aln.query_sequence:
            continue
        if aln.query_sequence[pu.query_position] == "A":
            s = aln.reference_start
            if str(s) in SUSPECTS:
                SUSPECTS[str(s)] = aln

print("Direct read base at chr17:79215399 (0-based %d):" % (TGT - 1))
for s, aln in SUSPECTS.items():
    if aln is None:
        print(f"  start={s}: not in alt set")
        continue
    pairs = aln.get_aligned_pairs(matches_only=False)
    b = q = None
    for rp, qp in pairs:
        if rp == TGT - 1:
            q = qp
            b = aln.query_sequence[qp] if qp is not None else None
            break
    print(f"  start={s} strand={'+' if not aln.is_reverse else '-'} "
          f"MD={aln.get_tag('MD') if aln.has_tag('MD') else None} "
          f"base_at_399={b} NM={aln.get_tag('NM') if aln.has_tag('NM') else None}")

# ref-read end-dist baseline at the locus (tumor)
end = []
for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0:
        continue
    for pu in col.pileups:
        aln = pu.alignment
        if aln.is_unmapped or aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
            continue
        if pu.is_del or pu.is_refskip or pu.query_position is None or not aln.query_sequence:
            continue
        if aln.query_sequence[pu.query_position] != "A":
            qlen = len(aln.query_sequence)
            end.append(min(pu.query_position, qlen - 1 - pu.query_position))
end.sort()
n = len(end)
lte5 = sum(1 for d in end if d <= 5)
print(f"\nTUMOR ref reads: n={n} end_dist<=5: {lte5} ({lte5/n:.0%}) "
      f"median={end[n//2]} mean={sum(end)/n:.1f}")
bam.close()