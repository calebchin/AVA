#!/usr/bin/env python
"""Corrected: variant-cycle position within read for alt vs ref reads at VAR0190."""
import sys, statistics as st, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr8", 126623823 - 1

bam = bam_access.open_tumor()
alt_pos, ref_pos = [], []
for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0:
        continue
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        qp = pr.query_position
        if qp is None or aln.query_sequence is None:
            continue
        qlen = aln.query_length or len(aln.query_sequence)
        entry = (qp, qlen, round(qp / max(qlen - 1, 1), 3), min(qp, qlen - 1 - qp))
        base = aln.query_sequence[qp].upper()
        if base == "T":
            alt_pos.append(entry)
        elif base == "G":
            ref_pos.append(entry)
bam.close()

def summ(rows, idx, label):
    vals = [r[idx] for r in rows]
    print(label, "n=", len(vals), "mean=%.2f" % (sum(vals) / len(vals) if vals else -1),
          "median=", st.median(vals) if vals else None,
          "min=", min(vals) if vals else None, "max=", max(vals) if vals else None)
    return vals

print("=== qpos within read ===")
summ(ref_pos, 0, "REF")
ap = summ(alt_pos, 0, "ALT")
print("ALT qpos sorted:", sorted(ap))
print("=== frac pos (qp/(qlen-1)) ===")
summ(ref_pos, 2, "REF")
summ(alt_pos, 2, "ALT")
print("=== end_dist ===")
summ(ref_pos, 3, "REF")
summ(alt_pos, 3, "ALT")
print("REF end_dist <=30 frac:", round(sum(1 for r in ref_pos if r[3] <= 30) / len(ref_pos), 3))
print("ALT list (qstart_offset, qlen, frac, end_dist):")
for e in sorted(alt_pos):
    print("  ", e)
print("REF qlen dist:", collections.Counter(r[1] // 10 * 10 for r in ref_pos).most_common())