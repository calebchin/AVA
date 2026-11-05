#!/usr/bin/env python
"""Probe: exact bases+BQ of the alt read at both MD mismatch positions; and the
BQ/context of the background C>T mismatches in the tumor window."""
import os, sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS0, REF, ALT = "chr7", 115563235, "C", "T"
print("=== alt read inspection ===")
name = "K00139:315:HKKFGBBXX:1:1108:29623:35862"
for col in bam_access.open_tumor().pileup(CHROM, POS0, POS0 + 1, truncate=True,
                                          stepper="nofilter", max_depth=1_000_000,
                                          min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0:
        continue
    for pr in col.pileups:
        aln = pr.alignment
        if aln.query_name != name or aln.is_secondary:
            continue
        seq, q = aln.query_sequence, aln.query_qualities
        for off in range(62, 74):
            print(f"  off={off} refpos0={aln.reference_start + off} base={seq[off]} bq={q[off]}")
print("=== background C>T errors (tumor +-60bp, BQ>=20 MQ>=20) ===")
pos0_lo, pos0_hi = POS0 - 60, POS0 + 61
from collections import Counter
for col in bam_access.open_tumor().pileup(CHROM, pos0_lo, pos0_hi, truncate=True,
                                          stepper="nofilter", max_depth=1_000_000,
                                          min_base_quality=0, ignore_overlaps=False):
    p = col.reference_pos
    cons = Counter(); ent = []
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        qp = pr.query_position
        if qp is None or aln.query_sequence is None or aln.query_qualities is None:
            continue
        if aln.mapping_quality < 20:
            continue
        b = aln.query_sequence[qp].upper(); q = int(aln.query_qualities[qp])
        ent.append((b, q, aln.query_name, "rev" if aln.is_reverse else "fwd"))
        if q >= 20:
            cons[b] += 1
    if not cons or cons.most_common(1)[0][1] < 20:
        continue
    cbase = cons.most_common(1)[0][0]
    for b, q, n, s in ent:
        if q >= 20 and b != cbase:
            print(f"  pos1={p+1} consensus={cbase} obs={b} bq={q} strand={s} read={n}")