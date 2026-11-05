#!/usr/bin/env python
"""Custom view 3 for VAR0328: locate every non-reference base inside each ALT read,
using the local pileup consensus (majority base per column) as reference proxy."""
import os, sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM, POS, REF, ALT = "chr8", 137228505, "C", "T"
POS0 = POS - 1
W = 60

bam = bam_access.open_tumor()
cons = {}
for col in bam.pileup(CHROM, POS0 - W, POS0 + W + 1, truncate=False, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    b = collections.Counter()
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate: continue
        qp = pr.query_position
        if qp is None or aln.query_sequence is None: continue
        b[aln.query_sequence[qp].upper()] += 1
    if sum(b.values()) >= 5:
        cons[col.reference_pos] = b.most_common(1)[0][0]

consensus = "".join(cons.get(p, "?") for p in range(POS0 - W, POS0 + W + 1))
print("consensus around locus (pos of interest at offset %d):" % W)
print(consensus)

for aln in bam.fetch(CHROM, POS0 - 100, POS0 + 100):
    if aln.is_secondary or aln.is_supplementary or aln.is_duplicate: continue
    qpos = None
    for qp, rp in aln.get_aligned_pairs():
        if rp == POS0:
            qpos = qp; break
    if qpos is None or not aln.query_sequence: continue
    if aln.query_sequence[qpos].upper() != ALT: continue
    seq = aln.query_sequence
    qlen = aln.query_length or len(seq)
    qs = aln.query_qualities
    mism = []
    for qp, rp in aln.get_aligned_pairs():
        if qp is None or rp is None or rp == POS0: continue
        c = cons.get(rp)
        if c is None or seq[qp].upper() != c:
            mism.append((rp - POS0, seq[qp].upper(), c or "?", int(qs[qp]) if qs else None))
    print(f"ALT {aln.query_name} start={aln.reference_start+1} qpos={qpos}/{qlen} "
          f"(dist_to_end={min(qpos, qlen-1-qpos)}) strand={'-' if aln.is_reverse else '+'}")
    print("   other mism offsets(rel to POS, read_base, consensus, BQ):", mism)
bam.close()