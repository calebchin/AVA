#!/usr/bin/env python
"""Probe 2: r1/r2 breakdown, cycle positions of alt bases vs ref reads,
and which reads carry the neighboring T miscalls near the site."""
import os, sys, json, collections
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr10", 115405496
POS0 = POS - 1
REF, ALT = "G", "T"

bam = bam_access.open_tumor()
alt_stats, ref_stats = [], []
neighbors_other = collections.Counter()   # (offset, base) miscalls vs consensus
read_other_calls = collections.defaultdict(list)  # qname -> [(offset, base)]

for aln in bam.fetch(CHROM, POS0 - 20, POS0 + 20):
    if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
        continue
    seq = aln.query_sequence
    if seq is None or not aln.is_proper_pair:
        continue
    site = None
    for qp, rp in aln.get_aligned_pairs(matches_only=True):
        if rp == POS0:
            site = (qp, seq[qp].upper())
        if rp is not None and abs(rp - POS0) <= 20:
            qp2, rp = qp, rp
    for qp, rp in aln.get_aligned_pairs(matches_only=True):
        if rp is None or abs(rp - POS0) > 20:
            continue
        b = seq[qp].upper()
        if rp == POS0:
            base_here = b
        else:
            read_other_calls[aln.query_name].append((rp - POS0, b, int(aln.query_qualities[qp])))
    rec = dict(r1=aln.is_read1, rev=aln.is_reverse,
               qpos=site[0] if site else None, base=base_here if site else None,
               qual=int(aln.query_qualities[site[0]]) if site else None,
               start=int(aln.reference_start), qlen=len(seq), qname=aln.query_name,
               nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None)
    if rec["base"] == ALT:
        alt_stats.append(rec)
    elif rec["base"] == REF:
        ref_stats.append(rec)

alt_r1 = sum(1 for r in alt_stats if r["r1"])
print("ALT reads:", json.dumps(alt_stats, indent=1))
print(f"alt r1/r2: {alt_r1}/{len(alt_stats)-alt_r1}")
cyc = [r["qpos"] for r in alt_stats]
print("alt cycle positions (0-based):", cyc)
ref_r1 = sum(1 for r in ref_stats if r["r1"])
print(f"ref r1/r2: {ref_r1}/{len(ref_stats)-ref_r1}")
# ref cycle distribution: alt at cycles 14,14,23 -- how many of 58 ref reads are
# read2-forward? and their cycle pos around 14
print("ref read2-forward count:", sum(1 for r in ref_stats if r["r1"] is False))
print("ref cycles near 0-30 (all reads):", sum(1 for r in ref_stats if (r["qpos"] or 0) < 31))
print("ref cycles ==14-ish among r2-forward:", [r["qpos"] for r in ref_stats if not r["r1"] and r["qpos"] < 31])

print("\nnon-consensus calls within +/-20 on each read (excluding site 0):")
for qn, calls in read_other_calls.items():
    consensus = {r[0]: r[1] for r in []}
# build consensus from ref reads at each offset
cons = collections.defaultdict(collections.Counter)
for aln in bam.fetch(CHROM, POS0 - 20, POS0 + 20):
    if aln.is_secondary or aln.is_supplementary or aln.is_qcfail or aln.query_sequence is None:
        continue
    for qp, rp in aln.get_aligned_pairs(matches_only=True):
        if rp is None or rp == POS0 or abs(rp - POS0) > 20:
            continue
        cons[rp - POS0][aln.query_sequence[qp].upper()] += 1
consensus = {o: c.most_common(1)[0][0] for o, c in cons.items()}
for qn, calls in sorted(read_other_calls.items()):
    mismatches = [(o, b, q) for o, b, q in calls if consensus.get(o) and b != consensus[o]]
    if mismatches:
        print(f"  {qn}: {mismatches}")
bam.close()