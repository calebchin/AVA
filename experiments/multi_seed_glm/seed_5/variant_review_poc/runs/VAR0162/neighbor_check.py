#!/usr/bin/env python
"""Corrected neighbor-context check: per-column consensus from the pileup itself,
then report reads that DIFFER from consensus (name, base, bq, distance to nearest
read end, strand, whether alt-read)."""
import sys
from collections import defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr8", 83388878  # 0-based locus
LO, HI = 83388864, 83388894     # 1-based inclusive window

ALT_NAMES = {"K00139:315:HKKFGBBXX:1:1105:10997:22483", "K00139:315:HKKFGBBXX:3:2218:23827:10071",
             "K00139:315:HKKFGBBXX:5:1216:2837:42911", "K00139:315:HKKFGBBXX:7:2104:23401:43017"}

def scan(bam, tag):
    columns = defaultdict(list)  # p1 -> list of (name, base, bq, strand, end_dist)
    for col in bam.pileup(CHROM, LO - 1, HI, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else -1
            qlen = aln.query_length
            ed = min(qpos, qlen - 1 - qpos)
            columns[col.reference_pos + 1].append(
                (aln.query_name, aln.query_sequence[qpos].upper(), bq,
                 "-" if aln.is_reverse else "+", ed))
    print(f"===== {tag} =====")
    for p1 in range(LO, HI + 1):
        rows = columns.get(p1)
        if not rows:
            continue
        counts = defaultdict(int)
        for r in rows:
            counts[r[1]] += 1
        cons, ncons = max(counts.items(), key=lambda x: x[1]), sum(counts.values()) - max(counts.values())
        if cons[1] >= ncons and len(counts) == 1:
            continue  # clean column
        print(f" pos {p1}: counts=" + ",".join(f"{b}:{n}" for b, n in sorted(counts.items(), key=lambda x: -x[1])))
        for name, b, bq, strand, ed in rows:
            if name in ALT_NAMES:
                tag2 = " <<ALTREAD"
            else:
                tag2 = ""
            if cons[0] and b != cons[0]:
                print(f"   {name} base={b} bq={bq} strand={strand} end_dist={ed}{tag2}")
    return columns

bt = bam_access.open_tumor()
scan(bt, "TUMOR")
bt.close()
bn = bam_access.open_normal()
scan(bn, "NORMAL")
bn.close()