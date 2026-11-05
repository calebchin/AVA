#!/usr/bin/env python
"""Scratch check for VAR0114: per-read forward-orientation bases at key positions."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

COMP = str.maketrans("ACGTN", "TGCAN")
def fwd_base(aln, qpos):
    b = aln.query_sequence[qpos].upper() if aln.query_sequence else None
    if aln.is_reverse and b:
        b = b.translate(COMP)
    return b

def scan(bam, label, positions, qnames_of_interest):
    for p in positions:
        p0 = p - 1
        seen = {}
        ref_s = None
        for col in bam.pileup("chr13", p0, p0 + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != p0:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                if pr.query_position is None:
                    continue
                if ref_s is None:
                    for qp, rp, seq in aln.get_aligned_pairs(with_seq=True):
                        if rp == p0 and seq:
                            ref_s = seq.upper()
                            break
                fb = fwd_base(aln, pr.query_position)
                bq = int(aln.query_qualities[pr.query_position]) if aln.query_qualities else None
                strand = "rev" if aln.is_reverse else "fwd"
                key = (strand, fb)
                d = seen.setdefault(key, [0, -1, []])
                d[0] += 1
                d[1] = max(d[1], bq if bq is not None else -1)
                if aln.query_name in qnames_of_interest and len(d[2]) < 4:
                    d[2].append((aln.query_name[-10:], bq, int(aln.mapping_quality)))
        print(f"  {label} pos={p} refseqbase={ref_s}")
        for k in sorted(seen):
            d = seen[k]
            print(f"    strand={k[0]} base={k[1]} n={d[0]} altQnameRows={d[2]}")

names = {"K00139:315:HKKFGBBXX:7:2203:21604:43421",
         "K00139:315:HKKFGBBXX:7:2220:22538:10300"}

bt = bam_access.open_tumor()
bn = bam_access.open_normal()

print("=== orientation sanity (tumor reads in window: stored vs forward, first 3) ===")
n = 0
for a in bt.fetch("chr13", 80705440, 80705470):
    try:
        f = a.get_forward_sequence()
    except Exception:
        f = None
    print(f"  rev={a.is_reverse} stored[:12]={a.query_sequence[:12] if a.query_sequence else None} "
          f"forward[:12]={f[:12] if f else None} revcomp_stored={(a.query_sequence[:12].translate(COMP)[::-1] if a.query_sequence else None)}")
    n += 1
    if n >= 4:
        break

print("=== TUMOR ===")
scan(bt, "TUMOR", [80705441, 80705449, 80705451, 80705452, 80705454], names)
print("=== NORMAL ===")
scan(bn, "NORMAL", [80705441, 80705449, 80705451, 80705452, 80705454], names)
bt.close(); bn.close()