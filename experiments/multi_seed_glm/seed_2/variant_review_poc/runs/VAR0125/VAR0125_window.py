#!/usr/bin/env python
"""Raw per-read bases across 1-based 155025109..155025121 in tumor+normal,
for every read overlapping the variant site (both mates counted separately)."""
import sys, json
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
import pysam

CHROM = "chr6"; REF, ALT = "C", "T"
LO = 155025109
HI = 155025121  # 1-based inclusive
LO0, HI0 = LO - 1, HI  # 0-based half-open for pileup region


def sample_table(bam, label):
    # consensus per position
    cons = {}
    for col in bam.pileup(CHROM, LO0, HI0, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if not (LO0 <= p < HI0):
            continue
        c = Counter()
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            if pr.query_position is None or a.query_sequence is None:
                continue
            c[a.query_sequence[pr.query_position].upper()] += 1
        cons[p] = c.most_common(1)[0][0] if sum(c.values()) >= 5 else "."
    rows = []
    t114 = Counter(); t115 = Counter()
    for a in bam.fetch(CHROM, 155024800, 155025400):
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        if a.query_sequence is None:
            continue
        b2q = {rp: qp for qp, rp in a.get_aligned_pairs(matches_only=True)}
        if (155025114 - 1) not in b2q:
            continue
        seq = a.query_sequence
        seq_r = "N" if False else None
        piece = []
        for p in range(LO0, HI0):
            qp = b2q.get(p)
            piece.append("-" if qp is None else seq[qp].upper())
        s = "".join(piece)
        rows.append(dict(seq=s,
                         b114=seq[b2q[155025114 - 1]].upper(),
                         b115=seq[b2q[155025115 - 1]].upper() if (155025115 - 1) in b2q else "-",
                         rev=a.is_reverse, qname=a.query_name, mate_start=None))
        t114[rows[-1]["b114"]] += 1
        t115[rows[-1]["b115"]] += 1
    hist = Counter(r["seq"] for r in rows)
    print(f"== {label}: consensus={ {p+1: b for p, b in sorted(cons.items())} }")
    print(f"   base@114 counts={dict(t114)} base@115 counts={dict(t115)}")
    print(f"   n_reads={len(rows)}")
    seq_groups = {}
    for r in rows:
        seq_groups.setdefault(r["seq"], [0, []])
        seq_groups[r["seq"]][0] += 1
    for s, (n, _) in sorted(seq_groups.items(), key=lambda kv: -kv[1][0]):
        print(f"   {n:4d}  x {s}")
    allrows = []
    for r in rows:
        allrows.append(r)
    return allrows


def main():
    bt = bam_access.open_tumor()
    tr = sample_table(bt, "TUMOR")
    bt.close()
    bn = bam_access.open_normal()
    nr = sample_table(bn, "NORMAL")
    bn.close()
    out = dict(tumor=tr, normal=nr)
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0125/window_reads.json", "w") as fh:
        json.dump(out, fh, indent=2)


if __name__ == "__main__":
    main()