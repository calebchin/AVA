"""Debug: compare each VAR0059 alt read base-by-base to read-derived consensus."""
import sys
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr11", 63614859
POS0 = POS - 1
bt = bam_access.open_tumor()

# consensus from reads at positions 63614845..63614875
consensus = {}
for p in range(POS0 - 14, POS0 + 17):
    c = Counter()
    alts = Counter()
    for r in bt.fetch(CHROM, p, p + 1):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped:
            continue
        if r.reference_start is None or not (r.reference_start <= p < r.reference_end):
            continue
        for qp, rp in r.get_aligned_pairs():
            if rp == p and qp is not None:
                b = r.query_sequence[qp]
                q = r.query_qualities[qp]
                if q >= 30:
                    c[b] += 1
                else:
                    alts[b] += 1
    consensus[p + 1] = (c, alts)

for p in range(POS0 - 14, POS0 + 17):
    c, alts = consensus[p + 1]
    print(p + 1, dict(c.most_common()), "lowBQ:", dict(alts) if alts else "")

print("\n--- alt reads vs consensus ---")
for r in bt.fetch(CHROM, POS0, POS0 + 1):
    if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped:
        continue
    for qp, rp in r.get_aligned_pairs():
        if rp == POS0 and qp is not None and r.query_sequence[qp] == "A":
            mm = []
            for qp2, rp2 in r.get_aligned_pairs():
                if qp2 is None or rp2 is None:
                    continue
                qb = r.query_sequence[qp2]
                cb, _ = consensus.get(rp2 + 1, (Counter(), Counter()))
                top = cb.most_common(1)
                topb = top[0][0] if top else "?"
                if qb != topb:
                    mm.append((rp2 + 1, topb, qb, r.query_qualities[qp2]))
            print(r.query_name, "start", r.reference_start, "len", r.query_length,
                  "MMcount", len(mm), mm[:12])

# also: how many reads in tumor show "A" at 63614857 or 63614858 (context oddity)?
for p in (POS0 + 1 - 1, POS0 + 2 - 1, POS0 - 2, POS0 - 4, POS0 - 6, POS0 - 8):
    nA = 0
    tot = 0
    for r in bt.fetch(CHROM, p, p + 1):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped:
            continue
        for qp, rp in r.get_aligned_pairs():
            if rp == p and qp is not None:
                tot += 1
                if r.query_sequence[qp] == "A":
                    nA += 1
    print("pos", p + 1, "A-count", nA, "/", tot)