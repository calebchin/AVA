"""VAR0249 pass 4: mismatch-vs-consensus rate by distance-to-sequencing-3'-end across
a +-25bp window. Tests whether 'last cycles' are systematically error-prone on these reads."""
import sys
from collections import Counter, defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr9", 131328480
W = 25
for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    reads = [r for r in bam.fetch(CHROM, POS - 1 - W, POS + W)
             if not (r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary)]
    cells = []  # (refpos, base, d3, bq)
    for r in reads:
        rp = r.get_reference_positions(full_length=True)
        L = r.query_length
        fwd = not r.is_reverse
        for i, p in enumerate(rp):
            if p is None:
                continue
            if POS - W - 1 <= p < POS + W:
                # query_sequence/full_length alignment: insertion handling ignored (rare here)
                if r.query_sequence is None or i >= len(r.query_sequence):
                    continue
                d3 = (L - 1 - i) if fwd else i  # distance to sequencing 3' (last cycle) end
                cells.append((p, r.query_sequence[i], d3, r.query_qualities[i]))
    # consensus per position (bases only)
    bypos = defaultdict(list)
    for p, b, d3, q in cells:
        if b in "ACGT":
            bypos[p].append(b)
    cons = {p: Counter(v).most_common(1)[0][0] for p, v in bypos.items()
            if sum(Counter(v).values()) >= 10}
    # tabulate by d3 bucket
    agg = defaultdict(lambda: [0, 0, Counter(), [], []])  # d3 -> [n, mism, wrongbase, bqs, readlens?]
    for p, b, d3, q in cells:
        if p not in cons:
            continue
        a = agg[d3]
        a[0] += 1
        if b != cons[p]:
            a[1] += 1
            a[2][b] += 1
        a[3].append(q)
    print("==", name, "== consensus-window positions:", len(cons))
    for d3 in sorted(agg):
        if 0 <= d3 <= 12:
            n, m, wc, qs, _ = agg[d3]
            print(f"d3={d3:3d} n={n:5d} mism={m:4d} rate={m/n if n else 0:6.4f} "
                  f"wrong={dict(wc)} medBQ={sorted(qs)[len(qs)//2] if qs else None}")
    bam.close()