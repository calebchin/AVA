# Custom extra view for VAR0211 (blind, read-level only).
# - Mismatch profile of the 6 alt reads within +-30bp (are other bases also off?)
# - Mini-pileup of non-ref counts at nearby positions (context / neighbors)
import sys, collections
WDIR = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0211/VAR0211_extractor.py"
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr3", 131680246, "A", "T"
idx0 = POS - 1

tf = open_tumor()
nf = open_normal()

def pileup_window(handle, halfwin=30):
    counts = {}  # pos0 -> Counter
    for p in handle.pileup(contig=CHROM, start=idx0 - halfwin, end=idx0 + halfwin):
        c = collections.Counter()
        for r in p.pileups:
            if r.is_del or r.is_refskip:
                c["del/skip"] += 1
                continue
            q = r.alignment.query_sequence
            bq = r.alignment.query_qualities
            qi = r.query_position
            base = q[qi] if qi is not None and q is not None else "N"
            qual = bq[qi] if bq is not None and qi is not None else 0
            c[base] += 1
            c[(base, qual)] += 1  # keep qual detail separately
        counts[p.reference_pos] = c
    return counts

print("=== TUMOR neighboring non-ref counts (window +-(30bp), ref-count>0) ===")
counts = pileup_window(tf)
for pos in sorted(counts):
    c = counts[pos]
    total = sum(v for k, v in c.items() if isinstance(k, str))
    refbase = REF if pos == idx0 else "N"
    for b in "ACTG":
        n = c.get(b, 0)
        if n and not (b == "A"):
            quals = sorted(q for k, v in c.items() if isinstance(k, tuple) and k[0] == b for q in [k[1]] * v)
            print(f"  pos={pos + 1} non_ref={b} n={n}/{total} bQ={quals[:8]}")
print(f"  target pos={POS} counter: A={c.get('A',0)}")
tgt = counts.get(idx0)

print("=== NORMAL neighboring non-ref counts ===")
nc_counts = pileup_window(nf)
nref_ct = 0
for pos in sorted(nc_counts):
    c = nc_counts[pos]
    for b in "ACTG":
        n = c.get(b, 0)
        if n:
            print(f"  pos={pos + 1} non_ref={b} n={n}")

tf.close(); nf.close()