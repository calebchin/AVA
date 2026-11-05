import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

POS = 66816932  # 0-based for chr8:66816933
W = 40

for name, fn in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
    fh = fn()
    counts = {}
    nreads = 0
    for r in fh.fetch("chr8", POS - W, POS + W + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or not r.query_sequence:
            continue
        nreads += 1
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if POS - W <= rp <= POS + W:
                b = r.query_sequence[qp].upper()
                counts.setdefault(rp, {})[b] = counts.setdefault(rp, {}).get(b, 0) + 1
    fh.close()
    print(f"== {name} ({nreads} reads) window chr8:{POS-W}-{POS+W}")
    for rp in sorted(counts):
        tot = sum(counts[rp].values())
        nonref = tot - counts[rp].get('C', 0) if rp != POS else None
        s = "".join(sorted(counts[rp]))
        tag = " <== VARIANT" if rp == POS else ""
        print(f"  {rp+1}: tot={tot} {' '.join(k+':'+str(v) for k,v in sorted(counts[rp].items()))}{tag}")