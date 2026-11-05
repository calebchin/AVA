import sys, collections
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

POS = 158420231  # 0-based for 1-based chr5:158420232
W = 40

for name, fh in [('tumor', open_tumor()), ('normal', open_normal())]:
    per_pos = collections.defaultdict(collections.Counter)
    for r in fh.fetch('chr5', POS - W, POS + W + 1):
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        seq = r.query_sequence
        if not seq:
            continue
        for rp, qp in r.get_aligned_pairs(matches_only=True):
            if rp is None or qp is None:
                continue
            if abs(rp - POS) <= W:
                per_pos[rp][seq[qp]] += 1
    print("==", name)
    for offset in range(-3, 4):
        rp = POS + offset
        dist = per_pos.get(rp, {})
        tot = sum(dist.values())
        top = dist.most_common()
        print(f"  1-based {rp+1} (offset {offset:+d}): total={tot} " + " ".join(f"{b}:{c}" for b, c in top))
