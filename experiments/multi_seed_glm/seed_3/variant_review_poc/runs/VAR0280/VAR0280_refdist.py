import sys, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS0 = "chr11", 1690548  # 0-based site

for name, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
    h = opener()
    hist_fwd = collections.Counter()
    hist_rev = collections.Counter()
    n = 0
    for r in h.fetch(CHROM, POS0, POS0 + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        qpos = rpos = None
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp == POS0:
                qpos, rpos = qp, rp
                break
        if qpos is None:
            continue
        L = r.query_alignment_end - r.query_alignment_start
        right = r.query_alignment_end - 1 - qpos  # distance from aligned-end (right side in ref coords)
        bucket = "fwd" if not r.is_reverse else "rev"
        (hist_fwd if bucket == "fwd" else hist_rev)[right] += 1
        n += 1
    print(f"=== {name} (n={n}) ref+alt distance from ALIGNED right end at site ===")
    print("  fwd:", dict(sorted(hist_fwd.items())))
    print("  rev:", dict(sorted(hist_rev.items())))
    h.close()