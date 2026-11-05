"""Window scan +/-150bp: per-position non-ref counts by strand in tumor (context for damage/bias)."""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHR, CENTER = "chr2", 42934940  # 0-based
LO, HI = CENTER - 150, CENTER + 150

def scan(sample, handle):
    handle.reset()
    counts = {}  # pos -> {base: (n_fwd, n_rev, maxbq, total)}
    for r in handle.fetch(CHR, LO, HI):
        if r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        for qpos, rpos in r.get_aligned_pairs(matches_only=True):
            if rpos < LO or rpos >= HI:
                continue
            b = r.query_sequence[qpos]
            d = counts.setdefault(rpos, collections.defaultdict(lambda: [0, 0, 0, 0]))
            d[b][0 if not r.is_reverse else 1] += 1
            d[b][2] = max(d[b][2], r.query_qualities[qpos])
            d[b][3] += 1
    print(f"===== {sample}: positions with non-ref bases (depth>=10) =====")
    for pos in sorted(counts):
        d = counts[pos]
        tot = sum(v[3] for v in d.values())
        if tot < 10:
            continue
        ref = max(d, key=lambda b: d[b][3])
        for b, v in d.items():
            if b != ref:
                print(f"  pos {pos+1}: {ref}>{b} count={v[3]}/{tot} vaf={v[3]/tot:.3f} "
                      f"fwd/rev={v[0]}/{v[1]} maxBQ={v[2]}")

scan("TUMOR", open_tumor())
scan("NORMAL", open_normal())