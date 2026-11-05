"""VAR0157 pass 4: baseline statistics for end-clustering and MAPQ at this locus across ALL reads."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, IDX0 = "chr15", 50509430 - 1

for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    fh = opener()
    near30 = near5 = n = 0
    mq_by_base = {}
    off_le7 = {}
    for r in fh.fetch(CHROM, IDX0 - 300, IDX0 + 300):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        left = IDX0 - r.reference_start
        right = (r.reference_end - 1) - IDX0
        if left < 0 or right < 0:
            continue
        if r.is_duplicate:
            continue
        n += 1
        d = min(left, right)
        if d <= 30: near30 += 1
        if d <= 5: near5 += 1
        if d <= 7:
            b = None
            for qpos, rpos in r.get_aligned_pairs(matches_only=True):
                if rpos == IDX0:
                    b = r.query_sequence[qpos]
            off_le7[b] = off_le7.get(b, 0) + 1
        b = None
        for qpos, rpos in r.get_aligned_pairs(matches_only=True):
            if rpos == IDX0:
                b = r.query_sequence[qpos]
        mq_by_base.setdefault(b, []).append(r.mapping_quality)
    print(name, "non-dup primary:", n)
    print("  frac min-end-dist<=30:", round(near30 / n, 3), "<=5:", round(near5 / n, 3))
    print("  reads with end-dist<=7 by base:", off_le7)
    for b, mqs in mq_by_base.items():
        if b is None:
            continue
        import statistics
        print(f"  base {b}: n={len(mqs)} mq_med={statistics.median(mqs)} mq_vals_hist={sorted(set(mqs))} counts={[mqs.count(v) for v in sorted(set(mqs))]}")