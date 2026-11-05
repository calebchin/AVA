#!/usr/bin/env python
"""Per-column confident-mismatch counts in +-30 window, tumor vs normal."""
import sys
from collections import Counter, defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr1", 89392027 - 1
WIN = 30

def profile(bam):
    per_col = defaultdict(lambda: defaultdict(list))  # pos -> base -> [(bq, name)]
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        for pr in col.pileups:
            a = pr.alignment; q = pr.query_position
            if q is None or a.query_sequence is None: continue
            b = a.query_sequence[q].upper()
            bq = int(a.query_qualities[q]) if a.query_qualities else 0
            per_col[p][b].append((bq, a.query_name))
    depth = {p: sum(len(v) for v in per_col[p].values()) for p in per_col}
    return per_col, depth

t_bam = bam_access.open_tumor(); n_bam = bam_access.open_normal()
t_per_col, t_depth = profile(t_bam)
n_per_col, n_depth = profile(n_bam)

print(f"{'pos_off':>8} {'col':>8} 'majority' 'depth_t/n' 'counts_t' 'BQ_list_t' 'counts_n' 'BQ_list_n'")
for p in range(POS0 - WIN, POS0 + WIN + 1):
    tc = t_per_col.get(p, {}); nc = n_per_col.get(p, {})
    t_counts = {b: len(v) for b, v in tc.items()}
    n_counts = {b: len(v) for b, v in nc.items()}
    maj_t = t_counts and max(t_counts.items(), key=lambda kv: kv[1])[0]
    maj_n = n_counts and max(n_counts.items(), key=lambda kv: kv[1])[0]
    if sum(t_counts.values()) < 20: continue
    # non-majority reads with BQ>=25 in tumor
    alt_rows_t = [(b, len(v), sorted(bq for bq, _ in v)[0]) for b, v in tc.items() if b != maj_t and len(v) >= 2]
    alt_rows_n = [(b, len(v), sorted(bq for bq,_ in v)[0]) for b, v in nc.items() if b != maj_n and len(v) >= 2]
    flag = ""
    if alt_rows_t or alt_rows_n:
        flag = "  <== non-ref support"
        print(f"{p-POS0:+4d}{p:>6} maj(maj_t) dt={t_depth.get(p)} dn={n_depth.get(p)} tumor_alts={alt_rows_t} normal_alts={alt_rows_n}{flag}")
    # also low-BQ singletons count
t_bam.close(); n_bam.close()

# Detail: for each non-majority base at each column in tumor with count>=2, show BQs and whether normal agrees
print("\n== Detail: columns with >=2 non-majority reads in tumor (BQ>=15)")
for p in range(POS0 - WIN, POS0 + WIN + 1):
    tc = t_per_col.get(p, {}); nc = n_per_col.get(p, {})
    t_counts = {b: len(v) for b, v in tc.items()}
    if not t_counts: continue
    maj_t = max(t_counts.items(), key=lambda kv: kv[1])[0]
    for b, v in tc.items():
        if b == maj_t: continue
        bqs = sorted((bq for bq, _ in v), reverse=True)
        strong = [(bq, nm) for bq, nm in v if bq >= 15]
        if len(strong) >= 2:
            n_counts = {bb: len(vv) for bb, vv in nc.items()}
            n_maj = max(n_counts.items(), key=lambda kv: kv[1])[0] if n_counts else None
            n_b_at = nc.get(b, [])
            print(f"  {p-POS0:+4d} (col {p}) ref-majority={maj_t} alt-base={b}: tumor n={len(strong)} bqs={[x[0] for x in sorted(strong, reverse=True)]} | normal same-base n={len(n_b_at)} bqs={[x[0] for x in sorted(n_b_at, reverse=True)]} normal_depth={n_depth.get(p)}")
t_bam.close(); n_bam.close()