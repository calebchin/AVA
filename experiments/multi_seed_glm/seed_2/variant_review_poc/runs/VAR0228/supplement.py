import sys, json
from collections import defaultdict

sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

CHROM, POS0 = 'chr22', 17037972
FLANK = 50
W0, W1 = POS0 - FLANK, POS0 + FLANK + 1

counts = {
    'tumor': defaultdict(lambda: defaultdict(int)),
    'normal': defaultdict(lambda: defaultdict(int)),
}

for name, bam in [('tumor', open_tumor()), ('normal', open_normal())]:
    for r in bam.fetch(CHROM, W0, W1):
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        seq, q = r.query_sequence, r.query_qualities
        for qp, bp in r.get_aligned_pairs(matches_only=True):
            if bp is None or not (W0 <= bp < W1):
                continue
            base = seq[qp] if qp < len(seq) else 'X'
            if base not in 'ACGT':
                base = 'X'
            bq = q[qp] if q is not None else 0
            if q is not None and bq < 13:
                continue
            counts[name][bp][base] += 1

res = {}
for name in ('tumor', 'normal'):
    per_pos = []
    for p in sorted(counts[name]):
        c = counts[name][p]
        cov = sum(c.values())
        best = max('ACGT', key=lambda b: c[b])
        noncons = cov - c[best]
        row = {'pos': p + 1, 'cov': cov, 'best': best, 'noncons': noncons}
        if c[best] / cov < 0.95:
            row['counts'] = dict(c)
        per_pos.append(row)
    site = next(r for r in per_pos if r['pos'] == POS0 + 1)
    nb = [r for r in per_pos if r['noncons'] > 0 and r['pos'] != POS0 + 1]
    res[name] = {
        'variant_site': site,
        'positions_with_nonconsensus': nb,
        'max_neighbor_noncons_frac': max((r['noncons'] / r['cov'] for r in nb), default=0.0),
    }

extra = {'flank_halfwidth': FLANK, 'supp': res}
with open('/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0228/supplement.json', 'w') as f:
    json.dump(extra, f, indent=2)
print(json.dumps(extra, indent=2))