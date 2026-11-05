import sys, json, math
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal
from collections import Counter

POS = 63241221
REF = 'G'
ALT = 'A'
out = {}

for name, opener in (('tumor', open_tumor), ('normal', open_normal)):
    fh = opener()
    counts = {}
    for p in range(POS - 12, POS + 13):
        counts[p] = Counter()
    for read in fh.fetch('chr11', POS - 12, POS + 13):
        if read.is_unmapped or read.is_duplicate or read.is_secondary or read.is_supplementary:
            continue
        for qr, ref in read.get_aligned_pairs(matches_only=True):
            if ref is None or qr is None:
                continue
            p1 = ref + 1  # 1-based reference position
            if POS - 12 <= p1 <= POS + 12:
                b = read.query_sequence[qr]
                q = read.query_qualities[qr] if read.query_qualities is not None else 0
                counts[p1][b] += 1
                counts[p1][('bad' if q < 20 else 'ok')] += 0  # keep counter shape simple
    lows = {}
    for p in range(POS - 12, POS + 13):
        c = counts[p]
        tot = sum(v for k, v in c.items() if isinstance(k, str) and k != 'bad')
        refc = c[REF]
        altc = c[ALT]
        other = tot - refc - altc
        lows[p] = {'depth': tot, 'ref': refc, f'alt_{ALT}': altc, 'other': other}
    out[name] = lows
    fh.close()

# binomial p-value: observing 0 alt reads in normal if truth were germline het (p=0.5), and
# p-value for normal seeing 0 alt reads at the observed tumor VAF under tumor-derived contamination
t_vaf = 0.188
pn_germline = 1 - math.exp(0 * math.log(0.5))  # placeholder replaced below
p0 = (1 - 0.5) ** 67  # germline het absent
p_cont = (1 - t_vaf) ** 67  # if normal had same VAF as tumor
summary = {
    'normal_p_zero_alt_if_germline_het': p0,
    'normal_p_zero_alt_if_VAF_like_tumor': p_cont,
    'neighboring_positions': out,
}
with open('/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0171/custom_features.json', 'w') as f:
    json.dump(summary, f, indent=2)
print('germline-het p-zero:', p0)
print('tumor-VAF-contam p-zero:', p_cont)
for s in out:
    flag = [(p, v) for p, v in out[s].items() if p != POS and v['other'] > 0]
    print(s, 'positions with non-ref/non-alt bases nearby:', flag if flag else 'none')