import sys
import json
import collections

sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

CHROM = 'chr12'
POS = 106452675  # 1-based
ZERO = POS - 1

def pileup(sample, start, end):
    """Zero-based [start,end) window. Returns per-base counts {base: n, other: n}."""
    fh = open_tumor() if sample == 'tumor' else open_normal()
    out = {}
    for pi in range(start, end):
        cnt = collections.Counter()
        for r in fh.fetch(CHROM, pi, pi + 1):
            if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
                continue
            found = False
            for rp, qp in r.get_aligned_pairs(matches_only=True):
                if rp == pi:
                    refpos, qpos = rp, qp
                    found = True
                    break
            if not found:
                continue
            b = r.query_sequence[qpos]
            cnt[b] += 1
        out[pi + 1] = dict(cnt)
    fh.close()
    return out

res = {'window_tumor': pileup('tumor', ZERO - 15, ZERO + 15), 'window_normal': pileup('normal', ZERO - 15, ZERO + 15)}
json.dump(res, open('/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0220/custom_window.json', 'w'), indent=1)
print('done')

# alt read mismatch profile
fh = open_tumor()
alt_reads = []
for r in fh.fetch(CHROM, ZERO, ZERO + 1):
    if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
        continue
    found = False
    for rp, qp in r.get_aligned_pairs(matches_only=True):
        if rp == ZERO:
            found = True
            break
    if not found:
        continue
    q = r.query_sequence[qp]
    if q == 'G':
        alt_reads.append(r)

mm_near = []
for r in alt_reads:
    d = 0
    for rp, qp, refb in r.get_aligned_pairs(with_seq=True):
        if rp is None:
            continue
        if qp is None:
            continue
        qb = r.query_sequence[qp]
        if qb.upper() != refb.upper():
            d += 1
    mm_near.append(d)
res['alt_reads_full_nm_redone'] = mm_near
json.dump(res, open('/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0220/custom_window.json', 'w'), indent=1)
print('alt reads:', len(alt_reads), 'full-read mismatch+variant counts:', mm_near)
# note: for an alt read, one mismatch is the variant itself; NM≈2 expected if only variant.
fh.close()

# normal alt count re-check with looser filtering
fn = open_normal()
c = collections.Counter()
tot = 0
for r in fn.fetch(CHROM, ZERO, ZERO + 1):
    if r.is_duplicate or r.is_secondary or r.is_supplementary:
        continue
    tot += 1
    for rp, qp in r.get_aligned_pairs(matches_only=True):
        if rp == ZERO:
            c[r.query_sequence[qp]] += 1
            break
print('normal total', tot, dict(c))