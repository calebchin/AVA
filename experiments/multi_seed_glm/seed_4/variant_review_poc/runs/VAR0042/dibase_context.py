import sys, collections
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

CHROM, POS = 'chr8', 134551401
POS0 = POS - 1

def base_at(r, refpos):
    seq, qual = r.query_sequence, r.query_qualities
    p, idx = r.reference_start, 0
    if refpos < p:
        return (None, None)
    for op, ln in r.cigartuples or []:
        if op in (0, 7, 8):
            if p <= refpos < p + ln:
                off = idx + (refpos - p)
                return (seq[off], qual[off] if qual else None)
            p += ln; idx += ln
        elif op == 1:
            idx += ln
        elif op in (2,):
            p += ln
        elif op == 3:
            p += ln
        elif op == 4:
            idx += ln
    return (None, None)

def window_counts(fh, pos_low, pos_high, tag):
    print('==', tag, '==')
    for refpos in range(pos_low, pos_high):
        cons = collections.Counter()
        aq = []
        for r in fh.fetch(CHROM, refpos, refpos + 1):
            if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
                continue
            b, q = base_at(r, refpos)
            if b is None:
                continue
            cons[b] += 1
            if b == 'A' and tag == 'TUMOR':
                aq.append(q)
        print('pos %d (%+d): %s' % (refpos + 1, refpos - POS0, dict(cons)),
              '' if not aq else 'altA BQ: max=%s n=%s' % (max(aq), len(aq)))

fh = open_tumor()
window_counts(fh, POS0 - 3, POS0 + 3, 'TUMOR')
fh2 = open_normal()
window_counts(fh2, POS0 - 2, POS0 + 2, 'NORMAL')

# quality of the offset -1 A base specifically in alt reads (tumor)
print('== tumor alt(-1) read pairs ==')
qs1, qs0 = [], []
for r in fh.fetch(CHROM, POS0, POS0 + 1):
    if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
        continue
    b0, q0 = base_at(r, POS0)
    if b0 == 'A':
        b_1, q_1 = base_at(r, POS0 - 1)
        qs0.append(q0); qs1.append(q_1)
print('alt reads n=%d: BQ at offset 0 median=%s; BQ at offset -1 median=%s min=%s' % (
    len(qs0), sorted(qs0)[len(qs0)//2], sorted(qs1)[len(qs1)//2], min(qs1)))