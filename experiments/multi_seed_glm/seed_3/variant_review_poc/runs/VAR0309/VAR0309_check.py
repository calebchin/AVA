import sys, collections
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

CHROM, POS = 'chr11', 80473017
W = 60  # window around locus

def pileup(bam, name):
    out = {}
    for rec in bam.fetch(CHROM, POS-W, POS+W+1):
        if rec.is_duplicate or rec.is_secondary or rec.is_supplementary or rec.is_unmapped:
            continue
        for qpos, rpos in rec.get_aligned_pairs(matches_only=True):
            if POS-W <= rpos+1 <= POS+W:
                base = rec.query_sequence[qpos]
                bq = rec.query_qualities[qpos]
                out.setdefault(rpos+1, collections.Counter())[base] += 1
    return out

t = pileup(open_tumor(), 'tumor')
n = pileup(open_normal(), 'normal')
print('pos   tumor(counts)          normal(counts)')
for p in sorted(set(t) | set(n)):
    ts = ''.join(k*('' if v==1 else str(v) and str(v)+'') for v,k in ((v,k) for k,v in t.get(p,{}).items())) or ''
    ts = ', '.join(f'{k}:{v}' for k,v in sorted(t.get(p,{}).items()))
    ns = ', '.join(f'{k}:{v}' for k,v in sorted(n.get(p,{}).items()))
    if ts != ns:
        print(f'{p}  T[{ts}]  N[{ns}]')
# count sites where tumor non-ref-like differs from normal consensus
