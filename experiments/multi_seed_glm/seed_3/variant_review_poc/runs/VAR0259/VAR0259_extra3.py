import sys
from collections import Counter
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = 'chr2', 54913691, 'G', 'T'
pos0 = POS - 1
th = open_tumor()
reads = list(th.fetch(CHROM, POS-40, POS+40))

# get reference sequence via the header-independent way: use get_reference_sequence if available
refseq = None
try:
    refseq = th.get_reference_sequence(CHROM, POS-40-1, POS+40)
    print('ref window[40bp each side]:', refseq[0:40], 'ALTBASE=', refseq[40], refseq[41:81])
except Exception as e:
    print('no refseq:', e)

# For reads covering the site: list their mismatch positions relative to reference
def mism_profile(r):
    mm = []
    for qpos, rpos in r.get_aligned_pairs(matches_only=True):
        if rpos is None: continue
        if rpos < POS-40-1 or rpos > POS+40: continue
        refb = refseq[rpos - (POS-41)]
        qb = r.query_sequence[qpos].upper()
        if refb and refb.upper() != qb:
            mm.append((rpos - (POS-1), (refb+qb), r.query_qualities[qpos]))
    return mm

print('--- ALT reads (forward-only) mismatch profile within 40bp window:')
for r in reads:
    if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate: continue
    if not (r.reference_start <= pos0 < r.reference_end): continue
    off = pos0 - r.reference_start
    if r.query_sequence[off].upper() != ALT: continue
    print('  %s strand=%s mapq=%d bq=%d start=%d len=%d: %s' % (r.query_name, '+' if not r.is_reverse else '-', r.mapq, r.query_qualities[off], r.reference_start, r.query_length, mism_profile(r)))

# forward-strand mis-call rate across the window in ref reads (error cluster check)
err = Counter()
nread = 0
for r in reads:
    if r.is_unmapped or r.is_secondary or r.is_supplementary: continue
    if r.reference_start <= pos0 < r.reference_end: nread += 1
    for qpos, rpos in r.get_aligned_pairs(matches_only=True):
        if rpos is None: continue
        rel = rpos - (POS-41)
        if rel < 0 or rel >= len(refseq): continue
        refb = refseq[rel].upper()
        qb = r.query_sequence[qpos].upper()
        if qb != refb:
            err[(rel, refb+'>'+qb)] += 1
print('--- window mismatch counts (base, ref>alt):', sorted(err.items()))
print('primary reads spanning site:', nread)

# local sequence context around variant (ref)
print('--- 10bp context (variant in brackets):', refseq[30:40]+'['+refseq[40]+']'+refseq[41:50])

# same check in normal: how many reads show the exact alt in a window
nh = open_normal()
nreads = list(nh.fetch(CHROM, POS-40, POS+40))
alt_normal = 0
depth_n = 0
for r in nreads:
    if r.is_unmapped or r.is_secondary or r.is_supplementary: continue
    if not (r.reference_start <= pos0 < r.reference_end): continue
    off = pos0 - r.reference_start
    depth_n += 1
    if r.query_sequence[off].upper() == ALT: alt_normal += 1
print('NORMAL: depth=%d alt=%d' % (depth_n, alt_normal))
