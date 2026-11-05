import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts')
from bam_access import open_tumor

names = {'K00139:315:HKKFGBBXX:5:1113:12784:10950',
         'K00139:315:HKKFGBBXX:5:2206:24487:12972',
         'K00139:315:HKKFGBBXX:1:1107:20274:19987'}
pos_m1 = 96869818 - 1
pos = pos_m1 + 1
fh = open_tumor()
for r in fh.fetch('chr12', 96869650, 96869990):
    if r.query_name in names and not (r.is_secondary or r.is_supplementary):
        readno = 1 if r.is_read1 else 2
        print(r.query_name, 'read%d' % readno, 'strand', '+' if r.is_forward else '-',
              'span', r.reference_start+1, '-', r.reference_end, 'mapq', r.mapping_quality, 'flag', r.flag)
        for qq, rpo in r.get_aligned_pairs(matches_only=True):
            if rpo == pos_m1:
                print('   COVERS alt pos: base', r.query_sequence[qq].upper(), 'bq', r.query_qualities[qq],
                      'pos_in_read', qq, 'read_len', r.query_length, 'dist_end', min(qq, r.query_length-1-qq))
                break
        else:
            print('   does NOT cover alt pos')
fwd_r1 = fwd_r2 = rev_r1 = rev_r2 = 0
for r in fh.fetch('chr12', pos_m1, pos):
    if r.is_secondary or r.is_supplementary or r.is_unmapped: continue
    if r.is_forward and r.is_read1: fwd_r1 += 1
    elif r.is_forward: fwd_r2 += 1
    elif r.is_read1: rev_r1 += 1
    else: rev_r2 += 1
print('site orientation: fwd_r1=%d fwd_r2=%d rev_r1=%d rev_r2=%d' % (fwd_r1, fwd_r2, rev_r1, rev_r2))
