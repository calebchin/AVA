import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts')
from bam_access import open_tumor
names = {'K00139:315:HKKFGBBXX:5:1113:12784:10950',
         'K00139:315:HKKFGBBXX:5:2206:24487:12972',
         'K00139:315:HKKFGBBXX:1:1107:20274:19987'}
pos_m1 = 96869818 - 1
fh = open_tumor()
found = {}
for r in fh.fetch('chr12', 96869000, 96870600):
    if r.query_name in names and not (r.is_secondary or r.is_supplementary):
        found.setdefault(r.query_name, []).append(r)
for n, rs in found.items():
    for r in rs:
        readno = 1 if r.is_read1 else 2
        line = [n, 'read%d' % readno, '+' if r.is_forward else '-', 'span %d-%d' % (r.reference_start+1, r.reference_end), 'mapq', r.mapping_quality, 'tlen', r.template_length]
        for qq, rpo in r.get_aligned_pairs(matches_only=True):
            if rpo == pos_m1:
                line.append('COVERS alt base=%s bq=%d pos=%d len=%d dist_end=%d' % (r.query_sequence[qq].upper(), r.query_qualities[qq], qq, r.query_length, min(qq, r.query_length-1-qq)))
                break
        print(*line)
