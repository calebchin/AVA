import sys
sys.path.insert(0,'/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts')
from bam_access import open_tumor
tf=open_tumor()
for s in (151033063,151033065):
    s0=s-1
    for r in tf.fetch('chr1',s0,s0+1):
        if r.is_secondary or r.is_supplementary or r.is_duplicate: continue
        for q,ref,refb in r.get_aligned_pairs(with_seq=True):
            if q is not None and ref==s0:
                if r.query_sequence[q]=='C':
                    print(s, r.query_name, "flag",r.flag,"start",r.reference_start+1,"end",r.reference_end,"NM",r.get_tag('NM') if r.has_tag('NM') else '?')
                break
tf.close()
