import sys, re
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts')
from bam_access import open_tumor
refpos0 = 85626698-1
fh = open_tumor()
for r in fh.fetch('chr9', refpos0, refpos0+1):
    if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate: continue
    if not (r.reference_start <= refpos0 < r.reference_end): continue
    base=None
    for qp, rp in r.get_aligned_pairs():
        if rp == refpos0:
            base = r.query_sequence[qp]
            break
    if base!='C': continue
    has_del = r.has_tag('MD') and '^' in r.get_tag('MD')
    if has_del: continue
    # check if deletion site 85626685..85626687 is spanned
    spans_del = r.reference_start <= 85626684 and r.reference_end >= 85626688
    print('start', r.reference_start, 'end', r.reference_end, 'spans_del_site', spans_del, 'cigar', r.cigarstring)
