import sys, re
from collections import Counter
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts')
from bam_access import open_tumor

pos = 85626698
refpos0 = pos-1
fh = open_tumor()
shown=0
for r in fh.fetch('chr9', refpos0, pos):
    if not (r.reference_start < pos <= r.reference_end) or r.is_unmapped: continue
    if r.is_secondary or r.is_supplementary or r.is_duplicate: continue
    md = r.get_tag('MD') if r.has_tag('MD') else None
    nm = r.get_tag('NM') if r.has_tag('NM') else None
    base=None
    for qp, rp in r.get_aligned_pairs():
        if rp == refpos0:
            base = r.query_sequence[qp] if qp is not None else 'del'
            break
    grp = 'ref' if base and base.upper()=='G' else ('alt' if base and base.upper()=='C' else '?')
    letters = re.findall(r'[A-Za-z\^]+', md) if md else []
    print(grp, 'start',r.reference_start,'NM',nm,'MD',md,'letters',letters, 'is_del_at_site', base in (None,'del'))
    shown+=1
    if shown>=14: break
