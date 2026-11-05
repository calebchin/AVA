import sys, json
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

chrom, pos, ref, alt = 'chr12', 96869818, 'C', 'G'
out = {}

for name, fh in (('tumor', open_tumor()), ('normal', open_normal())):
    recs = []
    for r in fh.fetch(chrom, pos-1, pos):
        if r.is_unmapped or r.is_secondary or r.is_supplementary: continue
        seq = r.query_sequence; quals = r.query_qualities
        for qq, rpo in r.get_aligned_pairs(matches_only=True):
            if rpo == pos-1:
                recs.append(dict(
                    strand='+' if r.is_forward else '-',
                    read1=r.is_read1,
                    mate='-' if r.mate_is_reverse else '+',
                    base=seq[qq].upper(), bq=quals[qq],
                    mapq=r.mapping_quality, start=r.reference_start+1,
                    nm=r.get_tag('NM') if r.has_tag('NM') else None,
                    pos_in_read=qq, read_len=r.query_length,
                    dist_end=min(qq, r.query_length-1-qq),
                    name=r.query_name))
                break
    recs.sort(key=lambda d: d['start'])
    summary = dict(depth=len(recs),
                   ref=sum(1 for d in recs if d['base']==ref),
                   alt=sum(1 for d in recs if d['base']==alt),
                   fwd=sum(1 for d in recs if d['strand']=='+'))
    print('===', name, summary)
    for d in recs:
        if d['base'] != ref:
            print(d)
