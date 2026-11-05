import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

pos = 85626698  # 1-based; ref_pos = pos-1 (0-based)
def nm_and_cigar_chars(r):
    """count mismatches between read and reference using aligned pairs"""
    mm=0
    for qp, rp in r.get_aligned_pairs():
        if rp is not None and rp == pos-1: continue  # skip the variant base itself
        if qp is not None and rp is None: mm += 0  # insertion
        elif qp is None and rp is not None: mm += 0  # deletion -> count separately not needed
        elif qp is not None: pass
    return None

def profile(fh, name):
    res={}
    for r in fh.fetch('chr9', pos-1, pos):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        if r.reference_end is None or r.reference_start is None: continue
        if not (r.reference_start < pos <= r.reference_end): continue
        md = r.get_tag('MD') if r.has_tag('MD') else None
        if md is None:
            # fall back: count mismatches via aligned pairs (needs ref seq -> skip)
            print(name, 'no MD tag'); return
        # MD: sum digits => matches run lengths; mismatches are letters
        import re
        mm = len(re.findall(r'[ACGTNacgtn]', md))
        base = None
        for qp, rp in r.get_aligned_pairs():
            if rp == pos-1:
                base = r.query_sequence[qp] if qp is not None else 'del'
                break
        if base is None: continue
        b = base.upper()
        grp = 'ref' if b=='G' else ('alt' if b=='C' else 'other')
        if grp not in res: res[grp]={'n':0,'mm':[]}
        res[grp]['n']+=1
        res[grp]['mm'].append(mm)
    for g,v in res.items():
        mm=sorted(v['mm'])
        print(name, g, 'n=',v['n'], 'mismatches per read: median', mm[len(mm)//2], 'mean', round(sum(mm)/len(mm),2), 'min', mm[0], 'max', mm[-1])

profile(open_tumor(),'TUMOR')
profile(open_normal(),'NORMAL')
