import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

pos = 85626698  # 1-based
def profile(fh, name):
    refb=altb=other=0
    ref=[]; alt=[]
    ref_nm=[]; alt_nm=[]; ref_end=[]; alt_end=[]
    for r in fh.fetch('chr9', pos-1, pos):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        if r.reference_end is None or r.reference_start is None: continue
        if not (r.reference_start < pos <= r.reference_end): continue
        seq = r.query_sequence
        qual = r.query_qualities
        base=None
        for qp, rp in r.get_aligned_pairs():
            if rp == pos-1:
                if qp is None: base='del'
                else: base=seq[qp]
                break
        if base is None: continue
        b = base.upper()
        grp = None
        if b=='G': grp=ref; refb+=1
        elif b=='C': grp=alt; altb+=1
        else: other+=1
        if grp and r.has_tag('NM'):
            grp.append(r.get_tag('NM'))
            if grp is ref:
                ref_end.append(min(pos-1-r.reference_start, r.reference_end-pos))
            else:
                alt_end.append(min(pos-1-r.reference_start, r.reference_end-pos))
    print(name, 'ref(G)=',refb,'alt(C)=',altb,'other=',other)
    def stats(lst,label):
        if lst:
            lst2=sorted(lst)
            print(name,label,'median',lst2[len(lst2)//2],'mean',round(sum(lst2)/len(lst2),2),'min',lst2[0],'max',lst2[-1])
        else:
            print(name,label,'n/a')
    stats(ref_nm,'ref NM'); stats(alt_nm,'alt NM')
    stats(ref_end,'ref end-dist'); stats(alt_end,'alt end-dist')

profile(open_tumor(),'TUMOR')
profile(open_normal(),'NORMAL')
