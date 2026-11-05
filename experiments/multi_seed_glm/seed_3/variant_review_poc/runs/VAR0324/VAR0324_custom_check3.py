import sys, re
from collections import Counter
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

pos = 85626698
refpos0 = pos-1

def md_positions(md, start):
    """Return list of (ref_pos, letter) mismatch positions implied by MD string."""
    out=[]
    rp = start
    i=0
    while i < len(md):
        c = md[i]
        if c.isdigit():
            j=i
            while j<len(md) and md[j].isdigit(): j+=1
            rp += int(md[i:j]); i=j
        elif c=='^':
            j=i+1
            while j<len(md) and md[j].isalpha(): j+=1
            rp += (j-i-1); i=j
        else:
            out.append(rp); rp+=1; i+=1
    return out

def profile(fh, name):
    mm_pos=[]
    base_at = []
    for r in fh.fetch('chr9', refpos0, pos):
        if not (r.reference_start < pos <= r.reference_end) or r.is_unmapped: continue
        if r.is_secondary or r.is_supplementary or r.is_duplicate: continue
        if not r.has_tag('MD'): continue
        md = r.get_tag('MD')
        base=None
        for qp, rp in r.get_aligned_pairs():
            if rp == refpos0:
                base = r.query_sequence[qp] if qp is not None else 'del'
                break
        if base is None: continue
        grp = 'ref' if base.upper()=='G' else ('alt' if base.upper()=='C' else 'other')
        positions = md_positions(md, r.reference_start)
        variants = [p for p in positions if p != refpos0]
        mm_pos.append((grp, variants))
        if grp=='alt': base_at.append(base.upper())
    ref_mm = Counter(); alt_mm = Counter()
    for grp,variants in mm_pos:
        for p in variants:
            (ref_mm if grp=='ref' else alt_mm)[p-refpos0] += 1
    print(name, 'per-read alt bases:', Counter(base_at))
    print(name,'MISMATCH offsets relative to variant (offset: n reads):')
    for g,c in (('REF',ref_mm),('ALT',alt_mm)):
        items = sorted(c.items())[:20]
        print('  ',g,'total mm reads', len([1 for grp,v in mm_pos if grp==g.lower() and v]), 'top offsets:', items)

profile(open_tumor(),'TUMOR')
profile(open_normal(),'NORMAL')
