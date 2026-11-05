import sys, re
from collections import Counter
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

refpos0 = 85626698-1
DEL_UPSTREAM = None  # will detect: deletion end position (refpos before variant)

def profile(fh, name):
    cigs = Counter(); md_dels = Counter(); del_at_site=0
    for r in fh.fetch('chr9', refpos0, pos_offset):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate: continue
        if not (r.reference_start < refpos0 <= r.reference_end): continue
        base=None
        for qp, rp in r.get_aligned_pairs():
            if rp == refpos0:
                base = r.query_sequence[qp] if qp is not None else 'del'
                break
        grp = 'ref(G)' if base=='G' else ('alt(C)' if base=='C' else str(base))
        if base in (None,'del'): del_at_site+=1
        if r.has_tag('MD'):
            md = r.get_tag('MD')
            m = re.search(r'\^[ACGTN]+', md)
            if m:
                # compute deletion start refpos
                pre = m.start()
                # walk md to find refpos at m.start()
                rp = r.reference_start; i=0
                while i < pre:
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
                        rp+=1; i+=1
                md_dels[(grp, rp, rp-refpos0)] += 1
        else:
            md_dels[(grp,'noMD',0)]+=0
    print(name, 'del-or-skip at site:', del_at_site)
    for k,v in sorted(md_dels.items(), key=lambda x:-x[1]):
        print('  ', k, 'n=', v)

pos = 85626698
# fetch wider to catch deletions near site in reads covering the site
fh=open_tumor(); refpos0=85626698-1

def scan(fh, name):
    from collections import defaultdict
    res = defaultdict(Counter)
    for r in fh.fetch('chr9', refpos0, refpos0+1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate: continue
        if not (r.reference_start <= refpos0 < r.reference_end): continue
        seq=r.query_sequence
        base=None
        for qp, rp in r.get_aligned_pairs():
            if rp == refpos0:
                base = seq[qp] if qp is not None else 'del'
                break
        if base is None: continue
        grp = 'G' if base=='G' else ('C' if base=='C' else 'other:'+str(base))
        if not r.has_tag('MD'): continue
        md=r.get_tag('MD')
        # deletions anywhere in read: their ref span
        rp=r.reference_start; i=0
        while i<len(md):
            c=md[i]
            if c.isdigit():
                j=i
                while j<len(md) and md[j].isdigit(): j+=1
                rp+=int(md[i:j]); i=j
            elif c=='^':
                j=i+1
                while j<len(md) and md[j].isalpha(): j+=1
                L=j-i-1
                res[grp][(rp, L)] += 1
                rp+=L; i=j
            else:
                res[grp]['SNV@'+str(rp-refpos0)+"ref"+c]+=1
                rp+=1; i+=1
    print(name)
    for g,c in res.items():
        print('  group',g,':')
        for k,v in c.most_common(8):
            print('    ',k,'x',v)

scan(open_tumor(),'TUMOR')
scan(open_normal(),'NORMAL')
