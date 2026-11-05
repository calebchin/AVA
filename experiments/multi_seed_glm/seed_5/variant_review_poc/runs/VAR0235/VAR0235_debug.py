import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor
CHROM, POS = "chr12", 11468314
fh = open_tumor()
c = collections.Counter(); n=0
for r in fh.fetch(CHROM, POS, POS+1):
    n += 1
    pmap = {refp: qi for refp, qi in r.get_aligned_pairs(matches_only=True)}
    ok = POS in pmap
    b = r.query_sequence[pmap[POS]] if ok else None
    c[(ok, b)] += 1
print("fetch(POS,POS+1):", n, dict(c))
# MD parse check
def parse_md(md):
    res=[]; off=0; num=''
    i=0
    while i < len(md):
        ch=md[i]
        if ch.isdigit(): num+=ch
        else:
            off += int(num) if num else 0; num=''
            if ch=='^':
                j=i+1; d=''
                while j<len(md) and md[j].isalpha(): d+=md[j]; j+=1
                res.append((off,'DEL'+d)); off+=len(d); i=j; continue
            res.append((off,ch)); off+=1
        i+=1
    return res
for r in fh.fetch(CHROM, POS, POS+1):
    if r.has_tag('MD') and r.get_tag('MD')=='36C99A12':
        print(r.query_name, parse_md(r.get_tag('MD')), "start", r.reference_start)
        break
