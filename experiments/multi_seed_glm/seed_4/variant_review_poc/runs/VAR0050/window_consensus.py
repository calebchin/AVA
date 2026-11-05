import collections, json
sys_path="/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts"
import sys; sys.path.insert(0, sys_path)
from bam_access import open_tumor, open_normal
pos=7587588
res={}
for name,fh in (("tumor",open_tumor()),("normal",open_normal())):
    per=collections.defaultdict(collections.Counter)
    for r in fh.fetch("chr16", pos-1-6, pos-1+6):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate: continue
        if r.mapping_quality < 20: continue
        for ap in r.get_aligned_pairs(matches_only=True):
            rp=ap[1]+1
            if pos-6<=rp<=pos+6:
                per[rp][r.query_sequence[ap[0]]]+=1
    res[name]={rp:dict(c) for rp,c in sorted(per.items())}
print(json.dumps(res,indent=2))
