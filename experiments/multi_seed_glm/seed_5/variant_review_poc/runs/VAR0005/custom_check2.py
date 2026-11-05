import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_normal
pos = 77541275
fh = open_normal()
for p in range(pos-2, pos+3):
    cnt = collections.Counter()
    for r in fh.fetch("chr3", p-1, p):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped: continue
        for rp, refp in r.get_aligned_pairs(matches_only=True):
            if refp == p-1:
                cnt["N" if r.query_sequence is None else r.query_sequence[rp]] += 1
    print(p, dict(cnt))
print("any alt T reads:", sum(1 for r in fh.fetch("chr3", pos-1, pos)
                             if not r.is_unmapped and r.query_sequence and
                             any(refp == pos-1 for _, refp in r.get_aligned_pairs(matches_only=True) if True) is False))
# explicit: reads carrying T at site
t = 0
for r in fh.fetch("chr3", pos-1, pos):
    if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary: continue
    for rp, refp in r.get_aligned_pairs(matches_only=True):
        if refp == pos-1 and r.query_sequence[rp] == "T":
            t += 1
print("normal T-supporting reads:", t)
