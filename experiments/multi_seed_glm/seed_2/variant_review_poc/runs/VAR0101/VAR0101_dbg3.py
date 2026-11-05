import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
POS0 = 241193888
bt = bam_access.open_tumor()
reads = list(bt.fetch("chr2", POS0, POS0+1))
a = reads[0]
print("name", a.query_name, "start", a.reference_start, "end", a.reference_end, "cigar", a.cigarstring, "qlen", a.query_length)
pairs = a.get_aligned_pairs(matches_only=True)
print("pairs(len):", len(pairs))
ps_all = a.get_aligned_pairs()
print("all pairs len:", len(ps_all))
print("first 3 aligned:", pairs[:3])
poss = [rp for rp, q in pairs]
# brute force scan around POS0
near = [ (rp,q) for rp,q in pairs if rp is not None and abs(rp-POS0)<5 ]
print("near pairs:", near)
print("min rp:", min(poss) if poss else None, "max rp:", max(poss) if poss else None)
print("POS0 in poss:", POS0 in poss)
print(str(a))
bt.close()
