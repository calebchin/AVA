import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts')
from bam_access import open_tumor
pos0 = 105325196
f = open_tumor()
for r in f.fetch("chr10", pos0-45, pos0+46):
    if not (r.reference_start <= pos0 < r.reference_end): continue
    pairs = list(r.get_aligned_pairs())
    print("start", r.reference_start, "end", r.reference_end, "npairs", len(pairs))
    print("first3", pairs[:3])
    print("last3", pairs[-3:])
    break
f.close()
