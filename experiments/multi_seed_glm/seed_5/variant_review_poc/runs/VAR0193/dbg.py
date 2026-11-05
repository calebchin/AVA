import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts')
from bam_access import open_tumor
pos0 = 105325196
f = open_tumor()
n = 0
for r in f.fetch("chr10", pos0-45, pos0+46):
    n += 1
    if n > 4: break
    print("start", r.reference_start, "end", r.reference_end, "seq?", r.query_sequence is not None)
    pairs = r.get_aligned_pairs()
    hits = [(p,q) for p,q in pairs if p is not None and pos0-2 <= p <= pos0+2]
    print("  pairs near pos0:", hits)
f.close()
