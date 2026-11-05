import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts')
from bam_access import open_tumor
pos0 = 105325196
f = open_tumor()
shown = 0
for r in f.fetch("chr10", pos0-45, pos0+46):
    if not (r.reference_start <= pos0 < r.reference_end): continue
    shown += 1
    pairs = r.get_aligned_pairs()
    hit = [(p,q) for p,q in pairs if p == pos0]
    if shown <= 3:
        print("read", shown, r.reference_start, r.reference_end, "hit pairs:", hit, "is_del_attr:", hasattr(r, 'is_del'))
    if shown >= 3: break
f.close()
