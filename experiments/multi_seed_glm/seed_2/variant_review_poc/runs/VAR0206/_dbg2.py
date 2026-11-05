import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
POS0 = 95717649-1
bt = bam_access.open_tumor()
region = list(bt.fetch("chr4", POS0-250, POS0+250))
print("region:", len(region))
sp = [a for a in region if (a.reference_start or 0) <= POS0 < (a.reference_end or 0)]
print("span:", len(sp))
bases = []
for a in sp[:20]:
    for rp, qp in a.get_aligned_pairs():
        if rp == POS0:
            bases.append(a.query_sequence[qp].upper() if qp is not None else None)
            break
print("bases sample:", bases)
