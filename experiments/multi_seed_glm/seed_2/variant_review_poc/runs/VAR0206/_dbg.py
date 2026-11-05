import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
bt = bam_access.open_tumor()
print("refs sample:", bt.references[:5])
reg = list(bt.fetch("chr4", 95717649-250, 95717649+250))
print("n region:", len(reg))
for a in reg[:3]:
    print(a.query_name, a.reference_start, a.reference_end, a.is_reverse)
