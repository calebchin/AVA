import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access
bt = bam_access.open_tumor()
print("references sample:", bt.references[:5] if hasattr(bt, "references") else None)
print("has_index:", bt.has_index)
try:
    n = sum(1 for _ in bt.fetch("chr8", 112935313, 112935314))
    print("fetch count:", n)
except Exception as e:
    print("fetch err:", type(e).__name__, e)
