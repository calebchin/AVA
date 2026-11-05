import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor
fh = open_tumor()
n = 0
for read in fh.fetch("chr18", 54239070, 54239150):
    n += 1
    if n <= 3:
        print("ref_start", read.reference_start, "fwd", read.is_forward, "pairs_sample", read.get_aligned_pairs(matches_only=True)[:5], "rlen", read.query_length)
print("n_reads", n)
