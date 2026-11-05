import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
POS0 = 7329171
bam = bam_access.open_tumor()
a = next(bam.fetch("chr2", POS0, POS0 + 1))
print("ref_start", a.reference_start, "ref_end", a.reference_end, "cigar", a.cigarstring)
gap = a.get_aligned_pairs(matches_only=True)
print("matches_only len:", len(gap))
print("first 3:", gap[:3], "last 3:", gap[-3:])
allp = a.get_aligned_pairs()
print("all len:", len(allp), "first 3:", allp[:3])