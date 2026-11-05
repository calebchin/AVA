import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
bam = bam_access.open_tumor()
raw = list(bam.fetch("chr2", 7329172 - 1, 7329172))
print("fetch raw count:", len(raw))
it = bam.fetch("chr2", 7329172 - 1, 7329172)
first = next(iter(it), None)
if first is not None:
    print("first read:", first.query_name, first.reference_start, first.reference_end, first.cigarstring)
print("nreferences:", bam.nreferences)