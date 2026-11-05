import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access, re

CHROM, POS1, REF, ALT = "chr19", 11556735, "T", "C"
POS0 = POS1 - 1
bam = bam_access.open_tumor()
n = 0
for a in bam.fetch(CHROM, POS0 - 5, POS0 + 6):
    n += 1
    print(a.query_name, a.reference_start, a.reference_end, a.cigarstring,
          "MD" if a.has_tag("MD") else "noMD", a.get_tag("NM") if a.has_tag("NM") else "?")
print("total fetched:", n)