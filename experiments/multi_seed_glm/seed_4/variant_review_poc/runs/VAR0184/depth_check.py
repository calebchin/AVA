import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM = "chr2"
POS0 = 227732225

for name, fh in (("tumor", open_tumor()), ("normal", open_normal())):
    cnt = None
    for col in fh.pileup(CHROM, POS0, POS0 + 1, truncate=True):
        if col.reference_pos == POS0:
            cnt = col.nsegments
    print(name, "pileup depth at site =", cnt)
    fh.close()