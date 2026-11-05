import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor

chrom, pos = "chr11", 1873867
locus0 = pos - 1
fh = open_tumor()

print("CIGARs and flags for every overlapping read (all 40):")
for r in fh.fetch(chrom, locus0 - 15, locus0 + 15):
    if r.is_unmapped:
        continue
    starts_at_locus = (r.reference_start == locus0)
    print("%s flag=%4d start=%d cigar=%-16s len=%3d mq=%2d nm=%s %s" % (
        r.query_name[:34], r.flag, r.reference_start, r.cigarstring,
        r.query_length, r.mapping_quality,
        r.get_tag("NM") if r.has_tag("NM") else "NA",
        "** STARTS AT LOCUS **" if starts_at_locus else ""))