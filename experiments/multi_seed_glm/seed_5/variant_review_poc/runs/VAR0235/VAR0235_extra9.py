import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor
CHROM, POS = "chr12", 11468314
fh = open_tumor()
for r in fh.fetch(CHROM, POS-250, POS+250):
    if r.query_name.endswith('16996:19934') and r.reference_length > 100:
        print("tags:", r.get_tags())
        print("cigar:", r.cigarstring)
        print("len", len(r.query_sequence), "reflen", r.reference_length, "inferlen", r.infer_query_length())
        print("seq:", r.query_sequence)
        break
