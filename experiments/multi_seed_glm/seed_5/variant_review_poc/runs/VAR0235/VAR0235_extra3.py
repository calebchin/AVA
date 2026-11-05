import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor
CHROM, POS = "chr12", 11468314
fh = open_tumor()
for r in fh.fetch(CHROM, POS-1, POS+1):
    base = None
    pos = r.get_reference_positions()
    if POS in pos:
        k = pos.index(POS)
        base = (r.query_sequence[k], r.query_qualities[k])
    print(r.query_name, "start=%d end=%d cigar=%s mapq=%d dup=%s rev=%s base@pos=%s NM=%s" % (
        r.reference_start, r.reference_end, r.cigarstring, r.mapping_quality,
        r.is_duplicate, r.is_reverse, base, r.get_tag('NM') if r.has_tag('NM') else None))
