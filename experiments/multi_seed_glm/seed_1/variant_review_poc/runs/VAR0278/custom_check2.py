import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor

CHROM, POS, POS0 = "chr1", 181295046, 181295045
ALT = "C"

fh = open_tumor()
with fh:
    col = fh.pileup(CHROM, POS0, POS0+1, stepper="nofilter", min_baseq=0, min_mq=0, truncate=True)
    for p in col:
        if p.reference_pos != POS0: continue
        for r in p.pileups:
            a = r.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate: continue
            if r.query_position is None: continue
            if a.query_sequence[r.query_position] == ALT:
                md = a.get_tag("MD") if a.has_tag("MD") else "NO_MD"
                print("alt read: mapq=%2d strand=%s NM=%s MD=%s" % (a.mapping_quality, "-" if a.is_reverse else "+", a.get_tag("NM") if a.has_tag("NM") else "?", md))
