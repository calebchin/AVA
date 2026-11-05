import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor
CHROM, POS = "chr13", 67605863
ZPOS = POS - 1
t = open_tumor()
count = 0
for r in t.fetch(CHROM, ZPOS, ZPOS + 1):
    pairs = dict((qp, rp) for qp, rp in r.get_aligned_pairs())
    qpos = None
    for qp, rp in r.get_aligned_pairs():
        if rp == ZPOS and qp is not None:
            qpos = qp
    if qpos is None:
        continue
    count += 1
    base = r.query_sequence[qpos] if (r.query_sequence and len(r.query_sequence) > qpos) else "N/A"
    if base.upper() == "T":
        print("=== ALT READ ===")
        print("name:", r.query_name, "flag:", r.flag, "mapq:", r.mapping_quality)
        print("cigar:", r.cigarstring)
        print("MD:", r.get_tag("MD") if r.has_tag("MD") else "no-MD-tag")
        print("bq at var:", r.query_qualities[qpos], "bq window:", list(r.query_qualities))
        print("seq:", r.query_sequence)
        print("start:", r.reference_start, "end:", r.reference_end, "mate:", r.next_reference_start)
print("reads with callable base at locus:", count)
