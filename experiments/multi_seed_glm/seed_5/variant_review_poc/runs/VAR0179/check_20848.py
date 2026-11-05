import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor
h = open_tumor()
for a in h.fetch("chr8", 2919705, 2919720):
    if "20848" in a.query_name or "34455" in a.query_name:
        print(a.query_name, "cigar", a.cigarstring, "flag", a.flag, "is_rev", a.is_reverse,
              "start0", a.reference_start, "end0", a.reference_end, "len", a.query_length,
              "dup", a.is_duplicate, "secondary", a.is_secondary, "supp", a.is_supplementary,
              "qcfail", a.is_qcfail, "mq", a.mapping_quality)
        refpos = a.get_reference_positions(full_length=True)
        for i, rp in enumerate(refpos):
            if 2919705 <= (rp or -1) <= 2919715:
                print("   qidx", i, "ref", (rp+1) if rp is not None else None,
                      "base", a.query_sequence[i], "bq", a.query_qualities[i])
