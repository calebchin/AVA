import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor
h = open_tumor()
print("--- pileup nofilter at 2919712:")
for pc in h.pileup("chr8", 2919711, 2919712, min_baseq=0, min_mq=0, stepper="nofilter", max_depth=100000):
    print("depth", pc.n, "pos", pc.reference_pos+1)
    for pr in pc.pileups:
        a=pr.alignment
        b = a.query_sequence[pr.query_position] if pr.query_position is not None else None
        print("  ", a.query_name, "qpos", pr.query_position, "base", b, "is_del", pr.is_del, "is_refskip", pr.is_refskip)
        if pr.query_position is not None and b=="T":
            print("     bq", a.query_qualities[pr.query_position], "mapq", a.mapping_quality, "flag", a.flag, "cigar", a.cigarstring)
print("--- pileup default stepper:")
for pc in h.pileup("chr8", 2919711, 2919712, min_baseq=0, min_mq=0, stepper="samtools", max_depth=100000):
    print("depth", pc.n)
    for pr in pc.pileups:
        a=pr.alignment
        b = a.query_sequence[pr.query_position] if pr.query_position is not None else None
        if b=="T": print("  T:", a.query_name, "bq", a.query_qualities[pr.query_position], "flag", a.flag, "cigar", a.cigarstring)
