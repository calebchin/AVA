import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor
h = open_tumor()
for a in h.fetch("chr8", 2919705, 2919760):
    if "20848" in a.query_name or "34455" in a.query_name or "9052" in a.query_name:
        print(a.query_name, a.cigarstring, "len", a.query_length, "flag", a.flag)
        print("  mate:", a.next_reference_name, a.next_reference_start+1, "proper", a.is_proper_pair)
        # bases around pos
        import pysam
        for pc in h.pileup("chr8", 2919710, 2919715, min_baseq=0, min_mq=0, stepper="nofilter"):
            for pr in pc.pileups:
                if a.query_name == pr.alignment.query_name:
                    print("  pileup", pc.reference_pos+1, "base", (pr.alignment.query_sequence[pr.query_position] if pr.query_position is not None else "DEL/SKIP"))
