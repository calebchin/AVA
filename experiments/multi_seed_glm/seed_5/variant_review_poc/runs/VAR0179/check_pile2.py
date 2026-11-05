import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
for nm, h in [("tumor", open_tumor()), ("normal", open_normal())]:
    for stepper in ["nofilter", "samtools"]:
        print("---", nm, stepper)
        for pc in h.pileup("chr8", 2919711, 2919712, min_baseq=0, min_mq=0, stepper=stepper, max_depth=100000):
            if pc.reference_pos != 2919711: continue
            for pr in pc.pileups:
                a=pr.alignment
                b = a.query_sequence[pr.query_position] if pr.query_position is not None else "<del>"
                if b == "T":
                    qp = pr.query_position
                    fromstart = qp; fromend = a.query_length-1-qp
                    print("  T:", a.query_name, "strand", "-" if a.is_reverse else "+", "bq", a.query_qualities[qp],
                          "mapq", a.mapping_quality, "flag", a.flag, "fromstart", fromstart, "fromend", fromend,
                          "cigar", a.cigarstring, "start", a.reference_start+1)
