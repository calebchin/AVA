import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access
POS = 80867136
for f, name in ((bam_access.open_tumor(), "TUMOR"), (bam_access.open_normal(), "NORMAL")):
    indels = []
    for a in f.fetch("chr12", POS - 50, POS + 50):
        refpos = a.reference_start + 1
        for ln, op in a.cigartuples:
            if op in (1, 2) and abs(refpos - POS) <= 10:
                indels.append((refpos, "I" if op == 1 else "D", ln))
            if op in (0, 2, 7, 8):
                refpos += ln
    print(name, "indels within 10bp:", indels if indels else "NONE")
