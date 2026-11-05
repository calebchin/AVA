import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam
for label, opn in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
    bam = opn()
    ndel = 0
    nreads = 0
    for r in bam.fetch("chr16", 1268452, 1268515):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate or not r.query_sequence:
            continue
        nreads += 1
        rp = r.reference_start
        for op, ln in (r.cigartuples or []):
            if op == 2:
                print(f"{label} del {ln}bp at {rp+1}-{rp+ln} in {r.query_name} mapq={r.mapping_quality}")
                ndel += 1
            if op in (0,7,8,2,3): rp += ln
    print(f"{label}: reads={nreads} reads_with_deletion={ndel}")
