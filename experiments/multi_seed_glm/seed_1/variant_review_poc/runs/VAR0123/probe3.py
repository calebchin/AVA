import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
from collections import Counter

def pile(bam, pos1):
    pos0 = pos1 - 1
    c = Counter(); bq = []
    for col in bam.pileup("chr12", pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment; qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                c["del/skip"] += 1; continue
            if aln.is_secondary or aln.is_supplementary:
                continue
            b = aln.query_sequence[qpos].upper()
            c[b] += 1
            bq.append((b, int(aln.query_qualities[qpos]), int(aln.mapping_quality),
                       int(aln.is_duplicate), int(aln.is_reverse)))
    return c, bq

targets = [65861035, 65861039, 65861040, 65861041, 65861044, 65861045, 65861046]
for name, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = opener()
    print("=====", name)
    for p in targets:
        cnt, lst = pile(bam, p)
        print(p, dict(cnt))
        if p in (65861041, 65861044):
            for b, q, mq, dup, rev in sorted(lst):
                if b not in ("T", "G"):  # show non-ref reads
                    print("   ", p, b, "BQ", q, "MQ", mq, "dup", dup, "rev", rev)
    bam.close()