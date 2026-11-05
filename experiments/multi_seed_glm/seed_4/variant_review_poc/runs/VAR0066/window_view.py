import os, sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

chrom, pos1 = "chr9", 5817180
pos0 = pos1 - 1
W = 15
out = {}
for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    cols = []
    for col in bam.pileup(chrom, pos0 - W, pos0 + W + 1, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        from collections import Counter
        c = Counter()
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is not None and aln.query_sequence is not None:
                c[aln.query_sequence[qpos].upper()] += 1
            elif pr.is_del:
                c["*"] += 1
            elif pr.is_refskip:
                c[">"] += 1
        cols.append((col.reference_pos + 1, dict(c)))
    out[name] = cols
    bam.close()
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "window_view_out.json"), "w") as f:
    json.dump(out, f)
for name in ("tumor", "normal"):
    print("==", name)
    for p, c in out[name]:
        if abs(p - pos1) <= W:
            print(p, c)
