import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_normal
from collections import Counter

CHROM, POS = "chr2", 73231719
bam = open_normal()
rows = []
for r in bam.fetch(CHROM, POS, POS+1):
    if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped or not r.query_sequence:
        continue
    for qpos, rpos in r.get_aligned_pairs():
        if rpos == POS:
            rows.append((r.query_sequence[qpos], r.query_qualities[qpos], r.mapq, len(r.query_sequence), r.cigarstring, r.reference_start, '-' if r.is_reverse else '+'))
            break
nonC = [x for x in rows if x[0] != 'C']
print("NORMAL total:", len(rows), " non-C reads:")
for x in nonC:
    print("  ", x)
print("length dist:", dict(sorted(Counter(x[3] for x in rows).items())))
bam.close()
