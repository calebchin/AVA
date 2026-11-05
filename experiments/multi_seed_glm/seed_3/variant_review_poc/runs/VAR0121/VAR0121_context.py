import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

POS = 69281065

for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    counts = collections.defaultdict(collections.Counter)
    for read in opener().fetch("chr8", POS - 15, POS + 16):
        if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
            continue
        seq = read.query_sequence
        for qp, rp in read.get_aligned_pairs(matches_only=True):
            if POS - 15 <= rp + 1 <= POS + 15:
                counts[rp + 1][seq[qp].upper()] += 1
    print(f"== {name} == (position: base:count)")
    for p in sorted(counts):
        print(p, dict(counts[p].most_common()))