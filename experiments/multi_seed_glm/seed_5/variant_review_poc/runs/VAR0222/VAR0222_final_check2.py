import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
P0 = 183067823
for name, op in (("tumor", open_tumor), ("normal", open_normal)):
    bam = op()
    cov = {}; t823 = []; t825 = []
    nreads = 0
    for r in bam.fetch("chr1", P0, P0 + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        nreads += 1
        pairs = dict((rp, (r.query_sequence[q], r.query_qualities[q]))
                     for q, rp in r.get_aligned_pairs(matches_only=True) if P0 - 3 <= rp <= P0 + 3)
        if P0 in pairs:
            cov[pairs[P0][0]] = cov.get(pairs[P0][0], 0) + 1
        if pairs.get(P0 - 1, (None,))[0] == "T":
            t823.append(pairs[P0 - 1][1])
        if pairs.get(P0 + 1, (None,))[0] == "T":
            t825.append(pairs[P0 + 1][1])
    print(name, "depth:", nreads, "base counts at 824:", cov)
    print(name, "reads with T at 823:", len(t823), "bq:", sorted(t823))
    print(name, "reads with T at 825:", len(t825), "bq:", sorted(t825))
    bam.close()
