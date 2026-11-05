import sys, statistics
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

for name, f in (("tumor", open_tumor()), ("normal", open_normal())):
    nms, bases, bqs, starts = [], [], [], []
    for r in f.fetch(contig="chr5", start=77993443, end=77993444):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        pos = r.get_reference_positions()
        if 77993443 not in pos:
            continue
        i = pos.index(77993443)
        q = r.query_qualities[i]
        b = r.query_sequence[i]
        bases.append(b); bqs.append(q); nms.append(r.get_tag("NM"))
        starts.append(r.reference_start)
    print(name, "n=", len(bases),
          "bases=", {b: bases.count(b) for b in sorted(set(bases))},
          "NM_med=", statistics.median(nms) if nms else None,
          "NM_set=", sorted(set(nms)),
          "BQ_med=", statistics.median(bqs) if bqs else None,
          "start_range=", (min(starts), max(starts)) if starts else None,
          "distinct_starts=", len(set(starts)))
    f.close()
