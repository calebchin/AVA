import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

# 1-based positions whose query bases we want, for every read covering both it and 598
SITES = [127619598, 127619568, 127619572, 127619573, 127619620, 127619638, 127619657]
minP, maxP = min(SITES) - 1, max(SITES)
for tag, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = opener()
    print("#####", tag)
    per = {}
    for col in bam.pileup("chr3", minP, maxP, stepper="nofilter", max_depth=100000,
                          min_base_quality=0, ignore_overlaps=False):
        p1 = col.reference_pos + 1
        if p1 not in SITES: continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate: continue
            if pr.query_position is None or a.query_sequence is None or a.query_qualities is None: continue
            r = per.setdefault(a.query_name, {})
            r[p1] = (a.query_sequence[pr.query_position].upper(), int(a.query_qualities[pr.query_position]),
                     int(a.mapping_quality), a.query_name.count(":"))
    for name, r in sorted(per.items()):
        if len(r) < 2: continue
        parts = [(f"{p}:{b}@{q},MQ{m}") for p, (b, q, m, _) in sorted(r.items())]
        print("  ", name[:30], " ".join(parts))
    bam.close()