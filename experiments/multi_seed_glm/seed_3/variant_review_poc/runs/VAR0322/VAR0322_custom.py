import sys, statistics
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal
pos0 = 150918417 - 1
for name, fh in (("tumor", open_tumor()), ("normal", open_normal())):
    nms, refbq, ctx_mismatch = [], [], 0
    for r in fh.fetch("chr7", pos0-60, pos0+60):
        if r.is_unmapped or r.mapping_quality < 20: continue
        seq = r.query_sequence
        if seq is None: continue
        try:
            nm = r.get_tag("NM")
        except KeyError:
            nm = None
        nms.append(nm)
        # count of reads carrying a mismatch near the locus window (position error context)
    nms = [n for n in nms if n is not None]
    print(name, "n_reads=", len(nms), "NM median/mean/max=", statistics.median(nms), round(statistics.mean(nms),2), max(nms))
    fh.close()
