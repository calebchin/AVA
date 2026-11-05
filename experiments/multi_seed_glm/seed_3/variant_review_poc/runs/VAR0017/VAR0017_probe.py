import sys, statistics
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
pos0 = 21192500
for name, fh in (("TUMOR", open_tumor()), ("NORMAL", open_normal())):
    nms_ref, nonref = [], []
    for col in fh.pileup("chr13", pos0, pos0+1, truncate=True, stepper="nofilter",
                         min_base_quality=0, max_depth=10000):
        if col.reference_pos != pos0: continue
        pr = col.pileups
        for p in pr:
            r = p.alignment
            if not r.query_sequence: continue
            tags = dict(r.get_tags()); nm = tags.get("NM", -1)
            b = r.query_sequence[p.query_position] if p.query_position is not None else "DEL"
            bq = r.query_qualities[p.query_position] if p.query_position is not None else -1
            if b == "A":
                nms_ref.append(nm)
            else:
                nonref.append((r.flag & 0x5C, b, bq, r.mapping_quality, nm, r.reference_start))
    print(name, "seen=%d refA=%d nonref=%d" % (len(nms_ref)+len(nonref), len(nms_ref), len(nonref)))
    if nms_ref:
        print(name, "ref NM: median=%s mean=%.2f max=%s frac_nm>=3=%.2f" %
              (statistics.median(nms_ref), statistics.mean(nms_ref), max(nms_ref),
               sum(1 for n in nms_ref if n >= 3)/len(nms_ref)))
    for row in nonref:
        print("  nonref: flag=%s base=%s bq=%s mq=%s nm=%s start=%d" % row)
