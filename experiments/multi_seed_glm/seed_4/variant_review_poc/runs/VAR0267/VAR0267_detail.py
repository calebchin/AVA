import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor
bf = open_tumor()
POS = 157631833; idx0 = POS - 1
for a in bf.fetch("chr5", idx0 - 1, idx0 + 1):
    if a.reference_end is None or a.reference_end <= idx0 or a.reference_start > idx0:
        continue
    seq = a.query_sequence
    # find read base at POS via aligned pairs
    for qs, rs in a.get_aligned_pairs():
        if rs == idx0 and qs is not None:
            bq = a.query_qualities[qs] if a.query_qualities else None
            if a.query_name in ("K00139:315:HKKFGBBXX:1:2207:", ) or (rs == idx0):
                pass
            # print all reads covering POS whose base is anything
    # simpler: compute covered base
    base_at = None; bq_at = None; qpos_at = None
    for qs, rs in a.get_aligned_pairs():
        if rs == idx0:
            if qs is None:
                base_at = "DEL/REFSKIP"
            else:
                base_at = seq[qs]
                bq_at = a.query_qualities[qs] if a.query_qualities else None
                qpos_at = qs
            break
    if base_at and base_at != "DEL/REFSKIP":
        dist_end = min(qpos_at, len(seq) - 1 - qpos_at)
        print({"name": a.query_name, "start": a.reference_start + 1, "end": a.reference_end,
               "strand": "-" if a.is_reverse else "+", "mq": a.mapping_quality,
               "flag": a.flag, "len": len(seq), "base": base_at, "bq": bq_at,
               "dist_end": dist_end, "nm": a.get_tag("NM") if a.has_tag("NM") else None,
               "cigar": a.cigarstring, "sec": a.is_secondary, "supp": a.is_supplementary,
               "dup": a.is_duplicate})
