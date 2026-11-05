import sys, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

chrom, pos = "chr7", 150918417  # 1-based; 0-based = 150918416
p0 = pos - 1

for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    ref_nms, alt_nms, ref_bqs = [], [], []
    strands = {"+": 0, "-": 0}
    for r in bam.fetch(chrom, p0, pos):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail :
            continue
        seq = r.query_sequence
        if seq is None or p0 < r.reference_start or p0 >= r.reference_end:
            continue
        qpos = r.get_aligned_pairs(matches_only=True)
        base, bq = None, None
        for q, ref in qpos:
            if ref == p0:
                base = seq[q]
                bq = r.query_qualities[q]
                break
        if base is None:
            continue
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        strands["+" if not r.is_reverse else "-"] += 1
        if base == "T":
            alt_nms.append(nm)
        else:
            ref_nms.append(nm)
            ref_bqs.append(bq)
    print(f"{name}: fwd={strands['+']} rev={strands['-']} altN={len(alt_nms)} altNM={alt_nms} "
          f"refNM median={st.median(ref_nms)} mean={st.mean(ref_nms):.2f} max={max(ref_nms)} "
          f"refNM>=2: {sum(1 for n in ref_nms if n>=2)}/{len(ref_nms)} refBQmean={st.mean(ref_bqs):.1f}")
    bam.close()
