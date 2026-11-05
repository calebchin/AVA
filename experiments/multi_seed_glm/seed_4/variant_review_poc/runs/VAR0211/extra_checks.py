import sys, os
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

chrom, pos1, ref, alt = "chr3", 131680246, "A", "T"
pos0 = pos1 - 1

def sample_stats(bam, name):
    ref_nms = []
    fwd_base_ctx = []
    readends = 0
    n = 0
    for r in bam.fetch(chrom, pos0, pos1 + 1):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        if seq is None:
            continue
        # NM tag
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        if r.reference_start <= pos0 and r.reference_end is not None and pos1 <= r.reference_end:
            ref_nms.append(nm)
            n += 1
    return {"sample": name, "primary_reads": n,
            "nm_dist": {v: sum(1 for x in ref_nms if x == v) for v in sorted(set(ref_nms))},
            "nm_median": sorted(ref_nms)[len(ref_nms)//2] if ref_nms else None}

bt = bam_access.open_tumor()
bn = bam_access.open_normal()
import json
print(json.dumps({"tumor": sample_stats(bt, "tumor"), "normal": sample_stats(bn, "normal")}, indent=1))
