import sys, json, statistics
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

chrom, pos, ref, alt = "chr14", 77793808, "A", "G"
out = {}
for name, fh in (("tumor", open_tumor()), ("normal", open_normal())):
    nms_ref, nms_alt, positions_alt, mapq_ref = [], [], [], []
    for p in fh.pileup(chrom, pos - 1, pos, truncate=False, stepper="nofilter", min_base_quality=0):
        if p.reference_pos != pos - 1:
            continue
        for r in p.pileups:
            if r.is_del or r.is_refskip:
                continue
            rec = r.alignment
            if rec.is_duplicate or rec.is_secondary or rec.is_supplementary or rec.is_qcfail:
                continue
            b = r.alignment.query_sequence[r.query_position]
            nm = rec.get_tag("NM") if rec.has_tag("NM") else None
            if b == ref:
                if nm is not None: nms_ref.append(nm)
                mapq_ref.append(rec.mapping_quality)
            elif b == alt:
                if nm is not None: nms_alt.append(nm)
                positions_alt.append((r.query_position, r.alignment.query_length, rec.query_qualities[r.query_position] if rec.query_qualities is not None else -1, "F" if not rec.is_reverse else "R"))
    out[name] = {
        "ref_NM_median": statistics.median(nms_ref) if nms_ref else None,
        "ref_NM_mean": round(statistics.mean(nms_ref), 3) if nms_ref else None,
        "ref_NM_ge3_frac": round(sum(1 for x in nms_ref if x >= 3) / len(nms_ref), 3) if nms_ref else None,
        "ref_mapq_median": statistics.median(mapq_ref) if mapq_ref else None,
        "alt_read_positions": positions_alt,
    }
print(json.dumps(out, indent=1))
