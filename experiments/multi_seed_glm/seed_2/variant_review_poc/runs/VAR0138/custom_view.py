import sys, statistics, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

POS0 = 22253328 - 1
out = {}

for name, fh in (("tumor", bam_access.open_tumor()), ("normal", bam_access.open_normal())):
    ref_nms, alt_reads = [], []
    for r in fh.fetch("chr14", POS0, POS0 + 1):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped:
            continue
        seq = r.query_sequence
        if seq is None or r.reference_start is None:
            continue
        if not (r.reference_start <= POS0 < r.reference_end):
            continue
        qual = r.query_qualities
        off = POS0 - r.reference_start
        if off >= len(seq):
            continue
        base = seq[off]
        bq = qual[off] if qual is not None else None
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        rec = {"base": base, "bq": bq, "nm": nm, "mapq": r.mapping_quality,
               "off": off, "len": len(seq), "strand": "-" if r.is_reverse else "+"}
        if base == "C":
            ref_nms.append(nm)
        elif base == "A":
            rec["left_dist"] = off
            rec["right_dist"] = len(seq) - 1 - off
            # mate start if mapped
            alt_reads.append(rec)
    nms = [n for n in ref_nms if n is not None]
    for rec in alt_reads:
        rec.pop("base", None)
    out[name] = {
        "ref_read_count": len(nms),
        "ref_nm_median": statistics.median(nms) if nms else None,
        "ref_nm_mean": round(sum(nms)/len(nms), 3) if nms else None,
        "ref_nm_max": max(nms) if nms else None,
        "ref_nm_frac_ge2": round(sum(1 for n in nms if n >= 2)/len(nms), 3) if nms else None,
        "alt_reads": alt_reads,
    }
print(json.dumps(out, indent=1))
