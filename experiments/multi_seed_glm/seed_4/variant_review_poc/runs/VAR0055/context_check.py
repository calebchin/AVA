import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

pos0 = 48195115 - 1  # 0-based
out = {}
for name, fh in (("tumor", open_tumor()), ("normal", open_normal())):
    per_pos = {}
    ref_nm = []
    for read in fh.fetch("chr11", pos0-5, pos0+6):
        if read.is_unmapped or read.is_duplicate or read.is_secondary or read.is_supplementary:
            continue
        nm = read.get_tag("NM") if read.has_tag("NM") else None
        seq = read.query_sequence
        try:
            bq = read.query_qualities
        except Exception:
            bq = None
        # find base at pos0 via full alignment of this read
        base = None; bq_at = None; dist_end = None
        for qp, rp in read.get_aligned_pairs():
            if rp == pos0 and qp is not None:
                base = seq[qp]; bq_at = bq[qp] if bq is not None else None
        if read.reference_start is not None and read.reference_end is not None:
            if read.reference_start <= pos0 < read.reference_end:
                dist_end = min(pos0 - read.reference_start, read.reference_end - 1 - pos0)
        key = base if base is not None else "del/skip/none"
        e = per_pos.setdefault(key, {"n":0, "nm":[], "bq":[], "end":[], "dup":0})
        e["n"] += 1
        if nm is not None: e["nm"].append(nm)
        if bq_at is not None: e["bq"].append(bq_at)
        if dist_end is not None: e["end"].append(dist_end)
        if read.is_duplicate: e["dup"] += 1
    # ref-read NM overall
    stats = {}
    for k, v in per_pos.items():
        if v["nm"]:
            stats[k] = {"n": v["n"], "nm_median": sorted(v["nm"])[len(v["nm"])//2],
                        "nm_min": min(v["nm"]), "nm_max": max(v["nm"]),
                        "bq_median": sorted(v["bq"])[len(v["bq"])//2] if v["bq"] else None,
                        "end_min": min(v["end"]) if v["end"] else None}
        else:
            stats[k] = {"n": v["n"]}
    # count mismatches at flanking positions among reads covering the site
    flank = {}
    for off in (-3,-2,-1,1,2,3):
        p = pos0 + off
        counts = {}
        for read in fh.fetch("chr11", p, p+1):
            if read.is_unmapped or read.is_duplicate or read.is_secondary or read.is_supplementary:
                continue
            for qp, rp in read.get_aligned_pairs():
                if rp == p and qp is not None:
                    counts[read.query_sequence[qp]] = counts.get(read.query_sequence[qp], 0) + 1
        flank[off] = counts
    out[name] = {"at_site": stats, "flank_counts": flank}
print(json.dumps(out, indent=1))
