import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM = "chr14"
POS = 28473069          # 1-based
START = POS - 21        # window +/-20bp
END = POS + 20

out = {"window": [START, END], "ref": "C", "alt": "T", "samples": {}}

for label, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    per_pos = {}
    misc = {"reads_scanned": 0, "supp_sec": 0, "dup": 0}
    mism_by_read = {}
    for pileupcol in bam.pileup(CHROM, START - 1, END, truncate=True, stepper="nofilter"):
        refpos = pileupcol.reference_pos + 1  # 1-based
        if refpos < START or refpos > END:
            continue
        counts = {}
        for pr in pileupcol.pileups:
            if pr.is_refskip or pr.is_del:
                counts["del/skip"] = counts.get("del/skip", 0) + 1
                continue
            r = pr.alignment
            if r.is_secondary or r.is_supplementary:
                misc["supp_sec"] += 1
                continue
            if r.is_duplicate:
                misc["dup"] += 1
            misc["reads_scanned"] += 1
            b = pr.alignment.query_sequence[pr.query_position] if pr.query_position is not None else "N"
            counts[b] = counts.get(b, 0) + 1
            nm = r.get_tag("NM") if r.has_tag("NM") else None
            mism_by_read.setdefault(r.query_name, {})["nm"] = nm
            mism_by_read[r.query_name]["start"] = r.reference_start + 1
            mism_by_read[r.query_name]["mq"] = r.mapping_quality
        per_pos[refpos] = counts
    # summary of non-C bases away from the candidate position
    other = {}
    for p, c in sorted(per_pos.items()):
        for base, n in c.items():
            if base in ("C",):
                continue
            other.setdefault(p, {})[base] = n
    out["samples"][label] = {
        "per_pos_counts": {str(p): c for p, c in sorted(per_pos.items())},
        "non_C_bases_by_pos": {str(p): v for p, v in sorted(other.items())},
        "misc": misc,
        "nm_summary": {
            "n": len(mism_by_read),
            "nm_values": sorted({v.get("nm") for v in mism_by_read.values() if v.get("nm") is not None})[:10],
            "nm_median": None,
        },
    }
    nms = sorted(v["nm"] for v in mism_by_read.values() if v["nm"] is not None)
    if nms:
        out["samples"][label]["nm_summary"]["nm_median"] = nms[len(nms)//2]
        from collections import Counter
        out["samples"][label]["nm_summary"]["nm_hist"] = dict(Counter(nms))
    bam.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0040/window_check.json", "w") as f:
    json.dump(out, f, indent=1)
print(json.dumps({s: {"nm_summary": out["samples"][s]["nm_summary"],
                      "non_C_bases_by_pos": out["samples"][s]["non_C_bases_by_pos"],
                      "misc": out["samples"][s]["misc"]} for s in out["samples"]}, indent=1))