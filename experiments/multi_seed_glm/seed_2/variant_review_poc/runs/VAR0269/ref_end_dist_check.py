import sys, json, statistics
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS0, REF, ALT = "chr14", 96767887, "C", "G"

def collect(bam):
    reads = []
    for col in bam.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter", min_base_quality=0):
        for pr in col.pileups:
            r = pr.alignment
            if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
                continue
            qpos, base, bq = pr.query_position, None, None
            if qpos is None:
                continue
            seq, qual = r.query_sequence, r.query_qualities
            base = seq[qpos] if seq else None
            bq = qual[qpos] if qual is not None else None
            if base is None:
                continue
            left = POS0 - r.reference_start + 1
            right = (r.reference_end - POS0) if r.reference_end else None
            end_dist = min(d for d in (left, right) if d is not None)
            nm = r.get_tag("NM") if r.has_tag("NM") else None
            reads.append({"which": "ALT" if base == ALT else ("REF" if base == REF else "OTHER"),
                          "strand": "+" if not r.is_reverse else "-", "bq": bq,
                          "mq": r.mapping_quality, "end_dist": end_dist, "nm": nm,
                          "start": r.reference_start})
    return reads

out = {}
for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    try:
        reads = collect(opener())
    except Exception as e:
        out[name] = {"error": str(e)}
        continue
    grp = {"alt": [x for x in reads if x["which"] == "ALT"], "ref": [x for x in reads if x["which"] == "REF"]}
    summary = {}
    for g, rs in grp.items():
        if not rs:
            summary[g] = {"n": 0}
            continue
        dists = [x["end_dist"] for x in rs]
        summary[g] = {
            "n": len(rs),
            "within_5bp": sum(d <= 5 for d in dists),
            "within_10bp": sum(d <= 10 for d in dists),
            "within_30bp": sum(d <= 30 for d in dists),
            "frac_within_30bp": round(sum(d <= 30 for d in dists) / len(dists), 3),
            "median_end_dist": statistics.median(dists),
            "mean_end_dist": round(statistics.mean(dists), 2),
        }
    out[name] = summary

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0269/extra_context.json", "w") as f:
    json.dump(out, f, indent=2)
print(json.dumps(out, indent=2))
