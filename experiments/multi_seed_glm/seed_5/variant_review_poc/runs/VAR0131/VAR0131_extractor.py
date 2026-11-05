import sys, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr10", 128607929, "C", "T"

def examine(sample, fh):
    out = {"sample": sample, "reads_at_site": 0, "with_alt": [], "bq_hist": {}, "all_alt_any_bq_lt20": 0,
           "reads": []}
    for read in fh.fetch(CHROM, POS - 1, POS):
        if read.is_secondary or read.is_supplementary or read.is_unmapped:
            continue
        out["reads_at_site"] += 1
        qpos = None
        for qp, rp in read.get_aligned_pairs(matches_only=True):
            if rp == POS - 1:
                qpos = qp
                break
        if qpos is None:
            continue
        base = read.query_sequence[qpos]
        bq = read.query_qualities[qpos]
        if base == ALT:
            # context: qualities around the variant base, read length, fraction of low-q bases in read
            quals = list(read.query_qualities)
            n_low = sum(1 for q in quals if q < 20)
            ctx = quals[max(0, qpos - 5):qpos + 6]
            out["with_alt"].append({
                "qname": read.query_name, "strand": "+" if not read.is_reverse else "-",
                "bq_at_variant": bq, "qpos": qpos, "read_len": len(quals),
                "dist_to_start": qpos, "dist_to_end": len(quals) - 1 - qpos,
                "mapq": read.mapping_quality,
                "q_in_window": ctx,
                "n_bases_lt20_in_read": n_low,
                "frac_lt20_in_read": round(n_low / len(quals), 3),
                "nm": read.get_tag("NM") if read.has_tag("NM") else None,
            })
        out["bq_hist"][base] = out["bq_hist"].get(base, 0) + 1
        out["reads"].append({"base": base, "bq": bq, "qpos": qpos, "read_len": len(read.query_qualities),
                             "strand": "+" if not read.is_reverse else "-",
                             "mapq": read.mapping_quality})
    # For ref reads: bq at variant
    ref_bqs = [r["bq"] for r in out["reads"] if r["base"] == REF]
    out["ref_bq_at_variant"] = {"n": len(ref_bqs), "min": min(ref_bqs) if ref_bqs else None,
                                "median": st.median(ref_bqs) if ref_bqs else None,
                                "n_q11": sum(1 for q in ref_bqs if q == 11)}
    # how many bases with Q=11 across all reads (is 11 a common tail quality?)
    allq = [r["bq"] for r in out["reads"]]
    out["q11_bases_at_site"] = sum(1 for q in allq if q == 11)
    out["min_bq_at_site"] = min(allq) if allq else None
    del out["reads"]
    return out

tumor = examine("tumor", open_tumor())
normal = examine("normal", open_normal())
result = {"locus": f"{CHROM}:{POS} {REF}>{ALT}", "tumor": tumor, "normal": normal}
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0131/evidence.json") as f:
    ev = json.load(f)
ev["custom_deep_check"] = result
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0131/evidence.json", "w") as f:
    json.dump(ev, f, indent=2)
print(json.dumps(result, indent=2))