"""Merge custom-check results into evidence.json (extractor output) for VAR0325."""
import json

BASE = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0325"

with open(f"{BASE}/evidence.json") as f:
    ev = json.load(f)
with open(f"{BASE}/custom_checks.json") as f:
    cc = json.load(f)

t = cc["checks"]["tumor_reads"]
n = cc["checks"]["normal_reads"]

summary = {
    "method": "custom script VAR0325_custom_checks.py: tumor reads at chr18:136334 compared, "
              "per read, against a normal-sample-derived consensus proxy over chr18:136034-136633",
    "normal_consensus_base_at_pos": cc["checks"]["normal_consensus_at_pos"],
    "flanking_context_pm5_tumor": cc["checks"]["tumor"]["context_pm5"],
    "flanking_context_pm5_normal": cc["checks"]["normal"]["context_pm5"],
    "tumor_reads_at_pos": t["base_counts"],
    "normal_reads_at_pos": n["base_counts"],
    "tumor_alt_reads_extra_mismatches_vs_proxy": {
        "median": t["mismatch_vs_proxy_median"],
        "mean": t["mismatch_vs_proxy_mean"],
        "max": t["mismatch_vs_proxy_max"],
        "alt_reads_with_more_than_1_mismatch": t["alt_reads_with_extra_mismatch"],
        "mismatch_position_hist_pm15bp_of_POS": dict(
            (str(o), sum(1 for r in t["per_read"] if any(m[0] == o for m in r["near_mismatch_15bp"])))
            for o in sorted({m[0] for r in t["per_read"] for m in r["near_mismatch_15bp"]})
        ),
    },
    "normal_reads_extra_mismatches_vs_proxy": {
        "median": n["mismatch_vs_proxy_median"],
        "mean": n["mismatch_vs_proxy_mean"],
        "max": n["mismatch_vs_proxy_max"],
    },
    "reads_with_indel_within_10bp": {"tumor": t["reads_with_indel_within_10bp"],
                                     "normal": n["reads_with_indel_within_10bp"]},
    "tumor_mate_check": {
        "reads": len(t["per_read"]),
        "distinct_mates": len({(r["mate_chr"], r["mate_start"]) for r in t["per_read"]}),
        "non_chr18_mates": sum(1 for r in t["per_read"] if r["mate_chr"] != "chr18"),
        "example_mate_offset_bp": t["per_read"][0]["mate_start"] - t["per_read"][0]["start"],
    },
    "depth_profile_pm20": {"tumor": cc["checks"]["tumor"]["depth_profile_pm20"],
                           "normal": cc["checks"]["normal"]["depth_profile_pm20"]},
    "per_read_tables_capped": {"tumor": t["per_read"], "normal": n["per_read"][:6]},
}

ev["custom_checks"] = summary

with open(f"{BASE}/evidence.json", "w") as f:
    json.dump(ev, f, indent=1)

print("evidence.json updated; top-level keys:", list(ev.keys()))