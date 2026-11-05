#!/usr/bin/env python
"""Merge the derived ref-vs-alt comparison features into evidence.json (custom section)."""
import json

BASE = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0081"
ev = json.load(open(BASE + "/evidence.json"))
c = json.load(open(BASE + "/custom_compare.json"))

ev["custom_extra"] = {
    "derived_by": "VAR0081_extractor.py copy + VAR0081_custom.py (ref-read baseline comparison)",
    "tumor": {
        "ref_frac_near_end_le5": round(c["tumor"]["ref"]["end_dist_le5"] / c["tumor"]["ref"]["end_dist"]["n"], 3),
        "alt_frac_near_end_le5": round(c["tumor"]["alt"]["end_dist_le5"] / c["tumor"]["alt"]["end_dist"]["n"], 3),
        "ref_frac_within_30bp": round(c["tumor"]["ref"]["end_dist_le30"] / c["tumor"]["ref"]["end_dist"]["n"], 3),
        "alt_frac_within_30bp": round(c["tumor"]["alt"]["end_dist_le30"] / c["tumor"]["alt"]["end_dist"]["n"], 3),
        "ref_nm_median": c["tumor"]["ref"]["nm"]["median"],
        "ref_nm_max": c["tumor"]["ref"]["nm"]["max"],
        "ref_frac_nm_ge3": round(c["tumor"]["ref"]["nm_ge3"] / c["tumor"]["ref"]["end_dist"]["n"], 3),
        "alt_frac_nm_ge3": round(c["tumor"]["alt"]["nm_ge3"] / c["tumor"]["alt"]["end_dist"]["n"], 3),
        "alt_frac_nm_ge1": round(sum(1 for r in c["tumor"]["read_table"] if r["base"] == "T" and r["nm"] >= 1) / 9, 3),
        "ref_frac_softclip_gt0": round(c["tumor"]["ref"]["sc_reads"] / c["tumor"]["ref"]["end_dist"]["n"], 3),
        "alt_frac_softclip_gt0": round(c["tumor"]["alt"]["sc_reads"] / c["tumor"]["alt"]["end_dist"]["n"], 3),
        "ref_qlen_median": c["tumor"]["ref"]["qlen"]["median"],
        "alt_qlen_median": c["tumor"]["alt"]["qlen"]["median"],
        "alt_bq11_count": sum(1 for r in c["tumor"]["read_table"] if r["base"] == "T" and r["bq"] == 11),
        "alt_terminal_base_reads": c["tumor"]["alt"]["end_dist_le5"],
        "normal_ref_frac_near_end_le5": round(c["normal"]["ref"]["end_dist_le5"] / 25, 3),
        "normal_ref_nm_median": c["normal"]["ref"]["nm"]["median"],
    },
    "alt_reads_with_variant_at_very_end_of_read": sum(
        1 for r in c["tumor"]["read_table"] if r["base"] == "T" and r["end_dist"] <= 1),
}
with open(BASE + "/evidence.json", "w") as fh:
    json.dump(ev, fh, indent=2)
print("merged custom_extra:", json.dumps(ev["custom_extra"], indent=2))