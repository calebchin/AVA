#!/usr/bin/env python
"""VAR0228: merge derived features (from my custom copies) into evidence.json,
keeping the shared extractor output intact and adding a derived_features section.
Runs in the VAR0228 run directory only.
"""
import json, os

D = os.path.dirname(os.path.abspath(__file__))


def load(name):
    with open(os.path.join(D, name)) as fh:
        return json.load(fh)


ev = load("evidence.json")
resolve = load("supp_resolve.json")
germ = load("supp_germline_check.json")
mates = load("supp_mates.json")
scan = load("supp_scan.json")
tags = load("supp_tags.json")
custom = load("custom_features.json")

hot_col_reads = resolve["column_reads"]
tumor_hot = [r for r in hot_col_reads]
hot_c = [r for r in tumor_hot if r["base"] == "C"]
hot_t = [r for r in tumor_hot if r["base"] == "T"]

derived = {
    "note": ("Derived by my copy of the extractor (VAR0228_extractor.py) + supplemental "
             "MD-tag analyses (full per-tool outputs in supp_*.json / custom_features.json "
             "in this run folder). Shared script NOT modified. MD tags used as the "
             "authority for read-vs-reference mismatch positions."),
    "reference_vs_sample_divergent_sites": germ["ref_divergent_sites"],
    "hotspot_17037897_by_base": germ["hotspot_17037897"],
    "hotspot_17037897_tumor_column_detail": {
        "n_reads": len(tumor_hot),
        "c_reads": [{"mapq": r["mapq"], "rev": r["rev"], "mq_ge30": r["mapq"] >= 30}
                    for r in hot_c],
        "t_reads_mq_ge40": sum(1 for r in hot_t if r["mapq"] >= 40),
    },
    "alt_read_md_evidence": tags,
    "alt_read_and_mate_disposition": mates["tumor"]["alt_read_checks"],
    "normal_alt_read_and_mate_disposition": mates["normal"]["alt_read_checks"],
    "alt_read_detail_tumor": custom["tumor"]["alt_reads_detail"],
    "alt_read_detail_normal": custom["normal"]["alt_reads_detail"],
    "overlapping_alt_pairs_tumor": custom["tumor"]["alt_overlapping_pair_count"],
    "indels_in_window": {"tumor": custom["tumor"]["n_reads_with_indel_window"],
                          "normal": custom["normal"]["n_reads_with_indel_window"]},
    "background_mm_vs_reference_150bp": scan["tumor"]["background"],
    "low_mapq_reads_at_locus": {"tumor": ev["tumor"]["alt_mapq0_count"],
                                 "note": "0 alt reads with mapq<20 at locus"},
}
ev["derived_features"] = derived
with open(os.path.join(D, "evidence.json"), "w") as fh:
    json.dump(ev, fh, indent=2, default=str)
print("evidence.json updated; top-level keys:", sorted(ev.keys()))
print("derived_features keys:", sorted(derived.keys()))