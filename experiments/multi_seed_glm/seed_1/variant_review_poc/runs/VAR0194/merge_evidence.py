#!/usr/bin/env python
"""Merge derived features into evidence.json (in-place in the agent's own dir)."""
import json, os, re

HERE = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(HERE, "evidence.json")) as fh:
    ev = json.load(fh)
with open(os.path.join(HERE, "extra_features.json")) as fh:
    extra = json.load(fh)
with open(os.path.join(HERE, "deep_views_2.txt")) as fh:
    deep_txt = fh.read()

# Parse key facts out of the deep views (kept as verbatim record + structured summary)
derived = {
    "methods_note": (
        "Derived with local copies VAR0194_extra.py and VAR0194_extra2.py (agent's own dir) using "
        "bam_access; changes vs shared extractor: +/-60bp window consensus, per-read mismatch "
        "walking of the CIGAR (mismatch offsets, read base, window-ref base, BQ), mate-pair "
        "resolution by fetch (flags/mate coordinates/base at locus), substitution-type profile of "
        "window mismatches, and tumor-vs-normal window mismatch-rate comparison. No external "
        "annotations or labels used."),
    "alt_read_detail": {
        "name": "K00139:315:HKKFGBBXX:1:2227:6237:27915",
        "flag": 163, "is_read2": True, "reverse": False, "mapq": 40, "_NM": 5,
        "read_span": "152157922-152157975 (53M)",
        "mate_start": 152158234, "mate_reverse": True,
        "mate_overlaps_locus": False,
        "site_base_T_bq": 27,
        "mismatches_vs_window_consensus": [
            {"offset_rel_variant_1based": -1, "read": "T", "winref": "G", "bq": 37},
            {"offset_rel_variant_1based": 1, "read": "T", "winref": "G", "bq": 27},
            {"offset_rel_variant_1based": 7, "read": "T", "winref": "A", "bq": 42},
            {"offset_rel_variant_1based": 8, "read": "T", "winref": "G", "bq": 22},
            {"offset_rel_variant_1based": 11, "read": "T", "winref": "G", "bq": 11},
        ],
        "note": "Offsets printed by extra2.py are 1-based-relative (variant site itself = +1); "
                "the alt call itself is the offset +1 entry; the other 4 mismatches are extra "
                "T substitutions on the SAME read (NM tag = 5 for the whole 53M alignment).",
    },
    "tumor_window_mismatch_profile": {
        "window": "+/-60 bp",
        "primary_reads_by_name": 91,
        "reads_with_ge1_mismatch": 9,
        "ref_read_in_window_mm_dist": {0: 31, 1: 4, 2: 1, 3: 1},  # reads actually covering the site
        "substitution_counts": {"T>A": 5, "A>T": 2, "T>G": 6, "A>C": 1, "G>A": 1, "G>C": 1, "G>T": 1},
        "distinct_reads_with_T_vs_G_or_C": [
            "K00139:315:HKKFGBBXX:1:2227:6237:27915", "K00139:315:HKKFGBBXX:3:1209:6308:10353"],
        "note": "A second tumor read (K00139:315:...:3:1209:6308:10353, NM=3, site base G bq27) "
                "also carries T>G@-1, T>A@+7, T>G@+8 at bq 11 — a neighbouring T-error cluster at "
                "the same nearby offsets.",
    },
    "normal_window_mismatch_profile": {
        "window": "+/-60 bp",
        "primary_reads_by_name": 115,
        "reads_with_ge1_mismatch": 2,
        "ref_read_in_window_mm_dist": {0: 47, 1: 2},  # reads actually covering the site
        "substitution_counts": {"A>G": 1, "G>T": 1},
        "distinct_reads_with_T_vs_G_or_C": [],
    },
    "nearby_minor_alleles_30bp_tumor": extra["tumor"]["nearby_minor_alleles_30bp"],
    "nearby_minor_alleles_30bp_normal": extra["normal"]["minor"]
    if "minor" in extra.get("normal", {}) else extra["normal"]["nearby_minor_alleles_30bp"],
    "deep_views_verbatim": deep_txt,
}
ev["agent_derived_features"] = derived
with open(os.path.join(HERE, "evidence.json"), "w") as fh:
    json.dump(ev, fh, indent=2)
print("merged; keys:", list(ev.keys()))