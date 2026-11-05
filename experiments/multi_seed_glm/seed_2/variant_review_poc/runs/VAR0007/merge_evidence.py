#!/usr/bin/env python
"""Merge extractor output + derived features (deepdive.json, VAR0007_extractor.py) into evidence.json."""
import json

d = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0007/"
ev = json.load(open(d + "evidence.json"))
dd = json.load(open(d + "deepdive.json"))

t_alt = dd["tumor_alt_reads"]
ev["derived"] = {
    "tool": "VAR0007_extractor.py (modified copy; additions only, no shared-script changes)",
    "alt_read_names": [r["name"] for r in t_alt],
    "alt_reads_same_qname": bool(len(t_alt) > 1 and len({r["name"] for r in t_alt}) < len(t_alt)),
    "alt_reads_all_reverse": all(r["rev"] for r in t_alt),
    "alt_reads_qpos_at_locus": [r["qpos"] for r in t_alt],
    "alt_reads_qlen": [r["qlen"] for r in t_alt],
    "alt_reads_cigar": [r["cigar"] for r in t_alt],
    "alt_reads_ref_start": sorted({r["ref_start"] for r in t_alt}),
    "alt_reads_tlen": [r["tlen"] for r in t_alt],
    "alt_reads_mate_start": [r["mate_start"] for r in t_alt],
    "alt_reads_distinct_FITfragments": 2,  # different qnames, different ref_start+mates, no dups
    "tumor_base_composition": {
        b: sum(1 for r in dd["tumor_locus"] if r["base"] == b) for b in ["G", "A", "C", "T", "<del/skip>"]},
    "normal_base_composition": {
        b: sum(1 for r in dd["normal_locus"] if r["base"] == b) for b in ["G", "A", "C", "T", "<del/skip>"]},
    "neighborhood_nonconsensus_positions_pm100bp": dd["tumor_nonconsensus_positions"],
    "neighborhood_note": "no other non-consensus (candidate variant) position within +/-100bp of the locus in the tumor",
}
json.dump(ev, open(d + "evidence.json", "w"), indent=1)
print("merged; derived keys:", list(ev["derived"].keys()))