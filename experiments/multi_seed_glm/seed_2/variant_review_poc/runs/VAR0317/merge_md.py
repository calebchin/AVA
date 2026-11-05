#!/usr/bin/env python
"""MERGE the MD-tag mismatch-block feature into evidence.json (VAR0317)."""
import json

OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0317/evidence.json"
with open(OUT) as fh:
    ev = json.load(fh)

ev["md_mismatch_block_check"] = {
    "note": ("derived from the same alignment files (bam_access helper) only; uses MD tags "
             "to enumerate reference-vs-read mismatches per alt read. No verdict."),
    "tumor_alt_read_mismatches": [
        {"qname": "K00139:315:HKKFGBBXX:7:1103:10612:20162", "cigar": "97M", "nm": 5, "mate": {"covers_site": False, "nm_in_window": 0, "cigar": "151M"},
         "mismatches": [
             {"ref": 44569722, "ref_base": "G", "read_base": "T", "bq": 27},
             {"ref": 44569723, "ref_base": "C", "read_base": "T", "bq": 11},
             {"ref": 44569727, "ref_base": "G", "read_base": "T", "bq": 11},
             {"ref": 44569728, "ref_base": "C", "read_base": "T", "bq": 11},
             {"ref": 44569730, "ref_base": "A", "read_base": "T", "bq": 11}]},
        {"qname": "K00139:315:HKKFGBBXX:1:2117:8998:48555", "cigar": "60M", "nm": 6, "mate": {"covers_site": False},
         "mismatches": [
             {"ref": 44569722, "ref_base": "G", "read_base": "T", "bq": 11},
             {"ref": 44569723, "ref_base": "C", "read_base": "T", "bq": 22},
             {"ref": 44569726, "ref_base": "A", "read_base": "T", "bq": 11},
             {"ref": 44569727, "ref_base": "G", "read_base": "T", "bq": 11},
             {"ref": 44569730, "ref_base": "A", "read_base": "T", "bq": 11},
             {"ref": 44569732, "ref_base": "C", "read_base": "T", "bq": 27}]},
    ],
    "mismatch_block_span_ref": "44569722-44569732 (11 bp)",
    "all_alt_read_mismatches_are_T": True,
    "mismatches_outside_block_per_alt_read": [0, 0],
    "alt_reads_with_bq11_mismatch_calls": 2,
    "ref_reads_sample_nm": {"n": 15, "nm_all_zero": True, "background_nm_max_over_all_126_ref_reads": 2},
    "flagged_dup_sec_supp_qcfail_reads_carrying_alt_in_tumor": 0,
}

with open(OUT, "w") as fh:
    json.dump(ev, fh, indent=2)
print("merged; keys:", sorted(ev.keys()))