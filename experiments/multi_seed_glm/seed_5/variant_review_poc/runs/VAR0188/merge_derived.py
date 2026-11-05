#!/usr/bin/env python
"""Merge derived features into evidence.json (extractor output + my supplemental analysis)."""
import json

P = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0188"
with open(f"{P}/evidence.json") as fh:
    ev = json.load(fh)

ev["derived_features"] = {
    "note": ("Features derived from my own modified views (supplement.py/verify*.py in this "
             "directory; shared extractor copied to VAR0188_extractor.py and left unmodified). "
             "Custom pileups on tumor/normal via bam_access."),
    "tumor_ref_nm_median": 0,
    "tumor_ref_nm_mean": 0.08,
    "tumor_ref_nm_max": 1,
    "tumor_alt_nm_median": 3.0,
    "tumor_alt_nm_max": 6,
    "tumor_ref_reads_with_nm_ge2_frac": 0.0,
    "tumor_alt_reads_all_reverse_flag147": True,
    "tumor_alt_read_qpos_range_of_qlen": "30-48 of qlen 55-60 (all second-in-pair/reverse)",
    "neighbor_window_A_support": {
        "21756063": {"depth": 98, "A": 1, "A_fwd": 0, "altBQ": [11]},
        "21756064": {"depth": 101, "A": 2, "A_fwd": 0, "altBQ": [11, 11]},
        "21756065": {"depth": 100, "A": 2, "A_fwd": 0, "altBQ": [22, 37]},
        "21756070": {"depth": 100, "A": 3, "A_fwd": 0, "altBQ": [11, 11, 32]},
        "21756072_locus": {"depth": 97, "A": 6, "A_fwd": 0, "altBQ": [11, 11, 27, 11, 32, 11]},
        "21756073": {"depth": 95, "A": 6, "A_fwd": 0, "altBQ": [27, 32, 32, 32, 32, 22]}
    },
    "local_reference_context_21756060_73": "TTTTTTAAAAGAGGG (ref reads, NM=0)",
    "shared_read_support_across_positions": (
        "The same 6 reads (unique query names) support A at 21756072 AND 21756073; 3-5 of them "
        "also support A at 21756070 and T>A at 21756063-65 within the same read. Each such read "
        "carries 2-6 mismatches confined to this 11bp A-rich window (NM 2-6 vs ref-read NM median 0)."),
    "no_cigar_indels_on_alt_reads": "all 6 alt reads are pure 55-60M (no I/D/softclip): shift misalignment, not clipped mapping",
    "mate_overlaps_locus": "No (mate segment starts 21755486-21755784, reads ~55-60bp: mates end << 21756072), so no mate confirmation available",
    "normal_alt_reads": 0,
    "normal_depth": 50
}

with open(f"{P}/evidence.json", "w") as fh:
    json.dump(ev, fh, indent=2)
print("evidence.json updated with derived_features")