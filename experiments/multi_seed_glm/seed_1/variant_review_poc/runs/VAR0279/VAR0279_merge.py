#!/usr/bin/env python
"""Merge custom derived features into evidence.json."""
import json

OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0279/evidence.json"
with open(OUT) as f:
    ev = json.load(f)

ev["derived_features"] = {
    "method_note": "Custom scripts VAR0279_extra.py / VAR0279_mates.py (modified copies of "
                   "the shared extractor logic run from my own folder); added: ref-read "
                   "end-distance baseline, read lengths, local sequence context, per-alt-read "
                   "fragment/mate identity checks.",
    "tumor_ref_end_dist": [2, 3, 4, 9, 9, 17, 19, 19, 20, 23, 24, 25, 26, 27, 27, 27, 27, 28, 29, 32, 34],
    "tumor_ref_frac_end_le_5": 0.143,
    "tumor_ref_frac_end_le_30": 0.905,
    "normal_ref_frac_end_le_30": 0.893,
    "tumor_alt_frac_end_le_30": 1.0,
    "tumor_alt_frac_end_le_5": 0.25,
    "reads_are_short_trimmed": {"tumor_ref_qlen_range": [53, 151], "tumor_alt_qlens": [66, 67, 91, 94]},
    "tumor_local_context": "TCCAGCCTGG[A]TGACAGAGTG (no homopolymer, not a run of G)",
    "tumor_other_base_read": {"base": "C", "bq": 7, "mapq": 24, "start": 115906946},
    "tumor_alt_independent_molecules": 4,
    "tumor_alt_mate_check": [
        {"read": "5:2126:12083:40397", "rev": True, "start": 115906876, "mate_pos": 115906834,
         "proper": True, "tlen": -136},
        {"read": "1:1115:20417:47447", "rev": False, "start": 115906892, "mate_pos": 26891594,
         "proper": False, "tlen": 0, "note": "one alt read has a discordant-mate / improper pair flag"},
        {"read": "3:1207:11089:19582", "rev": True, "start": 115906915, "mate_pos": 115906663,
         "proper": True, "tlen": -319},
        {"read": "3:2120:18569:36899", "rev": False, "start": 115906916, "mate_pos": 115907273,
         "proper": True, "tlen": 410},
    ],
    "tumor_alt_overlapping_mate_pairs": 0,
    "normal_alt_read_bq": 11,
}
with open(OUT, "w") as f:
    json.dump(ev, f, indent=2)
print("evidence.json updated with derived_features")