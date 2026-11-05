import json

with open("evidence.json") as f:
    ev = json.load(f)

ev["derived_features_VAR0306"] = {
    "window_context_200bp": {
        "tumor_exact_pos_bases": {"C": 45, "ref_G": 0},
        "normal_exact_pos_bases": {"G": 63, "alt_C": 0},
        "other_positions_with_>=3_nonmajor_reads_either_sample": 0,
        "tumor_flank_29835372_29835378": "T,C,A,[pos=45C],C,T,T (homogeneous)",
        "normal_flank_29835372_29835378": "T,C,A,[pos=63G],C,T,T (homogeneous)",
        "tumor_window_NM_dist": {"0": 112, "1": 101, "2": 10, "3": 2, "4": 3, "6": 1},
        "normal_window_NM_dist": {"0": 176, "1": 75, "2": 9, "3": 4, "6": 1},
        "note": "no neighboring variant or local misalignment context; tumor-vs-normal difference confined to the candidate position"
    },
    "strand": {"alt_fwd": 13, "alt_rev": 32, "fwd_frac": 0.289,
               "note": "mild imbalance but both strands well represented; consistent with fragment-level sampling, not strand-limited artifact"},
    "fragment_support": {"distinct_starts": 38, "alt_reads": 45, "frac_distinct_starts": 0.844,
                         "duplicate_reads": 2, "secondary_or_supplementary": 0},
    "algorithms_changed": "copy of shared extract_pileup_features.py kept as VAR0306_extractor.py (unmodified); extra context_check*.py scripts added ±200bp base-composition and NM profiling via bam_access"
}

with open("evidence.json", "w") as f:
    json.dump(ev, f, indent=2)
print("evidence.json updated")
