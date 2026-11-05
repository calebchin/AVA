import json
p = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0009/evidence.json"
d = json.load(open(p))
d["derived_extra"] = {
    "method": "custom fetch() survey in extra_view.py (reads spanning pos, primary, non-dup)",
    "tumor": {
        "alt_read_MD_mismatch_offsets_rel_to_target": [[-9, -8, 0], [-9, -8, 0], [-9, -8, -4, -3, 0]],
        "alt_reads_sharing_mismatch_at_minus9_and_minus8": 3,
        "ref_reads_with_mismatch_within_5bp": {"n": 3, "example_offsets": [-9, -8, -4, -3], "example_MD": "9G0C3A0G37"},
        "reads_with_mismatch_at_target_or_within_5bp_n_fwd_rev": [6, 6, 0],
        "ref_bq_distribution_min22s": "74 ref reads: 5x bq=11, 2x22, 1x27, 5x32, 14x37, 47x42 (median 42)",
        "alt_bq_values": [37, 11, 11],
        "alt_read_starts": [104169078, 104169081, 104169083],
        "tumor_NM_distribution": {"0": 68, "1": 2, "2": 2, "3": 3, "4": 1, "5": 1},
        "fraction_reads_with_NM0": 0.895
    },
    "normal": {
        "alt_reads": 0,
        "reads_with_mismatch_within_5bp": {"n": 2, "bases": ["C", "C"]},
        "normal_NM_distribution": {"0": 50, "1": 1, "2": 2}
    }
}
json.dump(d, open(p, "w"), indent=2)
print("evidence.json augmented")
