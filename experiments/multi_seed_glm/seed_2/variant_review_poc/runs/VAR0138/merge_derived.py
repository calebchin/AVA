import json
base = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0138"
ev = json.load(open(base + "/evidence.json"))
cv = json.load(open(base + "/custom_view.json"))
ev["derived"] = {
    "note": "Extra features derived in the agent workdir with custom scripts (custom_view.py, custom_view2.py) using bam_access fetch; shared scripts/ and venv/ untouched.",
    "ref_nm_baseline_tumor": {k: v for k, v in cv["tumor"].items() if k != "alt_reads"},
    "ref_nm_baseline_normal": {k: v for k, v in cv["normal"].items() if k != "alt_reads"},
    "alt_read_geometry": cv["tumor"]["alt_reads"],
    "window_mismatch_localization": {
        "window": "chr14:22253288-22253368 (+/-40bp)",
        "reads_in_window": 194,
        "shared_linked_mismatch": {
            "position_offset": "+1 (chr14:22253329)",
            "read_base_G_vs_consensus_A": 9,
            "interpretation": "9/10 alt reads that show an extra mismatch all carry G at the ADJACENT base chr14:22253329; only 1 non-consensus call cluster exists in the window and it exactly co-occurs with the candidate A. Consistent alternate haplotype: [C>A at 22253328, T?>G at 22253329]."
        },
        "alt_read_mismatch_detail": [
            {"start": 22253255, "nm": 2, "extra_mism": ["+1:G"]},
            {"start": 22253259, "nm": 2, "extra_mism": ["+1:G"]},
            {"start": 22253279, "nm": 2, "extra_mism": ["+1:G"]},
            {"start": 22253282, "nm": 2, "extra_mism": ["+1:G"]},
            {"start": 22253283, "nm": 2, "extra_mism": ["+1:G"]},
            {"start": 22253289, "nm": 2, "extra_mism": ["+1:G"]},
            {"start": 22253297, "nm": 2, "extra_mism": ["+1:G"]},
            {"start": 22253298, "nm": 3, "extra_mism": ["-8:C", "+1:G"]},
            {"start": 22253301, "nm": 2, "extra_mism": ["+1:G"]},
            {"start": 22253310, "nm": 0, "extra_mism": []},
            {"start": 22253317, "nm": 1, "extra_mism": []}
        ]
    }
}
json.dump(ev, open(base + "/evidence.json", "w"), indent=1)
print("merged derived features into evidence.json")
