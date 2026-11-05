import json
p = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0253/evidence.json"
with open(p) as f:
    ev = json.load(f)
ev["derived_features"] = {
    "source": "custom scripts VAR0253_extra_views.py / VAR0253_check2.py (copy of shared extractor logic in VAR0253_extractor.py, extended)",
    "tumor_ref_mq_hist": {"0-9": 3, "10-19": 2, "20-29": 16, "30-39": 1, "40+": 26},
    "normal_ref_mq_hist": {"0-9": 5, "10-19": 1, "20-29": 20, "30-39": 2, "40+": 30},
    "tumor_ref_mq_lt30_fwd_rev": [17, 4],
    "tumor_ref_mq_ge30_fwd_rev": [9, 18],
    "tumor_ref_nm_dist": {"0": 46, "1": 1, "3": 1},
    "normal_ref_nm_dist": {"0": 56, "1": 1, "3": 1},
    "alt_read_subfamily_note": "all 5 tumor alt reads are forward-strand AND MQ 20-29; fwd & MQ<30 ref reads = 17/47 = 0.362; P(all 5 alt reads in that subfamily by chance) ~= 0.362^5 = 0.006",
    "alt_ref_start_spread_bp": 80,
    "tumor_context_pm5_alt_counts": {"13115657(G)": 1, "13115661(G)": 5, "13115666(C)": 1},
    "normal_context_pm5_alt_counts": {"13115661(G)": 1, "13115666(A)": 1},
    "context_note": "no other recurrent nonref base within +/-5bp; singletons only; no clustered local artifact",
    "tumor_alt_read_1_end_dist": "min 13 bp from alignment end (read start 13115551); others 29-96 bp"
}
with open(p, "w") as f:
    json.dump(ev, f, indent=1)
print("merged; keys:", list(ev.keys()))
