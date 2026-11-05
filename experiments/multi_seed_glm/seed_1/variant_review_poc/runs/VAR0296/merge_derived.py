import json
p = "evidence.json"
d = json.load(open(p))
d["derived"] = {
    "note": "Features derived via modified-copy view (scratch_end_dist.py, scratch_alt_qlen.py); extractor copy VAR0296_extractor.py unused-modified: baseline end-distance distribution of ref reads added.",
    "tumor_ref_frac_enddist_le5": 0.0759,
    "tumor_ref_frac_enddist_le30": 0.4759,
    "tumor_ref_median_enddist": 32,
    "tumor_alt_median_enddist": 7.5,
    "tumor_alt_enddist_le30_binom_p_vs_ref_baseline": 0.002629,
    "tumor_alt_enddist_le5_binom_p_vs_ref_baseline": 0.1187,
    "tumor_alt_qlen_range": [53, 151],
    "tumor_alt_ref_starts": [89391880, 89391902, 89391921, 89392003, 89392014, 89392018, 89392019, 89392020],
    "tumor_alt_distinct_ref_starts_le13bp_span_cluster": 5,
    "normal_alt_bq": 11,
    "normal_alt_enddist_le30_binom_note": "single normal alt read at BQ11 is consistent with random sequencing error"
}
json.dump(d, open(p, "w"), indent=2)
print("merged")
