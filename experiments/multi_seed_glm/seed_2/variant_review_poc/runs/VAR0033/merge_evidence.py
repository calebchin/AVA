import json
ev = json.load(open("evidence.json"))
ev["derived_features"] = {
    "source": "custom scripts VAR0033_deepdive.py / altread_debug.py+mm_bq.py / neighbor_scan.py in this workdir",
    "tumor_ref_nm_median": 0.0,
    "tumor_ref_nm_mean": 0.06,
    "tumor_ref_nm_max": 1,
    "tumor_alt_nm_list": [4, 3, 6, 4, 3],
    "alt_read_extra_mismatches_md": [
        {"start": 129752502, "nm": 4, "extra_CtoT": "rel -7,-6 (1-based 129752534/535, BQ 32/27) + rel +10 (1-based 129752551, BQ 11)"},
        {"start": 129752507, "nm": 3, "extra_CtoT": "rel +4 (1-based 129752545, BQ 11) + rel +17 (1-based 129752558, BQ 11)"},
        {"start": 129752509, "nm": 6, "extra_CtoT": "rel -7,-6 (BQ 22/11) + rel +3,+4 (BQ 27/22) + rel +7 (BQ 27)"},
        {"start": 129752524, "nm": 4, "extra_CtoT": "rel +3,+4,+7 (BQ 37/32/42)"},
        {"start": 129752527, "nm": 3, "extra_CtoT": "rel -7,-6 (BQ 42/32)"}
    ],
    "neighbor_pos_129752534_rel_minus7": {"pileup": "C100:T4", "T_reads": ["+486(BQ11,NM=1)", "+502(NM=4)", "+509(NM=6)", "+527(NM=3)"]},
    "neighbor_pos_rel_plus4": {"pileup": "C85:T3", "T_reads": ["+509", "+511(BQ11,NM=1)", "+524"]},
    "reverse_strand_extra_mismatches_near_variant": 0,
    "tumor_vs_normal_fisher_p_approx": 0.6,
    "note": "window-mismatch count in first deepdive run is unreliable (dict-mapping bug); per-position counts above are from corrected neighbor_scan.py"
}
json.dump(ev, open("evidence.json", "w"), indent=2)
print("merged; top keys:", list(ev.keys()))
