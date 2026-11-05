import json
p = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0327/evidence.json"
d = json.load(open(p))
d["custom_features"] = {
    "note": "Derived via modified extractor copies (VAR0327_extract.py, VAR0327_ctx2.py, VAR0327_checkBQ.py in this run dir); shared script unmodified.",
    "adjacent_site_pos_77993445": {
        "tumor_bases": "G x44 (44/44)", "normal_bases": "C x66 (66/66)",
        "tumor_bq_median": 42, "tumor_bq_min": 32, "normal_bq_median": 42},
    "cc_gg_cluster": "adjacent double substitution C>G chr5:77993444 + C>G chr5:77993445, both on 100% of tumor reads; reference G at 77993446 already present in both samples",
    "tumor_nm_all_reads": "NM=2 exactly on all 44 alt reads (median 2.0, max 2.0, min 2.0)",
    "normal_nm_at_locus": "median 0.0; counts {0:64, 1:2}",
    "interpretation": "tumor NM(2) - normal NM(0) = the two adjacent CC>GG mismatches; 0 tumor reads carry any OTHER mismatch (checked +-120bp consensus-vs-normal comparison, excluding +-3bp around the cluster) -> not a shifted/repeat-misaligned pileup",
    "window_consensus_diffs_tumor_vs_normal_minus120_plus120": [
        {"pos_1based": 77993444, "tumor": "G", "normal": "C"},
        {"pos_1based": 77993445, "tumor": "G", "normal": "C"}],
    "positions_with_gt5pct_nondominant_bases_or_indels_in_window": "none in either sample (plus-120bp window)",
    "tumor_cigars": "all pure M (no I/D/softclip) across 44 reads",
    "germline_check": "normal 66/66 C at both sites at 66x -> variant absent in matched normal"
}
json.dump(d, open(p, "w"), indent=2)
print("evidence.json updated with custom_features")
