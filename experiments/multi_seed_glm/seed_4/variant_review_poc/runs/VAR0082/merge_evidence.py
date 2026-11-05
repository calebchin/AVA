import json
p = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0082/evidence.json"
ev = json.load(open(p))
ev["custom_features"] = {
    "method": "modified extractor copy VAR0082_extractor.py + extra_view3.py (per-read CIGAR gap/clip audit and ref-aligned context window 32260553-32260564)",
    "tumor_alt_reads_all_read_context_summary": "all 5 alt reads display CCCCCC|CTGCC at 32260553-560..564 i.e. C at site and C,C,T,G,C,C at 559-564 identical to ref reads' CCCCC|ACCTGCC apart from site base",
    "alt_reads_with_1D_at_32260540": 3,
    "alt_reads_with_5p_softclip": 2,
    "alt_mate_starts": [32261018, 32260774, 32260752, 32260961, 32261035],
    "alt_read_starts": [32260514, 32260520, 32260521, 32260542, 32260542],
    "alt_qpos_qlen": [[43,56],[37,53],[36,54],[20,61],[25,55]],
    "strand_of_site_reads_fwd_rev": {"tumor": [13, 18], "normal": [3, 33]},
    "tumor_reads_with_shared_1D@32260540": "present in both tumor (18/31 primary) and normal (17/36) -> germline/shared alignment feature, not tumor-specific",
    "tumor_only_softclips_at_start_32260542": "4 reads (4S/9S) in tumor vs none in normal",
    "normal_nonref_at_site": "1 read G bq7 (different allele, sub-BQ20)",
    "context_upstream_downstream": "site A at 32260558 flanked by C-runs: 32260553-557 CCCCC (upstream) and 32260559-560 CC (downstream); alt C extends the C-run",
    "site_error_background": "normal: 1/36 non-ref (G,bq7, forward? strand '-') -> site generates occasional low-BQ errors; observed tumor C count 5 exceeds naive site error rate",
    "shift_artifact_test": "alt reads agree with ref reads at every neighboring displayed position (553-557, 559-564) -> no 1bp-shift/indel-shift signature"
}
json.dump(ev, open(p, "w"), indent=2)
print("merged; keys:", list(ev.keys()))
