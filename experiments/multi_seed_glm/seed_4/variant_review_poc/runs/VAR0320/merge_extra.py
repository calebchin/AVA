import json
ev = json.load(open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0320/evidence.json"))
ev["custom_extra"] = {
    "note": "Added by VAR0320 custom copy (extra_features.py / pass2.py); shared extractor untouched.",
    "tumor_ref_read_nm": {"n": 154, "mean": 0.08, "median": 0, "min": 0, "max": 3, "p95": 1},
    "normal_ref_read_nm": {"n": 72, "mean": 0.07, "median": 0, "min": 0, "max": 2, "p95": 0},
    "alt_read_mismatches_vs_consensus": [
        {"ref_1based": 19289714, "consensus": "C", "read": "T", "bq": 42, "read_idx": 36},
        {"ref_1based": 19289716, "consensus": "G", "read": "T", "bq": 11, "read_idx": 38},
        {"ref_1based": 19289718, "consensus": "G", "read": "T", "bq": 27, "read_idx": 40},
        {"ref_1based": 19289722, "consensus": "C", "read": "T", "bq": 11, "read_idx": 44},
    ],
    "alt_read_name": "K00139:315:HKKFGBBXX:1:2217:10206:48607",
    "alt_read_cigar": "53M",
    "alt_read_start_1based": 19289678,
    "alt_read_T_homopolymer": {
        "read_idx": "30..44", "len": 15, "ref_1based_span": "19289708..19289722",
        "ref_bases_in_span": "TTTTTTCTGTGTTTC",
        "read_makes_span_all_T": True,
    },
    "mate_overlap_site": False,
    "local_noise_window_19289700_19289730_tumor": {
        "19289714": {"consensus": "C", "noise": {"T": 1}},
        "19289716": {"consensus": "G", "noise": {"T": 1}},
        "19289718": {"consensus": "G", "noise": {"T": 1}},
        "19289722": {"consensus": "C", "noise": {"T": 1}},
        "19289728": {"consensus": "C", "noise": {"A": 1}},
        "19289730": {"consensus": "C", "noise": {"A": 1}},
    },
    "reference_context_1based_19289706_19289730": "G C TTTTTTT C T G T G TTT C A T G T G G C CTCAAGGGC",
}
json.dump(ev, open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0320/evidence.json", "w"), indent=2)
print("merged; keys:", list(ev.keys()))