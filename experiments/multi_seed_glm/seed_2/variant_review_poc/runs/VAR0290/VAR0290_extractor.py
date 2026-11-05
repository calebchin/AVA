"""VAR0290 pass 6 (final): merge derived features into evidence.json, print summary."""
import json

BASE = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0290"

ev = json.load(open(f"{BASE}/evidence.json"))

derived = {
    "derived_by": "VAR0290_extractor.py (my copy of shared extractor; passes 2-5)",
    "modifications_vs_shared_extractors": [
        "pass2: rebuilt local ref consensus from non-duplicate high-BQ reads over +-bp windows; list true per-read mismatches vs consensus (not raw aligned positions); mate-coverage check of each alt fragment",
        "pass3/4: 5'/3'-end distances (d5/d3) for every read at the site, per-bin alt rates, read1/read2 + strand orientation tallies, reference-consensus window 'TTTCCTAGATAAAGGGTGAAT' (site = first A of AAA run followed by GGG)",
        "pass5: NM background for ref reads (68/73 NM=0) vs alt reads (NM 1-3 each); tail-BQ profile of alt reads (alt base BQ 22-32 vs tail5 mean 34-41) and conditional alt rate by 3'-end bin",
        "pass6: merged everything below into evidence.json",
    ],
    "tumor_read1read2": {"alt": {"r2_fwd": 5, "r1_rev": 1}, "ref": {"r1_fwd": 15, "r1_rev": 22, "r2_fwd": 14, "r2_rev": 22}},
    "tumor_alt_end_placement": [
        {"qn": "K00139:315:HKKFGBBXX:3:2218:19716:41171", "d3": 3, "bq": 32, "mq": 60, "nm": 1, "read": "r2", "fwd": True},
        {"qn": "K00139:315:HKKFGBBXX:3:2125:16133:7716", "d3": 3, "bq": 32, "mq": 54, "nm": 2, "read": "r2", "fwd": True},
        {"qn": "K00139:315:HKKFGBBXX:1:1126:26984:42648", "d3": 7, "bq": 27, "mq": 60, "nm": 1, "read": "r2", "fwd": True},
        {"qn": "K00139:315:HKKFGBBXX:3:1127:14722:4287", "d3": 13, "bq": 11, "mq": 60, "nm": 1, "read": "r2", "fwd": True},
        {"qn": "K00139:315:HKKFGBBXX:1:1220:26781:12480", "d3": 29, "d5": 28, "bq": 22, "mq": 29, "nm": 3, "read": "r2", "fwd": True},
        {"qn": "K00139:315:HKKFGBBXX:1:1209:4989:36582", "d5": 12, "d3": 98, "bq": 27, "mq": 3, "nm": 2, "read": "r1", "fwd": False},
    ],
    "tumor_conditional_alt_rate": {
        "d3_le_15": {"reads": 20, "alt": 4, "rate": 0.20},
        "d3_le_5": {"reads": 10, "alt": 2, "rate": 0.20},
        "d3_gt_15": {"reads": 59, "alt": 2, "rate": 0.034},
        "interior_d5_gt15_and_d3_gt15": {"reads": 49, "alt": 1, "rate": 0.020, "note": "the 1 interior alt read is mq=29 bq=22"},
    },
    "normal_conditional_alt_rate": {
        "d3_le_15": {"reads": 16, "alt": 1, "rate": 0.062, "note": "alt read bq=11 d3=6"},
        "d3_gt_15": {"reads": 40, "alt": 0, "rate": 0.0},
    },
    "alt_tail_bq_profile": [
        {"d3": 3, "alt_bq": 32, "tail5_mean": 38.0, "tail10_mean": 38.5, "read_median_bq": 42},
        {"d3": 3, "alt_bq": 32, "tail5_mean": 40.0, "tail10_mean": 37.4, "read_median_bq": 42},
        {"d3": 7, "alt_bq": 27, "tail5_mean": 41.0, "tail10_mean": 37.5, "read_median_bq": 42},
        {"d3": 13, "alt_bq": 11, "tail5_mean": 40.0, "tail10_mean": 34.4, "read_median_bq": 42},
        {"d3": 98, "alt_bq": 27, "tail5_mean": 34.0, "tail10_mean": 38.0, "read_median_bq": 42, "mq": 3, "other_mismatch": "G at 240185700 C>T bq37"},
        {"d3": 29, "alt_bq": 22, "tail5_mean": 34.0, "tail10_mean": 28.9, "read_median_bq": 37, "mq": 29, "other_mismatch": "G at 240185721 A>G"},
    ],
    "nm_background": {"tumor_ref": {"0": 68, "1": 3, "2": 1, "4": 1}, "tumor_alt_nm_list": [1, 1, 2, 1, 3, 2],
                      "normal_ref": {"0": 50, "1": 1, "2": 2, "3": 1, "5": 1}},
    "mate_check": "no mate of any alt fragment covers the site (no within-fragment confirmation possible)",
    "local_misalignment_check": "only 3 BQ>=20 mismatches in 3'-terminal-13bp windows within +-25bp (all = the site G's), 4 interior mismatches elsewhere; no soft clips, no indels within +-25, no elevated NM in alt reads -> no local misalignment/indel-slippage signature",
    "ref_context_window": "TTTCCTAGATAAAGGGTGAAT (center 11 = site); site = first base of AAA homopolymer adjacent to GGG",
}

ev["derived_features"] = derived
json.dump(ev, open(f"{BASE}/evidence.json", "w"), indent=1)

# compact check
print("evidence.json keys:", sorted(ev.keys()))
print("derived ok:", "derived_features" in ev)