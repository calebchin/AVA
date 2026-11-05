#!/usr/bin/env python
"""Merge extractor output with VAR0013-derived features into evidence.json."""
import json

BASE = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0013"
with open(f"{BASE}/evidence.json") as fh:
    ev = json.load(fh)
with open(f"{BASE}/evidence_deep.json") as fh:
    deep = json.load(fh)

derived = {
    "note": ("Features derived by agent (VAR0013_extractor.py + controls.py + controls2.py + "
             "md_detail.py + twin_check.py, agent's own copies in its run dir; shared extractor "
             "unmodified): qname-level fragment identity (shared tool only dedup'd by ref_start), "
             "ref-read NM and end-distance controls, window NM baseline, MD-tag mismatch mapping, "
             "pileup at the adjacent reference base."),
    "alt_frag_identity": [
        {"qname": "K00139:315:HKKFGBBXX:3:1202:22203:13763", "lane_tile": "3:1202",
         "readlen": 53, "cigar": "53M", "MQ": 28, "is_r2": True,
         "md": "0G11T0T39", "NM": 3,
         "mismatches_refpos_readbase": [[11556723, "G>A"], [11556735, "T>C"], [11556736, "T>C"]],
         "BQ_at_candidate": 7, "BQ_at_adjacent": 27},
        {"qname": "K00139:315:HKKFGBBXX:3:2115:23594:38956", "lane_tile": "3:2115",
         "readlen": 59, "cigar": "59M", "MQ": 39, "is_r2": True,
         "md": "9T0T48", "NM": 2,
         "mismatches_refpos_readbase": [[11556735, "T>C"], [11556736, "T>C"]],
         "BQ_at_candidate": 42, "BQ_at_adjacent": 42,
         "its_mate": {"span_1based": [11556737, 11556860], "MD": "124 (all match)",
                      "covers_neither_locus_nor_adjacent": True}},
        {"qname": "K00139:315:HKKFGBBXX:1:2117:27938:49223", "lane_tile": "1:2117",
         "readlen": 65, "cigar": "65M", "MQ": 60, "is_r2": True,
         "md": "9T0T54", "NM": 2,
         "mismatches_refpos_readbase": [[11556735, "T>C"], [11556736, "T>C"]],
         "BQ_at_candidate": 27, "BQ_at_adjacent": 42, "mate_far_away_1based_start": 11556246},
    ],
    "alt_distinct_qnames": 3,
    "alt_reads_all_r2": True,
    "alt_into_read_positions": [12, 9, 9],
    "ref_into_read_le12_fraction": [5, 38],
    "twin_adjacent_pos_pileup": {
        "chr19:11556736 (T, adjacent)": {
            "tumor": {"T": 38, "C": 4, "depth_primary": 42},
            "tumor_C_read_qnames_BQ_MQ": [
                ["K00139:315:HKKFGBBXX:1:2117:27938:49223", 42, 60],
                ["K00139:315:HKKFGBBXX:3:1202:22203:13763", 27, 28],
                ["K00139:315:HKKFGBBXX:3:2115:23594:38956", 42, 39],
                ["K00139:315:HKKFGBBXX:7:1222:30952:25190", 32, 60, "this read starts AT 11556736 so cannot cover 11556735; supports adjacent C alone"],
            ],
            "normal": {"T": 56, "A": 1},
            "normal_nonT": [["K00139:316:HKKGKBBXX:1:2112:23868:43615", "A", 11, 40]],
        }
    },
    "ref_read_NM_baseline_at_locus": {"tumor": {"n": 38, "mean": 0.211, "median": 0},
                                      "normal": {"n": 55, "mean": 0.255, "median": 0}},
    "window_NM_baseline_-150_to_+150_primary": {
        "tumor": {"n_reads": 167, "NM0": 144, "NM1": 13, "NM2": 5, "NM3": 3, "NM4plus": 2, "mean": 0.24, "max": 4},
        "normal": {"n_reads": 250, "NM0": 228, "NM1": 15, "NM2": 3, "NM3": 3, "NM4plus": 1, "mean": 0.152, "max": 8},
    },
    "ref_read_end_dist_control": {
        "tumor_ref_ed_sorted": [2, 5, 5, 6, 7, 10, 10, 11, 11, 12, 14, 17, 18, 20, 20, 21, 21,
                                22, 23, 26, 26, 26, 26, 28, 30, 30, 30, 32, 36, 37, 37, 39, 41,
                                43, 45, 55, 58, 60],
        "tumor_ref_ed_le30": "27/38", "tumor_ref_ed_le10": "7/38",
        "implication": "alt reads' end_dist 9-12 bp is within the local ref-read end-distance distribution; the 30bp SOP flag (3/3) mostly reflects local fragment geometry, not alt-specific clustering",
    },
    "alt_reads_no_softclip_no_indels": "all three alt reads are pure M cigars (53M/59M/65M)",
    "window_mapq": {"tumor": {"n": 83, "mean": 59.12, "mq_lt20": 0, "mq0": 0},
                    "normal": {"n": 114, "mean": 59.49, "mq_lt20": 0, "mq0": 0}},
    "no_window_mappability_or_paraolog_signal": "of 167 tumor primary reads in +/-150bp, only 5 have NM=2 and 3 have NM=3 (and the NM=2-3 reads at our two adjcent positions are the alt reads themselves); no broad subpopulation of reads carrying an extra shared mismatch pattern",
}

ev["derived_features_VAR0013"] = derived
with open(f"{BASE}/evidence.json", "w") as fh:
    json.dump(ev, fh, indent=2)
print("merged; evidence.json keys:", list(ev.keys()))