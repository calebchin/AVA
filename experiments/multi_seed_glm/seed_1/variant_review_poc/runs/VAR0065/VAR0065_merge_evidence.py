#!/usr/bin/env python
"""Merge derived features (custom views) into evidence.json for VAR0065."""
import json

EV = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0065/evidence.json"

derived = {
    "provenance": "custom views derived in VAR0065_custom.py/2/region.py/quality.py/mates.py (private run dir); reference baseline reconstructed from NM=0 ref reads at the locus",
    "mate_analysis": {
        "alt_reads_with_mate_covering_locus": 0,
        "mate_contradictions": 0,
        "mates_detail": [
            {"read": "K00139:315:HKKFGBBXX:5:2222:10815:22061", "mate_start": 12700987, "covers": False},
            {"read": "K00139:315:HKKFGBBXX:3:2120:26872:27968", "mate_start": 12700792, "covers": False},
            {"read": "K00139:315:HKKFGBBXX:3:1227:25634:22026", "mate_start": 12700900, "covers": False},
            {"read": "K00139:315:HKKFGBBXX:5:1120:21350:45689", "mate_start": 12700886, "covers": False}
        ],
        "insert_sizes": [552, 333, 440, 356],
        "alt_reads_all_read2_forward": True
    },
    "read_population_comparison_pm15_window": {
        "ref_reads_n": 50,
        "ref_reads_lowbq_flank_bases_distr": "49/50 have <=2 bases with BQ<=15 (mean 0.12, max 2)",
        "ref_reads_highBQ_flank_mismatches_total": 1,
        "ref_meanBQ_at_site": 40.8,
        "alt_reads_n": 4,
        "alt_reads_lowbq_flank_bases_per_read": [0, 10, 5, 7],
        "alt_reads_highBQ_flank_mismatches_per_read": [0, 0, 0, 2],
        "alt_reads_meanBQ_per_read": [39.6, 29.9, 32.2, 30.8],
        "alt_reads_nm_per_read": [1, 3, 4, 6],
        "ref_reads_nm_mean": 0.02
    },
    "corruption_zone_congruence": {
        "description": "in all 3 alt reads long enough to cover it, a low-BQ (Q<=11/22) mismatch cloud occupies the SAME reference span immediately downstream of the variant (dp+2..+12); ref reads show no such cloud anywhere in the window",
        "alt_read_error_positions_dp": [[3, 4], [2, 4, 5], [4, 6]],
        "bq_of_alt_read_error_bases": [11, 11, 22],
        "starts_within_bp_downstream_of_variant": 2,
        "one_alt_call_at_terminal_cycle": {"read": "K00139:315:HKKFGBBXX:5:2222:10815:22061", "cycle": "53/54", "BQ": 11}
    },
    "region_wide_mismatch_scan": {
        "tumor": "no reference position in dp-15..+15 other than dp0 has >=2 reads agreeing on a non-ref base at BQ>=25; every flanking non-ref observation is a singleton at BQ<=27 (1 read at dp-15 BQ27 rev-strand)",
        "normal": "entire dp-15..+15 window clean; single non-ref bases only, all BQ<=15",
        "local_ref_context": "...TTTT[G]T ATT TTTTT... variant G preceded by 4 T (dp-4..-1) and followed by T (dp+1): homopolymer-run-adjacent context"
    },
    "alt_haplotype_inconsistency": {
        "description": "the 4 alt reads share only the T call itself; their flanking error positions are mutually inconsistent (no common alternate haplotype -> not consistent with a real alternate sequence source such as a paralog or contaminant haplotype)"
    },
    "supporting_files": ["custom_views.json", "custom2_out.txt", "mates_out.txt", "region_out.txt", "quality_out.txt"]
}

with open(EV) as fh:
    ev = json.load(fh)
ev["derived"] = derived
with open(EV, "w") as fh:
    json.dump(ev, fh, indent=2)
print("evidence.json updated with derived features")