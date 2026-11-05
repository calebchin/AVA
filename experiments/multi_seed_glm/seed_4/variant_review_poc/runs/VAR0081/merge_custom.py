#!/usr/bin/env python
"""Merge custom derived features into VAR0081 evidence.json (extractor output extended)."""
import json

P = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0081/evidence.json"
ev = json.load(open(P))

ev["custom_analysis"] = {
    "note": ("Derived with the working-dir copy VAR0081_extractor.py and companion scripts "
             "(deep_look.py, deep_look2.py, deep_look3.py, deep_look4.py) via bam_access. "
             "No labels/annotations/callers/web used."),
    "tumor_alt_orientation": {
        "alt_reads_forward": 9, "alt_reads_reverse": 0,
        "alt_reads_all_read1": 9, "alt_reads_any_read2": 0,
        "ref_reads_forward": 17, "ref_reads_reverse": 21,
        "ref_reads_forward_read1": 15, "ref_reads_forward_read2": 2,
        "mate_of_alt_reads_cover_site": 0, "alt_fragments_tlen_range_bp": [313, 472],
        "ref_reads_tlen_range_bp": [102, 687],
    },
    "read_end_geometry": {
        "alt_dist_right_bp": [0, 0, 1, 18, 25, 27, 29, 29, 29],
        "alt_dist_right_gap_2_to_17": True,
        "alt_frac_within_30bp_of_right_end": 1.0,
        "ref_forward_dist_right_bp": [0, 0, 1, 2, 3, 7, 24, 34, 38, 39, 58, 73, 77, 80, 114, 117, 117],
        "ref_forward_frac_within_30bp": 0.412,
        "approx_P_all9alt_le30bp_if_real": 0.0003,
        "alt_bases_at_bq11": 2, "alt_bases_at_bq11_distances_from_right_end": [0, 29],
        "alt_base_q342_at_last_two_bases_of_107bp_57bp_reads": True,
    },
    "neighbor_mismatch_context": {
        "alt_reads_with_extra_mismatches_within_5bp_downstream": 3,
        "example_offsets_vs_site": {"tumor_K00139_3_2118": [1, 13, 18], "tumor_K00139_7_1113": [1, 2, 22], "tumor_K00139_1_2128": [3, 18]},
        "alt_reads_mapq_35_44": 4, "alt_reads_with_softclip": 2,
        "local_sporadic_error_rate_fwd_positions_plus1_to_plus18_pct": 4.2,
        "local_sporadic_error_rate_rev_pct": 2.9,
    },
    "sequence_context": {
        "site_1based": 105598606, "ref_base": "G", "context": "TTTTTTTTTTTTTT|G|AGAGAGAAGTCA",
        "upstream_T_homopolymer": "1bp upstream ends a 14-bp T run (105598592-105598605)",
        "downstream_AG_dinucleotide_repeat": "105598607-105598620 approx (A/G alternation)",
        "tumor_consensus_at_site": {"G": 38, "T": 9},
        "normal_consensus_at_site": {"G": 25},
    },
    "interpretation": ("Alt support exists only in forward read1 reads whose 3' end lies within 30 bp "
                       "of the site (3/9 within 2 bp, 2/9 with BQ 11), with adjacent downstream mismatch "
                       "clusters and soft-clips on the lower-MAPQ subset, at the junction of a 14-bp "
                       "T homopolymer and an AG repeat. No reverse-strand, no read2, no mid-read, and no "
                       "mate corroboration; normal has 0/25 alt."),
}

with open(P, "w") as fh:
    json.dump(ev, fh, indent=2)
print("merged; keys:", sorted(ev.keys()))