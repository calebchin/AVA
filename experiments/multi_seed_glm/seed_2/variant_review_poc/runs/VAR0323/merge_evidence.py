#!/usr/bin/env python
"""Merge custom derived features into evidence.json (extractor output preserved)."""
import json

P = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0323/evidence.json"
with open(P) as fh:
    ev = json.load(fh)

ev["custom_features"] = {
    "note": "Derived by running modified/extra code (VAR0323_extractor.py copy; custom_features.py, check_haplotype.py) using bam_access only. No reference FASTA available, so consensus bases (>=BQ20 majority) were used as 'ref' for per-column comparison.",
    "tumor": {
        "ref_read_NM_distribution_all_locus_reads": {"0": 146, "1": 2, "2": 6, "5": 1},
        "alt_read_NM_interpretation": "every alt read has NM=2 and its only 2 mismatches in the +/-30bp window are exactly the adjacent haplotype bases; no other mismatch cluster anywhere in the window",
        "high_disagreement_columns_60bp_window": "none besides offsets -1 and 0 (no local misalignment/indel signature)",
        "per_column_counts_offset_-3_to_+3": {
            "-3": "C:155", "-2": "A:155", "-1": "T:152 (incl. all BQ37-42) + C:3 (BQ42, all NM=2)",
            "0": "A:151 + T:3 (BQ42, NM=2) + G:1 (BQ11, NM=5)", "+1": "C:156", "+2": "T:155", "+3": "C:155",
        },
        "two_base_haplotype_at(-1,0)": {
            "TA(ref)": {"n": 150}, "CT(alt haplotype)": {"n": 3, "bq_pair": [42, 42]},
            "TG(noisy)": {"n": 1, "bq_pair": [11, 11]},
        },
        "alt_reads_fragment_detail": [
            {"qname": "K00139:315:HKKFGBBXX:3:2116:13504:47676", "start": 64773999, "mate_start": 64774322, "tlen": 457, "strand": "+", "readlen": 90},
            {"qname": "K00139:315:HKKFGBBXX:5:1111:19077:10669", "start": 64774046, "mate_start": 64773771, "tlen": -418, "strand": "-", "readlen": 143},
            {"qname": "K00139:315:HKKFGBBXX:5:1105:31328:43175", "start": 64774062, "mate_start": 64774358, "tlen": 377, "strand": "+", "readlen": 146},
        ],
        "alt_reads_tiles": ["3:2116", "5:1111", "5:1105"],
        "consensus_context_60bp": "AAATTCAACACCTTATAGAAATTTGTACAT[A]CTCTTTCTGTACAACCAGACCTGTACTAGT",
        "normal_shared_fragment_key_matches": "0/3 (no alt fragment (start,mate,tlen) key found in normal fetch)",
    },
    "normal": {
        "ref_read_NM_distribution": {"0": 82},
        "per_column_counts_offset_-3_to_+3": {"-3": "C:82", "-2": "A:82", "-1": "T:81 (no C)", "0": "A:82 (no T)", "+1": "C:83", "+2": "T:84", "+3": "C:84"},
        "two_base_haplotype_at(-1,0)": {"TA(ref)": {"n": 80}, "CT(alt haplotype)": {"n": 0}},
    },
    "interpretation_numbers": {
        "alt_vaf": "3/154 = 0.0195",
        "random_error_expectation": "at BQ42 per-base error ~6e-5, depth 155 => ~0.01 expected erroneous alt reads; 3 correlated alt reads sharing one 2bp haplotype are inconsistent with independent random errors",
        "haplotype_linkage": "3/3 alt reads carry BOTH adjacent changes (C at -1 and T at 0); 0 tumor reads carry either change alone; normal: 0/80",
    },
}
json.dump(ev, open(P, "w"), indent=2)
print("evidence.json updated with custom_features")