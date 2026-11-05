#!/usr/bin/env python
"""Merge extractor evidence.json with custom derived features (VAR0247)."""
import json, collections

P = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0247/evidence.json"
with open(P) as f:
    ev = json.load(f)

custom = {
    "custom_features": {
        "method": "copied extractor's pileup view into custom scripts using bam_access "
                  "(no extractor source changes needed; features added): per-alt-read MD-tag "
                  "mismatch lists, alt-read qname/mate structure, ref-read NM baseline, and a "
                  "+/-25bp window scan (read-consensus reference, since no FASTA is exposed)",
        "alt_reads_detail": [
            {"qname": "K00139:315:HKKFGBBXX:1:1106:8338:30816", "read_in_pair": 2, "strand": "+",
             "ref_start": 99883165, "qlen": 58, "alt_read_offset": 38, "alt_bq": 42,
             "mapq": 60, "nm": 3, "other_mismatches": [
                 {"ref_pos": 99883195, "ref": "C", "alt_call": "T", "bq": 11},
                 {"ref_pos": 99883196, "ref": "C", "alt_call": "T", "bq": 11}]},
            {"qname": "K00139:315:HKKFGBBXX:3:2221:26984:40468", "read_in_pair": 2, "strand": "+",
             "ref_start": 99883166, "qlen": 66, "alt_read_offset": 37, "alt_bq": 22,
             "mapq": 60, "nm": 3, "other_mismatches": [
                 {"ref_pos": 99883205, "ref": "G", "alt_call": "T", "bq": 27},
                 {"ref_pos": 99883207, "ref": "C", "alt_call": "T", "bq": 11}]},
            {"qname": "K00139:315:HKKFGBBXX:3:1205:20488:17789", "read_in_pair": 2, "strand": "+",
             "ref_start": 99883182, "qlen": 61, "alt_read_offset": 21, "alt_bq": 11,
             "mapq": 60, "nm": 5, "other_mismatches": [
                 {"ref_pos": 99883205, "ref": "G", "alt_call": "A", "bq": 11},
                 {"ref_pos": 99883206, "ref": "G", "alt_call": "A", "bq": 11},
                 {"ref_pos": 99883214, "ref": "T", "alt_call": "A", "bq": 11},
                 {"ref_pos": 99883215, "ref": "T", "alt_call": "A", "bq": 11}]},
            {"qname": "K00139:315:HKKFGBBXX:3:2124:3354:31713", "read_in_pair": 2, "strand": "+",
             "ref_start": 99883189, "qlen": 61, "alt_read_offset": 14, "alt_bq": 37,
             "mapq": 60, "nm": 4, "other_mismatches": [
                 {"ref_pos": 99883205, "ref": "G", "alt_call": "T", "bq": 11},
                 {"ref_pos": 99883206, "ref": "G", "alt_call": "T", "bq": 11},
                 {"ref_pos": 99883228, "ref": "A", "alt_call": "C", "bq": 11}]}
        ],
        "alt_fragment_support": {
            "unique_qnames": 4, "all_read_in_pair": 2, "mates_at": [99883383, 99883531, 99883531, 99883531],
            "not_a_duplicate_stack": True,
            "note": "4 independent fragments; mates (R1, reverse side) do not overlap the locus, "
                    "so no orthogonal read-in-pair confirmation exists"
        },
        "ref_read_nm_baseline_tumor": {"n": 62, "median": 0, "mean": 0.39, "max": 4},
        "ref_read_nm_baseline_normal": {"n": 37, "median": 0, "mean": 0.41, "max": 4},
        "window_scan_pm25bp": {
            "note": "per-position read-consensus (ref FASTA not exposed); only non-consensus calls listed",
            "candidate_pos_nonconsensus": [
                {"pos": 99883204, "call": "T", "fq": 42}, {"pos": 99883204, "call": "T", "fq": 37},
                {"pos": 99883204, "call": "T", "fq": 22}, {"pos": 99883204, "call": "T", "fq": 11}],
            "only_pos_with_2plus_bq_ge25_nonconsensus_in_window": 99883204,
            "all_other_window_discrepancies": "singletons or pairs, all baseq 11-14; nearest high-bq "
                                              "elsewhere: T27@99883205 (1 read of the candidate's own alt set)",
            "no_paralog_haplotype": "extra mismatches on alt reads occur at scattered ref positions with "
                                    "inconsistent alt alleles at bq 11 -> low-quality-cycle errors, not a "
                                    "shared misalignment haplotype; ref reads (NM median 0) align cleanly"
        },
        "normal_alt_call_absent_at_bq0": "pileup with min_base_quality=0: 0 T calls in 37 normal reads "
                                          "(not even a low-bq singleton)"}
}
# drop the helper note dict (string in dict form) -> keep as note fields
ev["custom_features"].pop("method", None) if False else None
nf = dict(custom["custom_features"])
nf["method"] = custom["custom_features"]["method"]
ev["custom_features"] = nf

with open(P, "w") as f:
    json.dump(ev, f, indent=2)
print("merged; keys:", list(ev.keys()))