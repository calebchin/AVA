"""Merge custom deep-dive features into evidence.json."""
import json

D = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0021"

with open(D + "/evidence.json") as f:
    ev = json.load(f)
with open(D + "/VAR0021_deep.json") as f:
    deep = json.load(f)

ev["custom_deep"] = {
    "tool_note": "features derived fromVAR0021_extractor.py (custom copy of shared extractor) + VAR0021_followup.py",
    "alt_reads_all_read2_forward": True,
    "alt_read_right_end_offsets": [8, 8, 11],
    "alt_read_readlengths": [92, 53, 53],
    "alt_read_NM": [2, 2, 3],
    "ref_read_NM_mean": 0.11,
    "ref_read_NM_median": 0,
    "ref_read_NM_dist": {"0": 41, "1": 1, "2": 2},
    "ref_reads_with_companion_T_at_3563111": 0,
    "ref_reads_total": 44,
    "companion_mismatch_at_3563111_in_alt_reads": "3 of 3 (ref A -> read T), all alt reads read T-A at 3563111-3563112 where reference is A-T (coordinated 2-bp displacement)",
    "third_alt_read_extra_mismatch": "chr12:3563122 ref T -> read G, BQ 11 (read NM=3)",
    "alt_read_class_breakdown": {"A_read2": 3, "T_read1": 26, "T_read2": 18},
    "normal_locus_counts": {"T": 33, "C": 1, "A": 0, "G": 0},
    "normal_other_base": "C mismatch on 1 forward read (BQ 42, NM 1), not A",
    "local_context_ref_around_locus": "chr12:3563107-3563117 = G G T G A T G A T C T (ref bases -5..+5 = G G T A T G A T C T)",
    "window_pileup_tumor": deep.get("tumor_window_pileup"),
    "window_pileup_normal": deep.get("normal_window_pileup"),
    "tumor_per_read_locus": deep.get("tumor_per_read"),
    "normal_per_read_locus": deep.get("normal_per_read"),
    "tumor_base_counts_locus": deep.get("tumor_base_counts_locus"),
    "normal_base_counts_locus": deep.get("normal_base_counts_locus"),
}

with open(D + "/evidence.json", "w") as f:
    json.dump(ev, f, indent=1)
print("evidence.json updated with custom_deep; keys:", sorted(ev.keys()))