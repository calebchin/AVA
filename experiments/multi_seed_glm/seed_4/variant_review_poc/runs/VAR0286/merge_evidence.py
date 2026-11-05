#!/usr/bin/env python
"""Merge custom derived features into VAR0286 evidence.json (working-dir file only)."""
import json

BASE = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0286"

with open(f"{BASE}/evidence.json") as fh:
    ev = json.load(fh)
with open(f"{BASE}/custom_features.json") as fh:
    custom = json.load(fh)
with open(f"{BASE}/context_features.json") as fh:
    ctx = json.load(fh)

derived = {
    "method_note": ("Derived features added by working-dir copy VAR0286_extractor.py and "
                    "check_context.py (shared script untouched). Reference for mismatch calling is "
                    "the pileup consensus (no FASTA available); consensus at site: tumor G=39,T=3; "
                    "normal G=53."),
    "ref_read_nm_baseline": {k: v["ref_summary"] for k, v in custom.items() if isinstance(v, dict) and "ref_summary" in v},
    "alt_read_co_mismatches": {k: v["alt_detail"] for k, v in custom.items() if isinstance(v, dict) and "alt_detail" in v},
    "neighborhood_pileup_within_30bp": {
        tag: {str(p): c for p, c in v["pos_counts"].items()}
        for tag, v in ctx.items()
    },
    "alt_read_qnames": {tag: v["alt_qnames"] for tag, v in ctx.items()},
    "summary_derived": {
        "tumor_alt_reads_all_carry_adjacent_85701892T": True,
        "tumor_alt_reads_with_extra_G_over_C_to_T_mismatch_within_11bp": {"read1@85701847": ["85701892(BQ11)"], "read2@85701858": ["85701892(BQ11)", "85701898(BQ22)"], "read3@85701862": ["85701892(BQ37)", "85701894(BQ32)", "85701898(BQ32)", "85701901(BQ11)"]},
        "tumor_alt_reads_sharing_T_at_85701898": 2,
        "normal_T_singletons_same_neighborhood": {"85701891": "1/54", "85701894": "1/56"},
        "local_context_low_complexity": "variant G flanked by T-run: read contexts 'GACTCTTTTTTTTGTTTCTTG' / 'GACTCTTTTTTTTGTTTTTTG' / 'GACTCTTTTTTTTTTTTTTTT'",
        "alt_reads_all_read2_forward_strand_distinct_fragments": {"qnames_distinct": True, "all_is_read2": True, "all_proper_pair": True, "tlen": [377, 453, 381]},
    },
}

ev["derived_features"] = derived
with open(f"{BASE}/evidence.json", "w") as fh:
    json.dump(ev, fh, indent=2, default=str)
print("evidence.json updated with derived_features")