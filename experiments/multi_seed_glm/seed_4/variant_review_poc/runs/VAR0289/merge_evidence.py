import json

p = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0289/evidence.json"
ev = json.load(open(p))
ev["derived"] = {
    "note": "custom checks via working-dir copies custom_check.py / mate_check.py (shared extractor untouched)",
    "alt_read_nm_median": 1.0,
    "alt_read_nm_note": "NM=1 for 7/8 alt reads -> the variant base is the only mismatch on those reads; NM=2 for 1 read",
    "alt_fragment_starts": ["130174313","130174354","130174363","130174383","130174384","130174387","130174388","130174395"],
    "alt_mate_coverage_of_locus": 0,
    "alt_mate_coverage_note": "no mate covers the locus (inserts ~330-520bp); no mate-level contradiction",
    "refseq_via_helper_unavailable": True,
    "custom_mismatch_vs_ref_check": "not possible: reference sequence unavailable (all N); relied on NM tags instead"
}
json.dump(ev, open(p, "w"), indent=2)
print("evidence.json updated with derived block")
