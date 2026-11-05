#!/usr/bin/env python
"""Merge derived features into evidence.json (extractor output + my derived views)."""
import json

BASE = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0115"
ev = json.load(open(f"{BASE}/evidence.json"))
cv1 = json.load(open(f"{BASE}/custom_view.json"))
cv2 = json.load(open(f"{BASE}/custom_view2.json"))

ev["derived_features"] = {
    "what_i_added": (
        "custom_view.py: tumor-vs-normal alt-rate Fisher test; consensus-based flanking "
        "mismatch counts (81bp window) per read; alt-read mate references and SA tags. "
        "custom_view2.py: MQ-discordance Fisher test (alt vs ref, MQ<=27 split); alt-read "
        "detail table. context_view.py: base composition of the MQ<=27 read class at the "
        "locus vs the MQ>27 class, and 81bp consensus context. Shared extractor copied "
        "untouched (VAR0115_extractor.py); shared scripts/ and venv/ not modified."
    ),
    "tumor_vs_normal_alt_fisher": cv1["fisher_tumor_vs_normal"],
    "mq_discordance_tumor_fisher": cv2["mq_fisher_tumor"],
    "low_MQ_class_base_composition": {
        "tumor_MQ_le27": {"T": 3, "A": 7},
        "tumor_MQ_gt27": {"T": 57, "A": 1},
        "normal_MQ_le27": {"T": 10, "A": 1},
        "normal_MQ_gt27": {"T": 52, "A": 0},
    },
    "flank_mismatches_vs_consensus_81bp": {
        "tumor": {"ref_mean": 0.1, "ref_max": 4, "alt_mean_per_read": [r["flank_mm_vs_consensus"] for r in cv2["tumor"]["alt"]],
                  "alt_mean": cv2["tumor"]["alt_flank_mm_mean"], "alt_max": cv2["tumor"]["alt_flank_mm_max"]},
        "normal": {"ref_mean": cv2["normal"]["ref_flank_mm_mean"], "ref_max": cv2["normal"]["ref_flank_mm_max"],
                   "alt_mean": cv2["normal"]["alt_flank_mm_mean"], "alt_max": cv2["normal"]["alt_flank_mm_max"]},
    },
    "alt_read_detail": cv2["tumor"]["alt"],
    "normal_alt_read_detail": cv2["normal"]["alt"],
    "alt_mate_refs_tumor": dict(cv2["tumor"]["alt_mate_refs"]),
    "alt_mate_refs_normal": dict(cv2["normal"]["alt_mate_refs"]),
    "alt_reads_with_SA_tags": sum(cv2["tumor"]["alt_sa_counts"]),
    "tumor_alt_read_names": [r["qname"] for r in cv2["tumor"]["alt"]],
}
ev["derived_features"]["notes"] = (
    "The tumor's MQ<=27 (ambiguously mapping) read class holds 7/8 of the alt reads and "
    "skews 7A:3T at this column, while the MQ>27 class is 1A:57T; the single normal alt "
    "read sits in the same MQ27 class. Alt reads are otherwise clean (NM 1-2 vs reference, "
    "1-2 flank mismatches vs pileup consensus, mates on chr19, no SA tags, no duplicates)."
)
json.dump(ev, open(f"{BASE}/evidence.json", "w"), indent=2)
print("wrote merged evidence.json")