#!/usr/bin/env python
"""Merge my derived features into evidence.json (runs in VAR0237 dir)."""
import json

ev = json.load(open("evidence.json"))
ev["derived_features"] = {
    "custom_scripts": ["VAR0237_extra_views.py", "VAR0237_divergence.py",
                       "VAR0237_minority.py", "VAR0237_spans.py"],
    "tumor_ref_nm": {"n": 38, "mean": 0.421, "median": 0, "max": 3,
                     "dist": {"0": 28, "1": 5, "2": 4, "3": 1}},
    "tumor_ref_mq": {"mean": 44.658, "median": 48.5, "mq0": 2, "lt20": 4},
    "tumor_ref_strand": "10 fwd / 28 rev",
    "tumor_alt_read_detail": [
        {"qname_suffix": s, "strand": rev, "bq": 42, "mq": mq, "nm": nm,
         "softclip": 0, "cigar_indels": 0, "ref_start": rs, "mate_start": ms,
         "insert": ins, "divergences_vs_consensus": div}
        for s, rev, mq, nm, rs, ms, ins, div in [
            ("15205", "-", 25, 4, 29359213, 29359049, 313,
             ["29359263 G>T", "29359310 T>A", "29359345 G>T", "29359346 G>A"]),
            ("33875", "-", 40, 3, 29359235, 29359020, 362,
             ["29359263 G>T", "29359345 G>T", "29359346 G>A"]),
            ("18000", "-", 37, 3, 29359241, 29359024, 334,
             ["29359263 G>T", "29359345 G>T", "29359346 G>A"]),
            ("20760", "-", 0, 4, 29359246, 29358836, 533,
             ["29359263 G>T", "29359310 T>A", "29359345 G>T", "29359346 G>A"]),
            ("7979", "-", 9, 3, 29359250, 29359028, 343,
             ["29359263 G>T", "29359345 G>T", "29359346 G>A"]),
            ("30148", "-", 0, 3, 29359267, 29359038, 334,
             ["29359310 T>A", "29359345 G>T", "29359346 G>A"]),
        ]],
    "alt_haplotype_note": (
        "all 6 tumor alt reads share a 3-4 position divergent haplotype vs the local "
        "pileup consensus: 29359263 G>T (5/6), 29359310 T>A (3/6), 29359345 G>T (6/6), "
        "29359346 G>A adjacent double-mismatch (6/6); each read NM 3-4 equals exactly "
        "these mismatches; no indels or soft clips"),
    "tumor_divergent_pop_at_29359346_G_A": {"reads": 14, "of_depth": 43, "frac": 0.326,
                                            "rev": 14, "mq_median": 25, "mq0": 3, "nm_median": 2},
    "normal_divergent_pop_at_29359346_G_A": {"reads": 11, "of_depth": 40, "frac": 0.275,
                                             "rev": 9, "mq_median": 40, "mq0": 3, "nm_median": 2,
                                             "note": "all 11 span 29359345 and all carry G there (0/11 T)"},
    "tumor_div_pop_29359263_G_T": {"reads": 15, "of_depth": 78, "frac": 0.192,
                                   "rev": 14, "mq_median": 22, "nm_median": 2},
    "normal_div_pop_29359263_G_T": {"reads": 9, "of_depth": 66, "frac": 0.14, "rev": 9,
                                    "mq_median": 13, "mq0": 4, "nm_median": 2,
                                    "note": "none of the 9 normal carriers covers 29359345"},
    "tumor_div_pop_29359310_T_A": {"reads": 9, "of_depth": 68, "frac": 0.132,
                                   "rev": 8, "mq_median": 24, "nm_median": 2},
    "normal_div_pop_29359310_T_A": {"reads": 3, "of_depth": 55, "frac": 0.055,
                                    "rev": 3, "mq_median": 13, "nm_median": 2},
    "two_divergent_populations": (
        "pop1 (present in BOTH samples; NM 1-2, mixed MQ incl several MQ40 reads, "
        "heavily reverse-biased): diverges only at 29359346 G>A and carries G at "
        "29359345 (8 tumor reads, 4-5 of them MQ>=23, NM1). pop2 (tumor-only, exactly "
        "the 6 alt reads): pop1 divergence plus extra G>T@29359263, T>A@29359310 and "
        "G>T@29359345, i.e. the adjacent double-mismatch 29359345 G>T + 29359346 G>A "
        "plus 2 more scattered divergences"),
    "neighborhood_scan": (
        "+-60bp minority bases >=15% of pileup in tumor: 29359205 C 18%, 29359206 T 17%, "
        "29359263 T 23%, 29359286 C 28.9%, 29359346 A 32.6%, 29359445 G 18.2%; in normal: "
        "29359286 C 23.9%, 29359346 A 27.5%, 29359445 G 23.5% plus scattered 1-read minorities"),
    "depth_profile": ("irregular in both samples: 1x at 29359144 rising steadily to 77x at "
                      "29359285, 44x at locus, falling to 2-3x by 29359520; the same shape in "
                      "tumor and normal (not a tumor-specific coverage artifact)"),
}
json.dump(ev, open("evidence.json", "w"), indent=2)
print("evidence.json augmented; top-level keys:", list(ev.keys()))