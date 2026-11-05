#!/usr/bin/env python
"""Append derived (probe-based) features to evidence.json."""
import json

EV = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0108/evidence.json"

with open(EV) as fh:
    ev = json.load(fh)

ev["derived_extra"] = {
    "note": ("features derived by an ad-hoc fetch-based probe (probe2.py / deep_probe.py) "
             "in the agent's own directory; extractor copy used fetch(pos,pos+1) sampling "
             "because the shared pileup path failed on the remote BAM"),
    "context_majority_seq_pm15": "TTTTTTTTTTTTTGTATAGGCTTATAATGCC",
    "context_site_offset": 15,
    "context_t_homopolymer_len_upstream": 13,  # Ts at pos0-13..pos0-1 incl. the pos0-1 T
    "tumor_spanning_reads": 34,
    "tumor_forward_reads_at_site": 9,   # (7 fwd A + ... see probe2: fwd A=5, fwd T=4)
    "tumor_reverse_reads_at_site": 25,
    "tumor_fwd_A_reads": 5,
    "tumor_fwd_T_reads": 4,
    "tumor_fwd_vaf": 0.444,   # 4/9 forward-strand
    "tumor_rev_vaf": 0.0,     # 0/25 reverse-strand
    "tumor_alt_reads_all_forward_and_read1": True,
    "tumor_alt_reads_all_bq11_floor": True,
    "alt_reads_extra_spurious_T_within_pm10": {  # read start -> list of extra T calls at offsites
        "99761150": [],
        "99761171_a": ["-2", "+2"],
        "99761171_b": [],
        "99761175": ["-2", "+2", "+3", "+8"],
    },
    "alt_reads_with_extra_spurious_T": "2 of 4 calls T at ref=G(-2) and ref=A(+2) 10bp window",
    "tumor_md_tags_of_alt_reads": ["51A1", "28G1A1A10G12", "30A20T1", "24G1A1A0G4A17A1"],
    "tumor_nm_of_alt_reads": [1, 4, 2, 6],
    "normal_spanning_reads": 22,
    "normal_fwd_reads_at_site": 3,
    "normal_alt_count": 0,
    "normal_other_base_at_site": "C=1",
}

with open(EV, "w") as fh:
    json.dump(ev, fh, indent=2)
print("derived_extra appended")