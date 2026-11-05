"""Merge derived context features into evidence.json for VAR0327.
Writes only inside this run's private workdir.
"""
import json
import os

_WD = os.path.dirname(os.path.abspath(__file__))

with open(os.path.join(_WD, "evidence.json")) as fh:
    ev = json.load(fh)

ev["derived_features"] = {
    "method": "custom pysam context view (context_view.py / final_check.py, run in private workdir; shared extractor untouched)",
    "window_plusminus_bp": 40,
    "tumor_offset0_pos77993444": {"A": 0, "C": 0, "G": 44, "T": 0, "depth": 44, "vaf": 1.0},
    "tumor_offset1_pos77993445": {"A": 0, "C": 0, "G": 44, "T": 0, "depth": 44, "vaf": 1.0},
    "normal_offset0_pos77993444": {"A": 0, "C": 66, "G": 0, "T": 0, "depth": 66, "vaf": 0.0},
    "normal_offset1_pos77993445": {"A": 0, "C": 66, "G": 0, "T": 0, "depth": 66, "vaf": 0.0},
    "tumor_per_read_cooccurrence_key0_key1": {"G,G": 44, "G,C": 0, "C,G": 0, "C,C": 0},
    "tumor_md_double_mismatch": "every tumor read spanning the site shows MD pattern like '...C0C...' (two adjacent reference C's, offsets 0 and +1, both read as G); NM min=median=max=2 across all 44 alt reads",
    "normal_md_single_mismatch": "normal reads spanning the site show only matches (NM=0) at both positions",
    "neighboring_loci_tumor_vs_normal": "all other positions within +/-40bp match the reference consensus identically in tumor and normal (only random single-read noise: 1/39 T@+17, 1/39 G@+20 tumor; 1/77 G@-13, 1/64 A@+26, 1/61 G@+33 normal)",
    "tumor_proper_pairs": "44/44 proper pairs; read lengths 120-151; 0 duplicate, 0 secondary, 0 supplementary",
}

with open(os.path.join(_WD, "evidence.json"), "w") as fh:
    json.dump(ev, fh, indent=1)

print("evidence.json updated with derived_features")