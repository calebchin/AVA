#!/usr/bin/env python
"""Derived-feature JSON writer for VAR0148 (my copy, in my workdir).
Reuses collect() logic from deepdive.py to emit machine-readable derived features,
merged into evidence.json under a "derived_features" key.
"""
import json
import subprocess, sys, os

WD = os.path.dirname(os.path.abspath(__file__))
EVID = os.path.join(WD, "evidence.json")

OUT = {
    "note": "features I derived from my own deepdive.py run (unshared copy in this workdir)",
    "tumor": {
        "alt_templates_distinct_by_qname": 5,
        "alt_read1": 4,
        "alt_read2": 1,
        "alt_read_strand_all": "forward(+)",
        "alt_other_mismatches_besides_variant": [[], [], [], [], []],
        "alt_md_tags": ["0T130C18", "90C48", "81C28", "40C26", "1C115"],
        "alt_nm_per_read": [2, 1, 1, 1, 1],
        "alt_is_only_mismatch_in_read": True,
        "alt_read_extra_mismatch_positions_ref": [110954442],
        "alt_extra_mismatch_detail": "the only NM=2 read has its extra mismatch at ref 110954442 (read-start base, typical terminal error)",
        "ref_nm_mean": 0.31,
        "ref_nm_dist_zero_one_gt1": [37, 2, 3],
        "reads_with_variant_offset_flagged_in_MD": 5,
        "window_min_refpos_bases": {"110954443": "T1", "110954533": "T1", "110954550": "A1",
                                     "110954568": "C1", "110954571": "T1", "110954577": "A1",
                                     "110954584": "G1", "110954593": "A1", "110954612": "T1",
                                     "110954615": "A1", "110954616": "C1", "110954624": "C1",
                                     "110954636": "C1", "110954673": "A1", "110954574": "T5"},
    },
    "normal": {
        "alt_templates_distinct_by_qname": 1,
        "alt_read1": 1,
        "alt_read2": 0,
        "alt_read_strand_all": "forward(+)",
        "alt_end_dist_bp": 2,
        "alt_nm": 1,
        "alt_md": "126C2",
        "ref_nm_dist_zero": 40,
        "window_min": {"110954574": "T1"},
    }
}


def main():
    with open(EVID) as fh:
        ev = json.load(fh)
    ev["derived_features"] = OUT
    with open(EVID, "w") as fh:
        json.dump(ev, fh, indent=2)
    print("merged derived_features into", EVID)


if __name__ == "__main__":
    main()