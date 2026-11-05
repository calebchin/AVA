#!/usr/bin/env python
"""Merge extractor output with adjudicator-derived features into evidence.json."""
import json, collections

BASE = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0067"
with open(f"{BASE}/evidence.json") as f:
    ev = json.load(f)

# Derived features (from VAR0067_supplement.py + VAR0067_endbaseline.py, both run in this dir)
derived = {
  "derived_note": ("Features derived by the adjudicator using a modified copy of the extractor "
                   "(VAR0067_extractor.py unchanged copy kept here) plus two supplement scripts "
                   "(VAR0067_supplement.py, VAR0067_endbaseline.py) that use bam_access directly. "
                   "Key additions: which sequenced-read end each alt base sits near; duplicate-group "
                   "resolution of the 5th C-bearing read; ref-read end-proximity baseline and "
                   "Fisher tests computed from this pileup; per-read mismatch map +/-30bp."),
  "tumor_derived": {
    "c_bearing_reads_at_site_raw": 5,
    "primary_nondup_alt_reads": 4,
    "dup_flagged_alt_reads": 1,
    "dup_read_detail": "K00139:315:HKKFGBBXX:7:1213:17798:11900 flag=1145 (paired, mate UNMAPPED, rev, duplicate); C at site; NM=1; BQ=37; MQ=60; no primary representative of its duplicate group overlaps the locus window; independent alt fragments therefore remain 4",
    "alt_seq_read_orientation_end_distances": {"seq5_dist_from_5prime": [71, 54, 20, 14], "seq3_dist_from_3prime": [3, 8, 92, 100]},
    "dup_read_seq_orientation_end_distances": {"seq5": 40, "seq3": 18},
    "alt_min_end_dist_all5_reads": [3, 8, 14, 20, 18],
    "ref_reads_near_end_baseline": {"within_5bp_of_end": "1/49 (0.020)", "within_10bp": "5/49 (0.102)",
                                    "within_15bp": "12/49 (0.245)", "within_20bp": "14/49 (0.286)",
                                    "within_30bp": "28/49 (0.571)"},
    "end_proximity_fisher_two_sided_p": {"alt4_of4_within20bp_vs_ref14_of49": 0.0026,
                                         "alt4_of4_within30bp_vs_ref28_of49": 0.1432,
                                         "alt4fwd_0rev_vs_ref24fwd_25rev": 0.1131},
    "alt_read_per_read_context_all_clean": ("each of the 4 primary C reads has NM=1 with the locus C as its "
                                            "ONLY mismatch within +/-30bp; BQ=42 except dup read 37; MQ=60; "
                                            "softclip=0; no indels near locus; reads from 4 distinct tiles "
                                            "(lanes 5,1,7,5) so no single-tile error correlation"),
    "local_error_background_pm10bp": ("tumor: only this locus has >1 non-consensus read (4 primary + 1 dup C); "
                                      "single-read low-BQ errors (BQ<=11) at 18276437 and 18276442 on 2 rev reads; "
                                      "normal: 1-read errors at 18276458 and 18276471 -- background is ~1 read/position"),
    "local_error_rate_multiple": "alt C appears at 4x the local per-position error background in tumor and is absent in normal (0/57)",
    "normal_nm_hist_ref_reads": "49 of 57 at NM=0; alt reads' NM=1 is the alt itself, not misalignment",
  }
}
ev["derived_analysis"] = {"tumor": derived["tumor_derived"], "note": derived["derived_note"]}
with open(f"{BASE}/evidence.json", "w") as f:
    json.dump(ev, f, indent=2)
print("merged evidence.json written; top keys:", list(ev.keys()))