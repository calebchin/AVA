#!/usr/bin/env python
"""Merge extractor output + my derived views into evidence.json for VAR0118."""
import json, os

d = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(d, "evidence.json")) as fh:
    ev = json.load(fh)
with open(os.path.join(d, "extra_features.json")) as fh:
    extra = json.load(fh)
with open(os.path.join(d, "context_features.json")) as fh:
    ctx = json.load(fh)

derived = {
    "derivation": ("features computed from custom scripts written and run inside the VAR0118 "
                   "working dir (extra_view.py, context_view.py, focused_view.py), based on copied "
                   "extractor + bam_access helper only"),
    "_key_mapping": ("mismatch offsets are relative to the 1-based candidate position chr7:77064413 "
                     "using 0-based reference positions, so offset -1 == the candidate site itself "
                     "and offset -8 == 1-based chr7:77064406"),
    "extra_view": extra,
    "context_view": {s: {k: v for k, v in ctx["site_consensus"][s].items() if k != "g_mismatch_spectrum_detail"}
                     for s in ctx["site_consensus"]},
    "focused_haplotype_view": json.load(open(os.path.join(d, "focused_stdout.txt"))),
}
ev["derived_features"] = derived
with open(os.path.join(d, "evidence.json"), "w") as fh:
    json.dump(ev, fh, indent=2)
print("merged; top-level keys:", sorted(ev.keys()))