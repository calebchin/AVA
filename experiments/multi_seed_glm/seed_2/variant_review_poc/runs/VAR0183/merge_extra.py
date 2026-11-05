import json
ev = json.load(open("evidence.json"))
ev["extra_views"] = json.load(open("my_extra_views.json"))
ev["extra_views"]["read_start_background"] = {
    "note": "Background check: overlapping primary tumor reads with variant in first 4 read bases (qpos<4).",
    "reads_with_qpos_lt4": [
        {"base": "C", "bq_site": 37, "bq_read_mean": 41.1, "qpos": 2, "qlen": 123},
        {"base": "C", "bq_site": 32, "bq_read_mean": 41.4, "qpos": 0, "qlen": 108},
        {"base": "T", "bq_site": 27, "bq_read_mean": 39.1, "qpos": 3, "qlen": 70},
        {"base": "T", "bq_site": 32, "bq_read_mean": 36.7, "qpos": 1, "qlen": 53},
    ],
    "interpretation": "2/4 edge-start reads support alt with BQ 32-37 (below read mean); reads crossing the variant at their start show generally reduced site BQ in this dataset.",
}
ev["custom_methods_note"] = ("Derived with my modified copy VAR0183_extractor.py (context pileup, per-alt-read "
                             "CIGAR/BQ/mate detail, fragment-start density, +/-60 bp mismatch scan, zero-BQ normal "
                             "recheck) plus background_check.py (ref-read read-position/BQ background). Shared "
                             "extractor ran unmodified first; no shared files were edited.")
json.dump(ev, open("evidence.json", "w"), indent=2)
print("merged; top-level keys:", sorted(ev.keys()))
