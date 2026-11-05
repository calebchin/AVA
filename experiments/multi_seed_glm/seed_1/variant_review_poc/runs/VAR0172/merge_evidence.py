import json

base = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0172"
ev = json.load(open(base + "/evidence.json"))
custom = json.load(open(base + "/custom_probe.json"))

# strip bulky md_window lists into concise summaries already present in custom_probe.json
for s in custom:
    for d in custom[s].get("alt_and_other_detail", []):
        d["md_window_mismatch_positions"] = [(m["d"], m["ref"] + ">" + m["read"], m["bq"]) for m in (d.pop("md_window") or [])] if d.get("md_window") else []
        mate = d.get("mate", {})
        if mate.get("md_window_count") is None and "md_window_count" in mate:
            mate.pop("md_window_count")

ev["custom_features"] = custom
ev["custom_features_note"] = (
    "Derived by run-local modified extractor copy (VAR0172_extractor.py, context_probe.py, strand_probe.py). "
    "Features: per-alt-read qname/strand/position/mate lookup (mates do not overlap the locus), mismatch "
    "clusters within +/-60bp parsed from MD tags, ref-read NM and BQ context, local reference reconstructed "
    "from read consensus (context[-20,+20] tumor: ATTTACAGGAAATAGTAGTAGAAAAAAAGTATAGCTTTTTA; G at rel 0, T at "
    "rel -2, G at rel -3, G at rel -6), systematic mismatch profile across +/-100bp, and strand/BQ breakdown "
    "of the A-miscall family at rel 0, -2, -3, -6."
)
ev["strand_profile"] = json.load(open(base + "/context_probe.json"))  # replaced below if needed

# add the concise strand summary computed by strand_probe (re-encode manually for traceability)
ev["strand_profile_A_miscalls"] = {
    "tumor": {
        "rel0":  {"cover": 85, "fwd": 40, "rev": 45, "mism": 3, "mism_fwd": 0, "mism_rev": 3, "bq": [11, 11, 32], "from_end": [9, 25, 29]},
        "rel-2": {"cover": 86, "fwd": 41, "rev": 45, "mism": 4, "mism_fwd": 0, "mism_rev": 4, "bq": [11, 11, 11, 22], "from_end": [11, 21, 27, 27]},
        "rel-3": {"cover": 87, "fwd": 42, "rev": 45, "mism": 3, "mism_fwd": 0, "mism_rev": 3, "bq": [11, 11, 22], "from_end": [12, 26, 28]},
        "rel-6": {"cover": 87, "fwd": 41, "rev": 46, "mism": 0, "mism_fwd": 0, "mism_rev": 0},
    },
    "normal": {
        "rel0":  {"cover": 57, "fwd": 31, "rev": 26, "mism": 1, "mism_fwd": 0, "mism_rev": 1, "bq": [32], "from_end": [23]},
        "rel-2": {"cover": 55, "fwd": 31, "rev": 24, "mism": 1, "mism_fwd": 0, "mism_rev": 1, "bq": [22], "from_end": [21]},
        "rel-3": {"cover": 55, "fwd": 31, "rev": 24, "mism": 0, "mism_fwd": 0, "mism_rev": 0},
        "rel-6": {"cover": 55, "fwd": 31, "rev": 24, "mism": 3, "mism_fwd": 1, "mism_rev": 2, "bq": [11, 11, 22], "from_end": [17, 21, 22]},
    },
}
ev.pop("strand_profile", None)

with open(base + "/evidence.json", "w") as f:
    json.dump(ev, f, indent=1)
print("evidence.json keys:", sorted(ev.keys()))
print("custom alt detail rows:", {s: len(custom[s]["alt_and_other_detail"]) for s in custom})