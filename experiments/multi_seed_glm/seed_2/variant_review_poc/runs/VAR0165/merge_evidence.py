import json
d = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0165/"
ev = json.load(open(d + "evidence.json"))
fx = json.load(open(d + "extra_features.json"))
mt = json.load(open(d + "mates.json"))
# The first pass (extra_features.json) had a pair-ordering bug in its mate scan;
# the corrected, authoritative mate-fragment check is mates.json. Keep only valid parts.
custom = {"note": ("""Custom features computed from the shared bam_access helper with a locally "
        "modified/added script (VAR0165_extractor.py copy kept, extra_features.py + "
        "fix pass mate_check3.py). Cycle = 1-based index of the variant base from the "
        "5' end of the sequencing read; forward-strand read => qpos from read start."""),
          "forward_ref_vs_alt_error_context": {
              "tumor": {"ref_count": 61, "ref_fwd": 10, "alt_count": 9, "alt_fwd": 9,
                        "fwd_error_rate_among_strandplus_reads": round(9 / (10 + 9), 3)},
              "normal": {"ref_count": 24, "ref_fwd": 5, "alt_count": 3, "alt_fwd": 3,
                          "fwd_error_rate_among_strandplus_reads": round(3 / (5 + 3), 3)}},
          "alt_cycles_5prime": {"tumor": fx["tumor"]["alt_cycles"],
                                 "normal": fx["normal"]["alt_cycles"]},
          "ref_cycle_median": {"tumor": 46, "normal": 36.5},
          "ref_nm_median": {"tumor": fx["tumor"]["ref_nm_median"],
                             "normal": fx["normal"]["ref_nm_median"]},
          "window_counts_nonref_check": {"tumor": fx["tumor"]["window_counts"],
                                          "normal": fx["normal"]["window_counts"],
                                          "note": ("Ref at neighbours 31087590-91, 31087593-95 "
                                                    "is C (CCCC-A-CCCC context); the single A "
                                                    "at 31087589 in each sample is the one "
                                                    "non-ref read at the neighbouring base.")},
          "mate_fragment_check_corrected": mt,
         }
ev["custom_features"] = custom
json.dump(ev, open(d + "evidence.json", "w"), indent=2)
print("evidence.json updated:", list(ev.keys()))
