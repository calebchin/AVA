import json

base = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0300"
ev = json.load(open(f"{base}/evidence.json"))
extra = json.load(open(f"{base}/extra_features.json"))

# pull only the window stats (drop verbose per-position lists into a compact form)
custom = {}
for tag in ("tumor", "normal"):
    x = extra[tag]
    w = x["window_positions_otherA_gt0"] if "window_positions_otherA_gt0" in x else x[
        "window_positions_otherA_gt0"]
    custom[tag] = dict(
        depth=x["depth"], ref=x["ref"], alt=x["alt"], alt_strand=x["alt_strand"],
        ref_bq_median=x["ref_bq_median"], ref_bq_lt20=x["ref_bq_lt20"],
        ref_nm_median=x["ref_nm_median"],
        window_site=x["window_site"],
        window_max_otherA=x["window_max_otherA"],
        window_lowQ_max=x["window_max_lowQ"],
        window_mean_lowQ_frac=x["window_mean_lowQ_frac"],
        scattered_A_miscall_positions=[p for p in x["window_positions_otherA_gt0"]
                                       if p["n"] and p["otherA"] < p["n"] * 0.5],
        alt_read_deep_detail=x["alt_detail"],
    )

ev["custom_features_added_by_reviewer"] = dict(
    script="VAR0300_extractor.py (modified copy) + alt_read_audit.py",
    changes=("added: alt read query-index/read-length, BQ profile qpos+-5, MD-tag mismatch "
             "map, mate positions, indel proximity, 120bp windowed pileup of A-miscalls, "
             "low-BQ reads and del/skip; plus MD-based mismatch audit of the 3 alt reads vs "
             "15 ref control reads in each sample"),
    scattered_context=custom,
    md_audit_alt_reads=dict(
        read1="K00139:315:HKKFGBBXX:7:1227:6308:18510 cigar=53M MD=45C1T5 lowQ=9/53 "
              "-> variant site is its own MD pos; extra C mismatch at 70349165 (2bp away)",
        read2="K00139:315:HKKFGBBXX:3:2217:15169:20637 cigar=54M MD=30C1T7G0T12 lowQ=11/54 "
              "-> extra C@70349165, G@70349175 and T@70349176 adjacent (7-8bp away)",
        read3="K00139:315:HKKFGBBXX:1:2225:7841:35299 cigar=3S49M2S MD=30T8T9 lowQ=7/54 "
              "-> extra T@70349176 (9bp away)",
        control_tumor_mismatches="0-3 per read spread over whole read; none clustered",
    ),
)
json.dump(ev, open(f"{base}/evidence.json", "w"), indent=2)
print("merged; scattered A-miscall positions tumor:",
      len(custom["tumor"]["scattered_A_miscall_positions"]),
      "normal:", len(custom["normal"]["scattered_A_miscall_positions"]))