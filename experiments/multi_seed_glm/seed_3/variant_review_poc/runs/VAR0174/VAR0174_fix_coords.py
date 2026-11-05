#!/usr/bin/env python
"""Correct pass-2 0-based mismatch coords to 1-based and refresh derived_features."""
import json

base = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0174"
p2 = json.load(open(f"{base}/VAR0174_pass2.json"))
ev = json.load(open(f"{base}/evidence.json"))

tc = {int(k): tuple(v) for k, v in p2["tumor_consensus"].items()}  # keys stored 1-based (str(rp+1))
alt_detail = []
for r in p2["tumor"]["alt_reads"]:
    extra = []
    for m in r["mism"]:
        rp0 = m["rp"]              # 0-based
        pos1 = rp0 + 1
        if pos1 == 95423640:
            continue               # the candidate call itself
        extra.append(dict(pos1=pos1, read_base=m["read"], consensus=tc.get(pos1, ("-", 0))[0],
                          consensus_depth=tc.get(pos1, (0, 0))[1], bq=m["bq"]))
    alt_detail.append(dict(qname=r["qname"], strand=r["strand"], bq_at_site=r["bq"],
                           n_extra_mismatches=len(extra), extra_mismatches=extra))

lo, hi = 95423620, 95423660
ctx = "".join(tc.get(rp, ("-", 0))[0] for rp in range(lo, hi + 1))
ev["derived_features"]["reference_context_95423620_95423660_1based"] = ctx + "  (95423640 = idx of 'C' at 95423640)"
ev["derived_features"]["consensus_95423640"] = [tc[l]['0'.__str__()] if False else tc.get(95423640, (None, 0))[0],
                                                tc.get(95423640, (0, 0))[1]]
ev["derived_features"]["tumor_alt_read_extra_mismatches"] = alt_detail
old = ev["derived_features"].pop("consensus_variant_pos", None)
ev["derived_features"]["consensus_at_variant_pos"] = {"base": tc.get(95423640, (None, 0))[0],
                                                      "depth_bq_ge20": tc.get(95423640, (0, 0))[1]}
# drop the now-redundant raw pm25 string
ev["derived_features"].pop("reference_context_fwd_pm25", None)
json.dump(ev, open(f"{base}/evidence.json", "w"), indent=2)
print("context 95423620-95423660:", ctx)
print("variant consensus:", ev["derived_features"]["consensus_at_variant_pos"])
for r in alt_detail:
    print(r["qname"], r["strand"], "bq_site", r["bq_at_site"], "extra:", r["extra_mismatches"])