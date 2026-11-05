import json
base="/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0050/"
ev=json.load(open(base+"evidence.json"))
cc=json.load(open(base+"custom_check.json"))
wc=json.load(open(base+"window_consensus.json"))
ev["derived"]={
 "tool":"VAR0050_extractor.py (copy of shared extractor with pysam direct access; changes: nofilter stepper for context counts, added per-read window detail, NM background for ref reads, 13bp window consensus)",
 "ref_nm_background_tumor":{"median":cc["tumor"]["ref_nm_median"],"mean":cc["tumor"]["ref_nm_mean"],"max":cc["tumor"]["ref_nm_max"]},
 "ref_nm_background_normal":{"median":cc["normal"]["ref_nm_median"],"mean":cc["normal"]["ref_nm_mean"],"max":cc["normal"]["ref_nm_max"]},
 "alt_read_mismatch_detail":[{"qname":r["qname"],"nm":r["nm"],"bq":r["bq"],"strand":r["strand"]} for r in cc["tumor"]["alt_reads"]],
 "alt_window_calls":cc["tumor"]["alt_window_detail"],
 "window_consensus_tumor":{str(k):v for k,v in wc["tumor"].items()},
 "window_consensus_normal":{str(k):v for k,v in wc["normal"].items()},
 "nonconsensus_neighbors_of_alt_reads":"both alt reads also deviate at 7587587 (T vs consensus C) => adjacent TT dinucleotide substitution, matching NM=2 on both reads",
 "window_consensus_other_deviation":"none elsewhere in +/-6bp beyond 1 sporadic C at 7587588 (normal) and 1 G at 7587592 (tumor)"
}
json.dump(ev,open(base+"evidence.json","w"),indent=2)
print("merged")
