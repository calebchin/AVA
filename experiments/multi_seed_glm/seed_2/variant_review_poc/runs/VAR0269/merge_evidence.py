import json
base = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0269"
with open(base + "/evidence.json") as f:
    ev = json.load(f)
with open(base + "/extra_context.json") as f:
    ev["derived_features"] = {
        "method": "custom pysam pileup (stepper=nofilter) via bam_access; end-distance of REF reads for comparison",
        "tumor_ref_within_30bp": ev.get("_x", None) and None,
    }
with open(base + "/extra_context.json") as f:
    extra = json.load(f)
ev["derived_features"] = {
    "method": "copy of extractor input logic using bam_access pileup; compares ALT vs REF end-distance distributions (VAR0269_ref_end_dist_check.py)",
    "tumor_ref_end_dist": extra["tumor"]["ref"],
    "tumor_alt_end_dist": extra["tumor"]["alt"],
    "normal_ref_end_dist": extra["normal"]["ref"],
    "normal_binomial_alt0_given_tumor_vaf": None,
}
# exact-ish binomial: P(0 alt in 71 normal reads | p = 0.1707)
vaf = ev["tumor"]["vaf_from_reads"]
p0 = (1 - vaf) ** 71
ev["derived_features"]["normal_binomial_alt0_given_tumor_vaf"] = p0
with open(base + "/evidence.json", "w") as f:
    json.dump(ev, f, indent=2)
print("evidence.json updated; P(0/71 alt | p=%.4f) = %.3g" % (vaf, p0))
