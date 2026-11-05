import json

p = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0291/adjudication.json"
a = json.load(open(p))
a["verdict_object"]["justification"] = (
    "Tumor 5/49 (VAF 0.102); normal 0/63. Every artifact signature converges: "
    "all five supporting reads reverse strand; variant base median BQ 11 (3/5 at BQ 11) while neighboring bases "
    "in the same reads average BQ ~30; all five calls sit 13-36 bp from the 3' read end; and the same reads add "
    "stray A misincorporations at the flanks of the A-run flanking this G (1 at -3, 2 at -2), absent from all 44 "
    "ref reads. Clean mapping (MQ 60, 4 distinct starts, 0 dup) shows the reads place correctly, but the base calls "
    "look like 3'-tail context errors in an A-homopolymer: one strand, one read end, low per-base quality, "
    "adjacent A errors on the same reads. p_real 0.15, medium confidence.")
json.dump(a, open(p, "w"), indent=2)
v = a["verdict_object"]
print("words:", len(v["justification"].split()))
assert len(v["decisive_features"]) <= 5 and len(v["justification"].split()) <= 120
assert set(a) == {"reasoning_trace", "verdict_object"}
assert v["verdict"] in ("real", "artifact") and 0 <= v["p_real"] <= 1
assert v["confidence"] in ("low", "medium", "high")
json.load(open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/"
                "variant_review_poc/runs/VAR0291/evidence.json"))
print("both deliverables valid")