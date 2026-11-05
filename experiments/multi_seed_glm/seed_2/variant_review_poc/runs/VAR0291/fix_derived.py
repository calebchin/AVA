import json
p = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0291/evidence.json"
ev = json.load(open(p))
cv = json.load(open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0291/custom_view.json"))
nb = cv["neighbor"]["tumor"]
off = [(int(k), v) for k, v in nb.items() if int(k) != 0]
ev["derived"]["neighbor_max_other_offlocus"] = max(v["other"] for k, v in off)
ev["derived"]["neighbor_total_other_offlocus"] = sum(v["other"] for k, v in off)
json.dump(ev, open(p, "w"), indent=2)
print(ev["derived"]["neighbor_max_other_offlocus"], ev["derived"]["neighbor_total_other_offlocus"],
      ev["derived"]["locus_other_offlocus_isolated"])
