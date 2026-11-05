import json
base = json.load(open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0132/evidence.json"))
extra = json.load(open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0132/extra_features.json"))
base["supplementary_custom_features"] = extra
json.dump(base, open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0132/evidence.json", "w"), indent=1)
print("merged")
