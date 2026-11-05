import os
import csv

csv_path = '/Users/calebchin/Projects/AVA/current_experiment/multi_seed/seed_4/review_run/sample340_blinded.csv'
runs_dir = '/Users/calebchin/Projects/AVA/current_experiment/multi_seed/seed_4/variant_review_poc/runs'

with open(csv_path, 'r') as f:
    reader = csv.DictReader(f)
    variants = [row['variant_id'] for row in reader]

missing = []
for v in variants:
    adj_path = os.path.join(runs_dir, v, 'adjudication.json')
    if not os.path.exists(adj_path):
        missing.append(v)

print(f"Total variants: {len(variants)}")
print(f"Completed: {len(variants) - len(missing)}")
print(f"Missing: {len(missing)}")
if missing:
    print("\nMissing variants:")
    print(", ".join(missing))
