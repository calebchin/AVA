import csv
import os

csv_path = '/Users/calebchin/Projects/AVA/current_experiment/multi_seed/seed_1/review_run/sample340_blinded.csv'
runs_dir = '/Users/calebchin/Projects/AVA/current_experiment/multi_seed/seed_1/variant_review_poc/runs'

with open(csv_path, 'r') as f:
    reader = csv.DictReader(f)
    variants = list(reader)

missing = []
for v in variants:
    vid = v['variant_id']
    adj_path = os.path.join(runs_dir, vid, 'adjudication.json')
    if not os.path.exists(adj_path):
        missing.append(v)

print(f"Total variants: {len(variants)}")
print(f"Missing adjudications: {len(missing)}")
if missing:
    print("\nMissing Variants:")
    for m in missing:
        print(f"{m['variant_id']},{m['chrom']},{m['pos']},{m['ref']},{m['alt']}")
