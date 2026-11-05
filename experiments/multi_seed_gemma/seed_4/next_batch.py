import csv
import os
csv_path = '/Users/calebchin/Projects/AVA/current_experiment/multi_seed/seed_4/review_run/sample340_blinded.csv'
runs_dir = '/Users/calebchin/Projects/AVA/current_experiment/multi_seed/seed_4/variant_review_poc/runs'
with open(csv_path, 'r') as f:
    reader = csv.DictReader(f)
    for row in reader:
        if not os.path.exists(os.path.join(runs_dir, row['variant_id'], 'adjudication.json')):
            print(f"{row['variant_id']},{row['chrom']},{row['pos']},{row['ref']},{row['alt']}")
