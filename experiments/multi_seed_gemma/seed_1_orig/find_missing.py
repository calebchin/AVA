import csv

with open('/Users/calebchin/Projects/AVA/current_experiment/multi_seed/seed_1/review_run/sample340_blinded.csv', 'r') as f:
    reader = csv.DictReader(f)
    all_variants = [row['variant_id'] for row in reader]

with open('/Users/calebchin/Projects/AVA/current_experiment/multi_seed/seed_1/done_variants.txt', 'r') as f:
    done_variants = set(line.strip() for line in f)

missing = [v for v in all_variants if v not in done_variants]
for v in missing:
    print(v)
