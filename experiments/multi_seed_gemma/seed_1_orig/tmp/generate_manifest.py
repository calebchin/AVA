import os
import json
import csv

blinded_csv = '/Users/calebchin/Projects/AVA/current_experiment/multi_seed/seed_1/review_run/sample340_blinded.csv'
runs_dir = '/Users/calebchin/Projects/AVA/current_experiment/multi_seed/seed_1/variant_review_poc/runs'
output_manifest = '/Users/calebchin/Projects/AVA/current_experiment/multi_seed/seed_1/review_run/run340_manifest.csv'

variants = []
with open(blinded_csv, 'r') as f:
    reader = csv.DictReader(f)
    variants = list(reader)

manifest_data = []
missing_adjudication = []
missing_evidence = []

for v in variants:
    vid = v['variant_id']
    vdir = os.path.join(runs_dir, vid)
    adj_path = os.path.join(vdir, 'adjudication.json')
    ev_path = os.path.join(vdir, 'evidence.json')
    
    adj_ok = False
    ev_ok = False
    verdict = 'N/A'
    p_real = 'N/A'
    confidence = 'N/A'
    
    if os.path.exists(ev_path):
        ev_ok = True
    else:
        missing_evidence.append(vid)
        
    if os.path.exists(adj_path):
        try:
            with open(adj_path, 'r') as f:
                data = json.load(f)
                if 'verdict_object' in data:
                    vo = data['verdict_object']
                    verdict = vo.get('verdict', 'N/A')
                    p_real = vo.get('p_real', 'N/A')
                    confidence = vo.get('confidence', 'N/A')
                    adj_ok = True
        except Exception:
            adj_ok = False
    else:
        missing_adjudication.append(vid)
        
    manifest_data.append({
        'variant_id': vid,
        'verdict': verdict,
        'p_real': p_real,
        'confidence': confidence,
        'evidence_ok': ev_ok,
        'adjudication_ok': adj_ok
    })

with open(output_manifest, 'w', newline='') as f:
    writer = csv.DictWriter(f, fieldnames=['variant_id', 'verdict', 'p_real', 'confidence', 'evidence_ok', 'adjudication_ok'])
    writer.writeheader()
    writer.writerows(manifest_data)

print(f"Manifest written to {output_manifest}")
print(f"Total variants: {len(variants)}")
print(f"Missing evidence: {len(missing_evidence)}")
if missing_evidence:
    print(f"Variants missing evidence: {', '.join(missing_evidence)}")
print(f"Missing adjudication: {len(missing_adjudication)}")
if missing_adjudication:
    print(f"Variants missing adjudication: {', '.join(missing_adjudication)}")

# Tally verdicts
verdicts = [row['verdict'] for row in manifest_data if row['verdict'] != 'N/A']
real_count = verdicts.count('real')
artifact_count = verdicts.count('artifact')
print(f"Tally: Real={real_count}, Artifact={artifact_count}")
