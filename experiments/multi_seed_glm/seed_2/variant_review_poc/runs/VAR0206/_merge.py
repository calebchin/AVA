import json
base = json.load(open('/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0206/evidence.json'))
extra = json.load(open('/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0206/extra_features.json'))
for samp in ('tumor','normal'):
    e = extra[samp]
    alt = e['alt']
    base[samp+'_derived'] = {
        'alt_reads_detailed': alt,
        'mate_info': e['mate'],
        'alt_first_in_pair_count': sum(1 for r in alt if r['is_read1']),
        'alt_fwd_count': sum(1 for r in alt if not r['is_rev']),
        'local_ref_context_consensus': e['ctx'][0][0] if e['ctx'] else None,
        'context_counts': dict(e['ctx']),
        'alt_at_terminal_base_end_dist_le1': sum(1 for r in alt if r['end_dist'] <= 1),
    }
json.dump(base, open('/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0206/evidence.json','w'), indent=1)
print('merged; keys:', list(base.keys()))
