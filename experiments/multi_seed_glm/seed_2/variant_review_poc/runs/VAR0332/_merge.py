import json
ev = json.load(open('/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0332/evidence.json'))
ev['derived_features'] = {
  'source': 'VAR0332_custom.py / VAR0332_context.py (my probe copies, not the shared script)',
  'tumor_ref_nm': {'mean': 0.19, 'median': 0, 'n': 127},
  'tumor_alt_read_end_dist_to_3p': [2, 4, 8, 18],
  'tumor_alt_qpos_vs_qlen': [[105, 108], [77, 82], [68, 77], [35, 54]],
  'tumor_alt_all_fwd_strand': True,
  'tumor_alt_read_mapq': [60, 60, 60, 18],
  'tumor_alt_read_names_distinct': 4,
  'tumor_alt_reads_with_extra_CtoT_5bp_downstream': 2,
  'normal_alt_reads_with_extra_CtoT_5bp_downstream': 1,
  'window81bp_fwd_CtoT_errors_q30_end_near': {'tumor': '4 events among 5064 fwd q>=30 calls (incl. this site)', 'normal': 2},
  'window81bp_fwd_CtoT_errors_q30_not_end_near': {'tumor': 1, 'normal': 0}
}
json.dump(ev, open('/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0332/evidence.json', 'w'), indent=2)
print('merged ok')
