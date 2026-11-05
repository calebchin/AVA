import json
d = '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0064/'
ev = json.load(open(d + 'evidence.json'))
extra = json.load(open(d + 'extra_views.json'))
ev['derived_extra_views'] = {
    'method': 'custom script VAR0064_extra.py using bam_access includes duplicate reads (extractor excludes them); get_aligned_pairs (query,ref) used to pull the variant base per read',
    'tumor': {'alt_reads_incl_dup': extra['tumor']['alt_reads'],
              'ref_reads_with_nm_over0': extra['tumor']['ref_reads_lowmq_nm'],
              'ref_mapq_median_incl_dup': extra['tumor']['ref_mapq_median']},
    'normal': {'alt_reads_incl_dup': extra['normal']['alt_reads'],
               'ref_reads_with_nm_over0': extra['normal']['ref_reads_lowmq_nm'],
               'ref_mapq_median_incl_dup': extra['normal']['ref_mapq_median']},
}
json.dump(ev, open(d + 'evidence.json', 'w'), indent=2)
print('merged', len(ev.keys()))
