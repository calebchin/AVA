import sys, json
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = 'chr1', 201176477, 'T', 'G'
out = {"alt_reads": [], "context_check": {}, "ref_read_nm": {}, "fragment_check": {}}

for label, opener in (('tumor', open_tumor), ('normal', open_normal)):
    f = opener()
    alt_names, fragments, ref_nms, alt_details = [], [], [], []
    for r in f.fetch(CHROM, POS - 1, POS):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped:
            continue
        if r.mapping_quality <= 0:
            continue
        col, refpos = None, None
        for qpos, rp in r.get_aligned_pairs(True):
            if rp == POS - 1:
                col, refpos = qpos, rp
                break
        if col is None:
            continue
        base = r.query_sequence[col]
        rec = {
            'qname': r.query_name,
            'flag_r1': r.is_read1,
            'base': base,
            'bq': int(r.query_qualities[col]),
            'mq': int(r.mapping_quality),
            'start': r.reference_start,
            'mate_start': (r.next_reference_start if r.is_paired else None),
            'nm': int(r.get_tag('NM')) if r.has_tag('NM') else None,
            'col_in_read': col,
            'read_len': len(r.query_sequence),
            'ctx': r.query_sequence[max(0, col-3):col+4],
        }
        if base == ALT:
            alt_names.append(rec['qname'])
            fragments.append((rec['start'], rec['flag_r1'], rec['mate_start']))
            alt_details.append(rec)
        elif base == REF:
            ref_nms.append(rec['nm'])
    f.close()
    out[label + '_alt'] = alt_details
    out[label + '_fragments'] = fragments
    out[label + '_qnames'] = alt_names
    if label == 'tumor':
        import statistics
        out['ref_read_nm'] = {'n': len([x for x in ref_nms if x is not None]),
                              'median': statistics.median([x for x in ref_nms if x is not None]) if ref_nms else None,
                              'max': max([x for x in ref_nms if x is not None]) if ref_nms else None}

# fragment check: same qname (=mates of same molecule)?
tnames = out['tumor_qnames']
out['fragment_check'] = {
    'alt_qnames': tnames,
    'distinct_qnames': len(set(tnames)),
    'mate_pairs_same_qname': len(tnames) != len(set(tnames)),
}
# ref-context around site derived from first ref read sequence? Not possible directly;
# but ref read seqs at col show base==T, confirming reference base.
with open('/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0149/extra_features.json', 'w') as fh:
    json.dump(out, fh, indent=2)
print(json.dumps(out, indent=2))
