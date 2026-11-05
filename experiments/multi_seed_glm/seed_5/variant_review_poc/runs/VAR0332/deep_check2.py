import json, sys, collections
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

P0 = 72568376 - 1
ALT = 'T'

def run(af_open, name):
    af = af_open()
    alt_detail, ref_nms = [], []
    for r in af.fetch('chr17', P0, P0+1):
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        if r.reference_start > P0 or r.reference_end <= P0:
            continue
        qpos = r.get_reference_positions()
        m = {rp: qi for qi, rp in enumerate(qpos) if rp is not None}
        qi = m.get(P0)
        if qi is None: continue
        seq, qual = r.query_sequence, r.query_qualities
        base = seq[qi].upper()
        nm = r.get_tag('NM') if r.has_tag('NM') else -1
        rec = {'name': r.query_name, 'strand': '-' if r.is_reverse else '+',
               'mapq': r.mapping_quality, 'nm': nm, 'cigar': r.cigarstring,
               'dist_l': qi, 'dist_r': len(seq)-1-qi, 'start': r.reference_start+1,
               'mate_start': r.next_reference_start+1}
        if base == ALT:
            rec['bq'] = int(qual[qi])
            alt_detail.append(rec)
        else:
            ref_nms.append(nm)
    af.close()
    cnt = collections.Counter(ref_nms); tot = sum(cnt.values())
    return {'sample': name, 'alt_detail': alt_detail, 'n_ref': tot,
            'ref_nm_hist': {str(k): v for k, v in sorted(cnt.items())},
            'mean_ref_nm': round(sum(k*v for k, v in cnt.items())/tot, 3) if tot else None}

out = [run(open_tumor, 'tumor'), run(open_normal, 'normal')]
print(json.dumps(out, indent=1))
