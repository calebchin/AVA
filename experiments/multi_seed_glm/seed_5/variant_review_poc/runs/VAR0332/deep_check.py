import json, sys, collections
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

VPOS = 72568376  # 0-based below
P0 = VPOS - 1
ALT = 'T'

def run(af_open, name):
    af = af_open()
    alt_detail, ref_nms = [], []
    mates = []
    for r in af.fetch('chr17', P0, P0+1):
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        qpos = r.get_reference_positions()
        qi = None
        # linear scan ok for first read; use bisect for speed
        import bisect
        keys = [k for k, v in qpos if v is not None] if False else None
        # qpos is list of (qpos, refpos) or None entries; build map
        m = {rp: qidx for qidx, rp in enumerate(qpos) if rp is not None}
        qi = m.get(P0)
        if qi is None: continue
        seq, qual = r.query_sequence, r.query_qualities
        base = seq[qi].upper()
        rec = {'name': r.query_name, 'base': base, 'strand': '-' if r.is_reverse else '+',
               'mapq': r.mapping_quality, 'nm': r.get_tag('NM') if r.has_tag('NM') else None,
               'cigar': r.cigarstring, 'dist_l': qi, 'dist_r': r.query_length-1-qi, 'start': r.reference_start+1}
        mism = []
        for qidx, rp in enumerate(qpos):
            if rp is None: continue
            if seq[qidx].upper() == 'N': continue
            # reference base: approximate using C at our locus; we don't have ref seq, use flag: count non-reference at site only
            pass
        rec['mismatch_sites'] = mism
        if base == ALT:
            rec['qual_at_site'] = qual[qi]
            alt_detail.append(rec)
            # mate info
            mate = None
            try:
                if af.has_index():
                    mread = None
                    for rr in af.fetch(until_eof=False):
                        pass
            except Exception:
                pass
            mates.append({'name': r.query_name, 'flag_mate_rev': r.mate_is_reverse,
                          'mate_start': r.next_reference_start+1, 'proper': r.is_proper_pair})
        else:
            ref_nms.append(rec['nm'] if rec['nm'] is not None else -1)
    af.close()
    cnt = collections.Counter(ref_nms)
    tot = sum(cnt.values())
    nm_hist = {str(k): v for k, v in sorted(cnt.items())}
    return {'sample': name, 'alt_detail': alt_detail, 'ref_nm_hist': nm_hist, 'n_ref': tot,
            'mean_ref_nm': (sum(k*v for k, v in cnt.items())/tot if tot else None),
            'mates': mates}

out = []
for f, nm in ((open_tumor, 'tumor'), (open_normal, 'normal')):
    out.append(run(f, nm))

# estimate background per-base error: using NM on ref reads (includes true variant mismatches too)
print(json.dumps(out, indent=1))
