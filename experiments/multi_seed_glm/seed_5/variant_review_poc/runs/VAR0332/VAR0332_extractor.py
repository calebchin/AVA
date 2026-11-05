import json, sys, math
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

VPOS = 72568376  # 1-based
REF, ALT = 'C', 'T'

def analyze(alnfile, name):
    af = open_tumor() if name == 'tumor' else open_normal()
    out = {'sample': name, 'alt_reads_detail': [], 'ctx': {}}
    # local window mismatch profile
    win = 40
    pos_mm = {}   # pos -> count of mismatch reads (alt/other not ref)
    pos_depth = {}
    alt_reads, ref_reads = [], []
    for r in af.fetch('chr17', VPOS-1-200, VPOS-1+200):
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        if r.reference_start > VPOS-1 or r.reference_end <= VPOS-1:
            continue
        seq = r.query_sequence
        if seq is None: continue
        # find query offset of our position
        qpos = r.get_reference_positions(full_length=False)
        # build dict refpos->qindex
        d = {}
        for qi, rp in enumerate(qpos):
            if rp is not None:
                d[rp] = qi
        qi = d.get(VPOS-1)
        if qi is None:
            continue
        base = seq[qi].upper()
        rec = {
            'base': base, 'strand': '-' if r.is_reverse else '+',
            'bq': int(r.query_qualities[qi]) if r.query_qualities is not None else None,
            'mapq': r.mapping_quality,
            'nm': r.get_tag('NM') if r.has_tag('NM') else None,
            'read_len': r.query_length,
            'dist_l': qi, 'dist_r': r.query_length - 1 - qi,
            'start': r.reference_start, 'end': r.reference_end,
            'cigar': r.cigarstring,
            'start_f': r.next_reference_start,
            'name': r.query_name,
        }
        if base == ALT:
            # collect all mismatch positions for this read within window
            mms = []
            for qi2, rp in enumerate(qpos):
                if rp is None: continue
                if abs(rp - (VPOS-1)) > win: continue
                if seq[qi2].upper() != REF:  # ref base at refpos unknown; approximate vs reference C context
                    pass
            out['alt_reads_detail'].append(rec)
        elif base == REF:
            ref_reads.append(rec)
        pos_depth[VPOS] = pos_depth.get(VPOS, 0) + 1
    out['n_alt'] = len(out['alt_reads_detail'])
    out['n_ref'] = len(ref_reads)
    af.close()
    return out

res = {}
for nm in ('tumor','normal'):
    res[nm] = analyze(None, nm)

# For alt reads in tumor: get their mate info to see if fragments are distinct (read-pair overlap -> same molecule counted twice)
t = res['tumor']
names = [r['name'] for r in t['alt_reads_detail']]
print(json.dumps({'alt_reads': t['alt_reads_detail'], 'n_ref': t['n_ref'], 'names': sorted(names)}, indent=1))
json.dump(res, open('/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0332/custom_detail.json','w'), indent=1)
