import sys, statistics
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

pos0 = 54913691 - 1
ref, alt = 'G', 'T'

def profile(handle, name):
    try:
        it = handle.fetch(str(54913691).zfill(1), 54913541, 54913841)
    except Exception:
        it = handle.fetch('chr2', 54913541, 54913841)
    rows = []
    for r in it:
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate: 
            if r.is_duplicate and r.reference_start <= pos0 < r.reference_end:
                rows.append(('dup', r.mapq, r.query_qualities, r.get_sequence(), r.cigarstring, r.query_alignment_start, r.query_alignment_end, r.query_name))
            continue
        if not (r.reference_start <= pos0 < r.reference_end):
            continue
        seq = r.get_sequence()
        off = pos0 - r.reference_start
        base = r.query_sequence[off]
        bq = r.query_qualities[off]
        row = dict(qname=r.query_name, strand='+' if not r.is_reverse else '-', base=base, bq=bq, mapq=r.mapq,
                   ref_start=r.reference_start, cigar=r.cigarstring)
        rows.append(row)
    return rows

th = open_tumor(); nh = open_normal()
tr = profile(th, 'tumor'); nr = profile(nh, 'normal')

# full read-sequence mismatch inspection for alt reads: count total mismatches vs local window of reference
import re
for h, rows, label in ((th, tr, 'TUMOR'), (nh, nr, 'NORMAL')):
    print('=====', label)
    for r in rows:
        if 'dup' == r if isinstance(r, tuple) else False:
            print('  DUP-READ mapq', r[1]); continue
        # count mismatches
    alts = [r for r in rows if r['base'].upper() == alt]
    refs = [r for r in rows if r['base'].upper() == ref]
    print('  primary rows:', len(rows), 'alt:', len(alts), 'ref:', len(refs))
    for r in alts:
        # pull full read, count mismatches to reference around site via a simple window alignment proxy: use get_forward_qualities and MD via get_aligned_pairs
        mism = 0
        for p in r_read_pairs(th, r['qname']) if False else []:
            pass
        print('   ALT read', r['qname'], r['strand'], 'bq=%d mapq=%d start=%d cigar=%s' % (r['bq'], r['mapq'], r['ref_start'], r['cigar']))
    # alt reads' overlap coords
    st = sorted(r['ref_start'] for r in alts)
    print('  alt starts:', st)
