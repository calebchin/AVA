import sys, json, collections
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

LO = 72568376-51
HI = 72568376+50

def run(openf, name):
    af = openf()
    per = collections.defaultdict(collections.Counter)
    minor_reads = collections.defaultdict(list)
    for r in af.fetch('chr17', LO, HI):
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary: continue
        if r.mapping_quality < 10:   # exclude junk like the mapq0 read
            pass_but = False
        qpos = [rp for rp in r.get_reference_positions() if rp is not None]
        seq = r.query_sequence
        idxs = [ (qi,rp) for qi,rp in enumerate(r.get_reference_positions()) if rp is not None]
        for qi, rp in idxs:
            if not (LO <= rp < HI): continue
            b = seq[qi].upper()
            q = int(r.query_qualities[qi])
            per[rp][b] += 1
            per[rp]['N'] += 1
    af.close()
    err_near_end = 0; err_mid = 0; err_total = 0; details = []
    for rp in range(LO, HI):
        c = per[rp]
        if c['N'] < 20: continue
        top, ntop = c.most_common(1)[0]
        for b, n in c.items():
            if b == top or b == 'N': continue
            fr = n / c['N']
            if n < 2: continue
            err_total += n
            details.append((rp, top, b, n, round(fr,4)))
    return {'sample': name, 'minority_instances': details}

out = [run(open_tumor,'tumor'), run(open_normal,'normal')]
# also characterize end-distance of minority-supporting reads at the variant locus in tumor
af = open_tumor()
P0 = 72568376-1
enddist = []
for r in af.fetch('chr17', P0, P0+1):
    if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary: continue
    idxs = [(qi,rp) for qi,rp in enumerate(r.get_reference_positions()) if rp is not None]
    m = dict((rp,qi) for qi,rp in idxs)
    qi = m.get(P0)
    if qi is None: continue
    b = r.query_sequence[qi].upper()
    if b != 'C':
        enddist.append({'base': b, 'strand':'-' if r.is_reverse else '+', 'mapq': r.mapping_quality,
                        'dist_l': qi, 'dist_r': len(r.query_sequence)-1-qi, 'bq': int(r.query_qualities[qi])})
af.close()
out.append({'locus_nonC_reads_with_mapq_ge10': [d for d in enddist if d['mapq']>=10]})
print(json.dumps(out, indent=1))
