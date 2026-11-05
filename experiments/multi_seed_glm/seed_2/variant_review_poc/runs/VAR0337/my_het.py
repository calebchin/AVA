import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

POS = 66126573
start0 = POS - 1
LO = start0 - 1000
HI = start0 + 1000
chrom = 'chr10'

def pileup(bam, lo, hi):
    agg = {}
    for read in bam.fetch(chrom, lo, hi):
        if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
            continue
        for qpos, rpos in read.get_aligned_pairs(matches_only=True):
            if rpos is None or not (lo <= rpos < HI):
                continue
            b = read.query_sequence[qpos].upper()
            q = read.query_qualities[qpos]
            a = agg.setdefault(rpos, {})
            a[b] = a.get(b, 0) + 1
            a['n'] = a.get('n', 0) + 1
            if q >= 20:
                a['hiq'] = a.get('hiq', 0) + 1
    return agg

tn = pileup(open_tumor(), LO, HI)
nn = pileup(open_normal(), LO, HI)

het_sites = []
for rpos in sorted(nn):
    a = nn[rpos]
    if a['hiq'] < 30: continue
    top2 = sorted(((b, c) for b, c in a.items() if b in 'ACGT' and c > 2*a['hiq']*0.1), key=lambda x: -x[1])
    if len(top2) >= 2:
        c1, c2 = top2[0][1], top2[1][1]
        fr = min(c1, c2) / (c1 + c2)
        if 0.25 <= fr <= 0.75:
            het_sites.append((rpos, top2))

print(f'het sites in normal within +-1000: {len(het_sites)}')
n_het_tum_also = 0
for rpos, top2 in het_sites:
    t = tn.get(rpos, {})
    tt = sorted(((b, c) for b, c in t.items() if b in 'ACGT' and c > 2*t.get('hiq',1)*0.1), key=lambda x: -x[1])
    tfrac = tt[1][1]/(tt[0][1]+tt[1][1]) if len(tt) >= 2 and tt[0][1]+tt[1][1] > 0 else 0.0
    print(f'  chr10:{rpos+1} normal={top2[:2]} tumor={tt[:2]} tumor_minor_frac={tfrac:.2f}')
    if 0.2 <= tfrac <= 0.8:
        n_het_tum_also += 1
print(f'normal het sites also het in tumor: {n_het_tum_also}/{len(het_sites)}')

# depth profile coarse
for w in range(LO, HI, 200):
    tn_d = sum(tn.get(p, {}).get('hiq', 0) for p in range(w, min(w+200, HI)))
    nn_d = sum(nn.get(p, {}).get('hiq', 0) for p in range(w, min(w+200, HI)))
    print(f'  hp20 depth win chr10:{w+1}-{w+200}: tumor={tn_d} normal={nn_d}')
