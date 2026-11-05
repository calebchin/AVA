import sys, time
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts')

POS = 66126573
start0 = POS - 1
W = 1500
LO, HI = start0 - W, start0 + W
chrom = 'chr10'

def fetch_pileup(openfn, LO, HI, minbq=20, retries=3):
    for attempt in range(retries):
        try:
            bam = openfn()
            agg = {}
            for col in bam.pileup(chrom, LO, HI, truncate=True, stepper='samtools',
                                  min_base_quality=0, min_mapping_quality=0, flag_filter=0):
                r = col.reference_pos
                if not (LO <= r < HI):
                    continue
                for pr in col.pileups:
                    rd = pr.alignment
                    if rd.is_secondary or rd.is_supplementary or rd.is_duplicate or rd.is_unmapped:
                        continue
                    if pr.is_del or pr.is_refskip:
                        continue
                    b = rd.query_sequence[pr.query_position].upper()
                    q = rd.query_qualities[pr.query_position]
                    if q < minbq:
                        continue
                    a = agg.setdefault(r, {})
                    a[b] = a.get(b, 0) + 1
            return agg
        except Exception as e:
            print(f'  attempt {attempt+1} failed: {type(e).__name__}: {e}', file=sys.stderr)
            time.sleep(3)
    raise SystemExit('fetch failed')

nn = fetch_pileup(lambda: sys.modules[__name__].__dict__.get('_') or __import__('bam_access', fromlist=['x']).open_normal(), LO, HI)
tn = fetch_pileup(lambda: __import__('bam_access', fromlist=['x']).open_tumor(), LO, HI)

het_sites = []
for rpos in sorted(nn):
    a = nn[rpos]
    n = sum(a.values())
    if n < 40: continue
    top2 = sorted(a.items(), key=lambda x: -x[1])
    if len(top2) < 2: continue
    c1, c2 = top2[0][1], top2[1][1]
    fr = c2 / n
    if 0.25 <= fr <= 0.75:
        het_sites.append((rpos, top2, fr))

n_also = 0
for rpos, top2, fr in het_sites:
    t = tn.get(rpos, {})
    n = sum(t.values())
    if n < 10:
        tt = '(lowcov)'
        continue
    tt2 = sorted(t.items(), key=lambda x: -x[1])
    tf = (tt2[1][1] / n) if len(tt2) >= 2 else 0.0
    is_also = 0.2 <= tf <= 0.8
    n_also += is_also
    print(f'chr10:{rpos+1} norm {tt2[0][0]+tt2[1][0] if len(tt2)>=2 else "?"} frac={fr:.2f} | tumor {n} alt_frac={tf:.2f} het={is_also}')
print(f'normal het sites also het in tumor: {n_also}/{len(het_sites)}')
