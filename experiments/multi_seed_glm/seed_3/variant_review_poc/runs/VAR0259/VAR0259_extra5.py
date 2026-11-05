import sys
from collections import defaultdict
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = 'chr2', 54913691, 'G', 'T'
pos0 = POS - 1
LO, HI = POS-120, POS+120

def pileup(handle, label):
    reads = list(handle.fetch(CHROM, LO, HI))
    cols = defaultdict(list)  # rpos -> list of (base, bq, qname, strand)
    for r in reads:
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate: continue
        if r.mapq < 20: continue
        for qpos, rpos in r.get_aligned_pairs(matches_only=True):
            if rpos is None or not (LO <= rpos < HI): continue
            cols[rpos].append((r.query_sequence[qpos].upper(), r.query_qualities[qpos], r.query_name, 'F' if not r.is_reverse else 'R'))
    print('===== ', label)
    cons = {}
    for rpos in sorted(cols):
        cnt = defaultdict(int)
        for b,_,_,_ in cols[rpos]: cnt[b]+=1
        tot = sum(cnt.values())
        if tot < 20: continue
        maj, mj = max(cnt.items(), key=lambda kv: kv[1])
        if mj/tot < 0.9:
            print('  lowconsensus rel%+d tot=%d %s' % (rpos-POS, tot, dict(cnt)))
        cons[rpos] = maj
    # alt read names
    altnames = set(n for b,bq,n,s in cols.get(pos0, []) if b == ALT)
    print('  alt read names:', sorted(altnames))
    print('  --- per-alt-read nonconsensus mismatches in +/-120bp:')
    for r in reads:
        if r.query_name not in altnames: continue
        if r.is_duplicate or r.is_secondary or r.is_supplementary: 
            print('    %s (dup/sec) skipped' % r.query_name); continue
        mm = []
        for qpos, rpos in r.get_aligned_pairs(matches_only=True):
            if rpos is None or rpos not in cons: continue
            qb = r.query_sequence[qpos].upper()
            if qb != cons[rpos] and rpos != pos0:
                mm.append((rpos-POS, cons[rpos]+'>'+qb, r.query_qualities[qpos]))
        print('    %s start=%d mapq=%d bq(pos)=%d: %s' % (r.query_name, r.reference_start, r.mapq, r.query_qualities[pos0-r.reference_start], mm))
    print('  --- site allele table (non-dup, MQ>=20):')
    cnt = defaultdict(int); strands=defaultdict(int)
    for b, bq, n, s in cols.get(pos0, []):
        cnt[b]+=1; strands[s]+=1
    print('   ', dict(cnt), dict(strands))

pileup(open_tumor(), 'TUMOR')
pileup(open_normal(), 'NORMAL')
