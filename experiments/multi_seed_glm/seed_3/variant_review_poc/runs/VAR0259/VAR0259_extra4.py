import sys
from collections import Counter, defaultdict
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = 'chr2', 54913691, 'G', 'T'
pos0 = POS - 1
LO, HI = POS-100, POS+100

def pileup(handle, label):
    reads = list(handle.fetch(CHROM, LO, HI))
    cols = defaultdict(lambda: defaultdict(list))   # refpos -> base -> list of (bq, qname, strand)
    alt_read_names = set()
    for r in reads:
        if r.is_unmapped or r.is_secondary or r.is_supplementary: continue
        if r.is_duplicate: continue
        if r.mapq < 20: continue
        for qpos, rpos in r.get_aligned_pairs(matches_only=True):
            if rpos is None: continue
            if not (LO <= rpos < HI): continue
            base = r.query_sequence[qpos].upper()
            cols[rpos][base].append((r.query_qualities[qpos], r.query_name, 'F' if not r.is_reverse else 'R', r.mapq))
    # find consensus mismatches
    print('===== ', label)
    # alt read names
    for rpos in sorted(cols):
        c = cols[rpos]
        if rpos == pos0: continue
        tot = sum(len(v) for v in c.values())
        if tot < 20: continue
        rows_list = [(b, v) for b, v in c.items()]
        if len(rows) / tot > 0.9: continue
        print('  pos %d (rel %+d) tot=%d maj=%s(%.2f) others=%s' % (rpos, rpos-pos0-1, tot, maj, len(rows)/tot,
              {b: len(v) for b,v in c.items() if b!=maj}))
    # alt reads: their other mismatches in window
    for rpos in sorted(cols):
        c = cols[rpos]
        altB = c.get(ALT, [])
        if rpos == pos0 and altB:
            names = [x[1] for x in altB]
            alt_read_names = set()
            # print alt read names and their full mismatch list in window
            read_rows = {}
            for r in reads:
                if r.query_name in set(names):
                    read_rows[r.query_name] = r
            print('  --- ALT read mismatch columns within +/-100bp (rel, nonconsensus):')
            # build consensus
            cons = {p: max(c2.items(), key=lambda kv: len(kv[1]))[0] for p, c2 in cols.items() if len(c2)>=20}
            for nm in sorted(set(names)):
                rr = read_rows[nm]
                mm = []
                for qpos, rpos2 in rr.get_aligned_pairs(matches_only=True):
                    if rpos2 is None: continue
                    if rpos2 not in cons: continue
                    qb = rr.query_sequence[qpos].upper()
                    if cons[rpos2] != qb and rpos2 != pos0 and rr.mapq>=20 and not rr.is_duplicate:
                        mm.append((rpos2-pos0-1, cons[rpos2]+'>'+qb))
                    elif rpos2 == pos0 and qb == ALT and not (rr.is_duplicate or rr.mapq<20):
                        pass
                print('    %s start=%d mapq=%d bq=%s: nonconsensus=%s' % (nm, rr.reference_start, rr.mapq, rr.query_qualities[pos0-rr.reference_start] if rr.reference_start <= pos0 < rr.reference_end else '?', mm))
    return

th = open_tumor(); pileup(th, "TUMOR")
nh = open_normal(); pileup(nh, "NORMAL")
