import sys
from collections import Counter
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts')
import bam_access

CHROM, POS0 = 'chr9', 2503016
bam = bam_access.open_tumor()
cons = {}
for col in bam.pileup(CHROM, POS0-100, POS0+101, stepper='nofilter', max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    cnt = Counter()
    for pr in col.pileups:
        a = pr.alignment
        if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail: continue
        q = pr.query_position
        if q is None or a.query_qualities is None: continue
        if int(a.query_qualities[q]) < 20: continue
        cnt[a.query_sequence[q].upper()] += 1
    if cnt: cons[col.reference_pos] = cnt.most_common(1)[0][0]

for col in bam.pileup(CHROM, POS0, POS0+1, truncate=True, stepper='nofilter', max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0: continue
    for pr in col.pileups:
        a = pr.alignment
        q = pr.query_position
        if q is None or a.query_sequence is None: continue
        base = a.query_sequence[q].upper()
        bq = int(a.query_qualities[q]) if a.query_qualities is not None else None
        if base != 'T': continue
        rpairs = []
        rpos, qp = a.reference_start, 0
        for op, l in (a.cigartuples or []):
            if op in (0, 7, 8):      # M, =, X
                for k in range(l):
                    rpairs.append((rpos + k, qp + k))
                rpos += l; qp += l
            elif op == 1:            # I
                qp += l
            elif op == 2:            # D
                rpos += l
            elif op == 4:            # S
                qp += l
        mms = []
        for rp, qk in rpairs:
            qb = a.query_sequence[qk].upper()
            rb = cons.get(rp)
            if rb and qb != rb:
                qbz = int(a.query_qualities[qk]) if a.query_qualities else -1
                mms.append((rp, f'{rb}>{qb}|Q{qbz}'))
        ctx = a.query_sequence[max(0, q-4): q+5].upper()
        print('alt read start', a.reference_start, 'len', a.query_length, 'bq@site', bq, 'ctx', ctx,
              'n_mm_vs_consensus', len(mms), 'first_mms', mms[:8])
bam.close()