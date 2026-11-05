import sys, os
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
from collections import Counter

CH='chr4'; pos0=164755095
nb = bam_access.open_normal()
cons = {}
for a in nb.fetch(CH, pos0-40, pos0+41):
    if a.mapping_quality < 60 or a.query_sequence is None or a.is_secondary or a.is_supplementary:
        continue
    s = a.get_reference_sequence()
    for j, ch in enumerate(s):
        cons.setdefault(a.reference_start+j, []).append(ch.upper())
nb.close()
def cons_base(p):
    c = Counter(cons.get(p, []))
    return c.most_common(1)[0][0] if c else None
ctx = ''.join(cons_base(p) or '?' for p in range(pos0-10, pos0+11))
print('reference context pos-10..pos+10 (site = 11th char):', ctx)

tb = bam_access.open_tumor()
for col in tb.pileup(CH, pos0, pos0+1, truncate=True, stepper='nofilter',
                     max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != pos0:
        continue
    for pr in col.pileups:
        a = pr.alignment
        qpos = pr.query_position
        if qpos is None or a.query_sequence is None:
            continue
        if a.query_sequence[qpos].upper() != 'G':
            continue
        bq = int(a.query_qualities[qpos])
        print('ALT read', a.query_name, 'rev', a.is_reverse, 'altBQ', bq, 'cigar', a.cigarstring,
              'span', a.reference_start, a.reference_end)
        lo, hi = max(0, qpos-8), min(len(a.query_sequence), qpos+8)
        print('   query ctx read-order[%d:%d]:'%(lo,hi), a.query_sequence[lo:hi])
        print('   query BQ window:', list(a.query_qualities[lo:hi]))
        mm = []
        if a.cigartuples and all(op==0 for op,l in a.cigartuples):
            for p in range(a.reference_start, a.reference_end):
                qidx = p - a.reference_start
                rb = cons_base(p)
                qb = a.query_sequence[qidx].upper()
                if rb and qb != rb:
                    mm.append((p, rb, qb, int(a.query_qualities[qidx]), 'SITE' if p==pos0 else ''))
        print('   mismatches vs consensus ref (pos,refb,readb,bq):', mm)
tb.close()
