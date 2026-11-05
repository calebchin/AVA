import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts')
import bam_access

POS0 = 159049176
TARGET = POS0 - 25

for tag, opener in (('TUMOR', bam_access.open_tumor), ('NORMAL', bam_access.open_normal)):
    bam = opener()
    stats = {'A_xa': 0, 'A_no': 0, 'G_xa': 0, 'G_no': 0, 'G_xa_nm': [], 'A_xa_nm': []}
    seen = set()
    print('====', tag)
    for col in bam.pileup('chr1', TARGET, TARGET + 1, truncate=True, stepper='nofilter',
                          max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != TARGET:
            continue
        for pr in col.pileups:
            a = pr.alignment
            q = pr.query_position
            if q is None or a.query_name in seen:
                continue
            seen.add(a.query_name)
            b = a.query_sequence[q].upper()
            xa = a.get_tag('XA') if a.has_tag('XA') else None
            nm = a.get_tag('NM') if a.has_tag('NM') else None
            k = ('A' if b == 'A' else 'G')
            if xa:
                stats[k + '_xa'] += 1
                stats[k + '_xa_nm'].append((xa.split(',')[3] if len(xa.split(',')) > 3 else '?',
                                            xa.split(',')[1] if len(xa.split(',')) > 1 else '?'))
            else:
                stats[k + '_no'] += 1
    for k in ('A', 'G'):
        print('  %s-allele: with XA=%d without=%d  XA(pos,NM)=%s' % (
            k, stats[k + '_xa'], stats[k + '_no'], stats[k + '_xa_nm']))
    bam.close()

# mates of the 4 tumor C reads and a few G reads: do THEY carry XA?
print()
print('==== mates of C reads / G reads ====')
C = ['6339:4006', '11495:49047', '10500:29568', '22568:47517', '28120:23555', '12023:24716', '16594', '46603']
bt = bam_access.open_tumor()
for r in bt.fetch('chr1', POS0 + 300, POS0 + 700):
    short = r.query_name[-12:]
    if any(c in r.query_name for c in C):
        xa = r.get_tag('XA') if r.has_tag('XA') else None
        nm = r.get_tag('NM') if r.has_tag('NM') else None
        print('  mate %-18s %s MQ%3d NM%-3s cig=%-8s XA=%s' % (
            r.query_name[-18:], 'R' if r.is_reverse else 'F', r.mapping_quality, nm, r.cigarstring, xa))
bt.close()