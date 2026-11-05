import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts')
import bam_access


def seg(aln, lo, hi):
    """Query bases aligned to 0-based ref positions lo..hi; '*' at deletions."""
    out = []
    rp = aln.reference_start
    qi = 0
    for op, l in aln.cigartuples:
        if op in (0, 7, 8):
            for k in range(l):
                if lo <= rp <= hi:
                    out.append(aln.query_sequence[qi].upper())
                rp += 1
                qi += 1
        elif op in (2, 3):  # D, N: consume reference, no query base
            for k in range(l):
                if lo <= rp <= hi:
                    out.append('*')
                rp += 1
        elif op == 1:  # insertion consumes query only
            if lo <= rp <= hi or (rp - 1 <= hi and rp >= lo):
                out.append('%di' % l)
            qi += l
        elif op == 4:
            qi += l
    return ''.join(out)


POS0 = 159049176
TARGET = POS0 - 25
for tag, opener in (('TUMOR', bam_access.open_tumor), ('NORMAL', bam_access.open_normal)):
    bam = opener()
    rows = []
    for col in bam.pileup('chr1', TARGET, TARGET + 1, truncate=True, stepper='nofilter',
                          max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != TARGET:
            continue
        for pr in col.pileups:
            a = pr.alignment
            q = pr.query_position
            if q is None or a.query_sequence is None:
                continue
            b = a.query_sequence[q].upper()
            rows.append((b, 'R' if a.is_reverse else 'F', a.mapping_quality,
                         a.query_name[-18:], seg(a, TARGET - 8, TARGET + 8),
                         seg(a, POS0 - 6, POS0 + 6), a.cigarstring))
    bam.close()
    print('====', tag)
    for b, s, mq, nm, c1, c2, cig in sorted(rows, key=lambda r: (r[0], -r[2])):
        print('  %s %s MQ%3d %-18s M25ctx[%s] P0ctx[%s] %s' % (b, s, mq, nm, c1, c2, cig))