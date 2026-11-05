import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts')
import bam_access

POS0 = 159049176
TARGET = POS0 - 25

want_names = {}
for tag, opener in (('TUMOR', bam_access.open_tumor), ('NORMAL', bam_access.open_normal)):
    bam = opener()
    names = set()
    for col in bam.pileup('chr1', TARGET, TARGET + 1, truncate=True, stepper='nofilter',
                          max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != TARGET:
            continue
        for pr in col.pileups:
            a = pr.alignment
            q = pr.query_position
            if q is None or a.query_sequence is None:
                continue
            if a.query_sequence[q].upper() == 'A':
                names.add(a.query_name)
    want_names[tag] = names
    bam.close()

for tag, opener in (('TUMOR', bam_access.open_tumor), ('NORMAL', bam_access.open_normal)):
    bam = opener()
    alt = {}
    for r in bam.fetch('chr1', POS0 - 1, POS0):
        if r.has_tag('XA') or r.has_tag('SA') or r.has_tag('mc') or r.has_tag('MC'):
            pass
        alt[r.query_name] = None
    # P0 allele per read
    p0 = {}
    for col in bam.pileup('chr1', POS0, POS0 + 1, truncate=True, stepper='nofilter',
                          max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            if pr.query_position is not None:
                p0[pr.alignment.query_name] = pr.alignment.query_sequence[pr.query_position].upper()
    bam.close()

    bam = opener()
    print('====', tag, ': A@M25 reads: mates + tags')
    for r in bam.fetch('chr1', TARGET - 200, TARGET + 200):
        if r.query_name not in want_names[tag]:
            continue
        xa = r.get_tag('XA') if r.has_tag('XA') else None
        sa = r.get_tag('SA') if r.has_tag('SA') else None
        print('  %-18s %s MQ%3d NM%-3s matechr%s:%-9d tlen%-6d proper=%d dup=%d supp=%d sec=%d  P0=%s cig=%s XA=%s SA=%s' % (
            r.query_name[-18:], 'R' if r.is_reverse else 'F', r.mapping_quality,
            r.get_tag('NM') if r.has_tag('NM') else '?',
            r.next_reference_id, r.next_reference_start, r.template_length,
            r.is_proper_pair, r.is_duplicate, r.is_supplementary, r.is_secondary,
            p0.get(r.query_name, '-'), r.cigarstring,
            (xa[:60] if xa else None), (sa[:60] if sa else None)))
    bam.close()