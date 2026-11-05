import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts')
import bam_access

ALTS = {'K00139:315:HKKFGBBXX:5:1103:15443:35985',
        'K00139:315:HKKFGBBXX:5:2126:12094:12673',
        'K00139:315:HKKFGBBXX:1:1101:13352:14361'}
POS = 139487303
pos0 = POS - 1

bt = bam_access.open_tumor()
for al in bt.fetch('chr7', pos0, pos0 + 1):
    if al.query_name not in ALTS:
        continue
    seq = al.query_sequence
    quals = al.query_qualities
    tags = dict(al.get_tags())
    md = tags.get('MD')
    print('===', al.query_name, 'rev', bool(al.is_reverse), 'len', al.query_length,
          'MQ', al.mapping_quality, 'span', al.reference_start, al.reference_end)
    print('   site at query index', POS - al.reference_start, 'of', len(seq))
    print('   MD:', md, ' NM:', al.get_tag('NM') if al.has_tag('NM') else None,
          ' CIGAR:', al.cigarstring)
    # parse MD into mismatch positions
    if md:
        rp = al.reference_start
        i = 0
        cur = ''
        events = []
        # simple tokenizer
        import re
        for tok in re.finditer(r'\d+|\^[A-Za-z]+|[A-Za-z]', md):
            t = tok.group(0)
            if t[0].isdigit():
                rp += int(t)
            elif t[0] == '^':
                events.append((rp, 'del:' + t[1:], None, rp - pos0))
            else:
                for c in t:
                    events.append((rp, c, None, rp - pos0))
                    rp += 1
        for e in events:
            print('   mismatch/indel at ref', e[0], e[1], 'dist_from_site %+d' % e[3])
bt.close()