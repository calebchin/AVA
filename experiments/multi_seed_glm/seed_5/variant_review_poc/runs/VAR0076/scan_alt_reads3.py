import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts')
import bam_access
import re

ALTS = {'K00139:315:HKKFGBBXX:5:1103:15443:35985',
        'K00139:315:HKKFGBBXX:5:2126:12094:12673',
        'K00139:315:HKKFGBBXX:1:1101:13352:14361'}
POS = 139487303
pos0 = POS - 1

print('=== TUMOR: alt reads, what base does the read show at each mismatch pos ===')
bt = bam_access.open_tumor()
for al in bt.fetch('chr7', pos0, pos0 + 1):
    if al.query_name not in ALTS:
        continue
    seq = al.query_sequence
    quals = al.query_qualities
    md = dict(al.get_tags()).get('MD')
    print('---', al.query_name[:50], 'MQ', al.mapping_quality, 'rev', bool(al.is_reverse))
    rp = al.reference_start
    for tok in re.finditer(r'\d+|\^[A-Za-z]+|[A-Za-z]', md):
        t = tok.group(0)
        if t[0].isdigit():
            rp += int(t)
        elif t[0] == '^':
            print('   DEL ref=%d %s dist=%+d' % (rp, t, rp - pos0))
        else:
            for c in t:
                qi = rp - al.reference_start  # all-M cigar
                if 0 <= qi < len(seq):
                    print('   mm ref=%d refbase=%s readbase=%s BQ=%d dist=%+d' %
                          (rp, c, seq[qi], int(quals[qi]), rp - pos0))
                rp += 1
    q_site = pos0 - al.reference_start
    print('   SITE base=%s BQ=%d (read meanBQ %.1f)' %
          (seq[q_site], int(quals[q_site]), sum(int(q) for q in quals) / len(quals)))
bt.close()

print()
print('=== region-error baseline: mismatches within +-30bp of site, tumor ref(C) reads ===')
def baseline(bt, tag):
    total = 0
    reads_with = 0
    events = 0
    sitepos_events = 0
    for al in bt.fetch('chr7', pos0, pos0 + 1):
        seq = al.query_sequence
        if seq is None:
            continue
        qi = pos0 - al.reference_start
        if qi < 0 or qi >= len(seq):
            continue
        if al.is_secondary or al.is_supplementary or al.is_duplicate:
            continue
        if seq[qi].upper() != 'C':
            continue
        total += 1
        md = dict(al.get_tags()).get('MD')
        if md is None:
            continue
        rp = al.reference_start
        got = 0
        for tok in re.finditer(r'\d+|\^[A-Za-z]+|[A-Za-z]', md):
            t = tok.group(0)
            if t[0].isdigit():
                rp += int(t)
            elif t[0] == '^':
                if abs(rp - pos0) <= 30:
                    got += 1
            else:
                for c in t:
                    if abs(rp - pos0) <= 30:
                        got += 1
                    rp += 1
        if got:
            reads_with += 1
            events += got
    print('%s: ref(C) reads %d, with near-site mm %d, near-site mm events %d' %
          (tag, total, reads_with, events))

bt = bam_access.open_tumor()
baseline(bt, 'TUMOR')
bt.close()
bn = bam_access.open_normal()
baseline(bn, 'NORMAL')
bn.close()