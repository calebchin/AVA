import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts')
import bam_access
import re

ALTS = {'K00139:315:HKKFGBBXX:5:1103:15443:35985',
        'K00139:315:HKKFGBBXX:5:2126:12094:12673',
        'K00139:315:HKKFGBBXX:1:1101:13352:14361'}
POS = 139487303
pos0 = POS - 1

bt = bam_access.open_tumor()
recs = {}
for al in bt.fetch('chr7', pos0, pos0 + 1):
    if al.query_name in ALTS:
        seq = al.query_sequence
        quals = al.query_qualities
        md = dict(al.get_tags()).get('MD')
        mq_list = [int(q) for q in quals]
        print('===', al.query_name[:60], 'secondary', bool(al.is_secondary), 'supp',
              bool(al.is_supplementary), 'len', len(seq), 'MQ', al.mapping_quality,
              'meanBQ %.1f' % (sum(mq_list) / len(mq_list)))
        print('   MD:', md, ' NM:', al.get_tag('NM'), ' CIGAR:', al.cigarstring)
        # map ref pos -> query index once
        ref2q = {}
        for pair in al.get_aligned_pairs():
            if pair[0] is not None and pair[1] is not None:
                ref2q[pair[0]] = pair[1]
        rp = al.reference_start
        for tok in re.finditer(r'\d+|\^[A-Za-z]+|[A-Za-z]', md):
            t = tok.group(0)
            if t[0].isdigit():
                rp += int(t)
            elif t[0] == '^':
                print('   DEL ref=%d %s dist=%+d' % (rp, t, rp - pos0))
            else:
                for c in t:
                    qi = ref2q.get(rp)
                    if qi is not None and qi < len(seq):
                        print('   mm ref=%d refbase=%s readbase=%s BQ=%d dist=%+d' %
                              (rp, c, seq[qi], int(quals[qi]), rp - pos0))
                    else:
                        print('   mm ref=%d refbase=%s (no query base) dist=%+d' % (rp, c, rp - pos0))
                    rp += 1
bt.close()

print()
print('--- ref-read mismatch baseline near site (MD-based, +-30bp), N=88 ref reads ---')
bt = bam_access.open_tumor()
near_counts = []
for al in bt.fetch('chr7', pos0, pos0 + 1):
    seq = al.query_sequence
    if seq is None:
        continue
    qp_site = pos0 - al.reference_start
    if qp_site < 0 or qp_site >= len(seq):
        continue
    b = seq[qp_site].upper()
    mq_list = [int(q) for q in al.query_qualities]
    is_alt = (b == 'T')
    md = dict(al.get_tags()).get('MD')
    if md is None:
        near_counts.append((is_alt, None))
        continue
    rp = al.reference_start
    near_mms = []
    for tok in re.finditer(r'\d+|\^[A-Za-z]+|[A-Za-z]', md):
        t = tok.group(0)
        if t[0].isdigit():
            rp += int(t)
        elif t[0] == '^':
            if abs(rp - pos0) <= 30:
                near_mms.append((rp, 'DEL' + t[1:]))
        else:
            for c in t:
                if abs(rp - pos0) <= 30:
                    near_mms.append((rp, c))
                rp += 1
    near_counts.append((is_alt, near_mms))
bt.close()

ref_stats = [(n) for alt, n in near_counts if not alt]
alt_stats = [n for alt, n in near_counts if alt]
with_ref_mm = sum(1 for n in ref_stats if n)
tot_ref = len(ref_stats)
per_ref_mm = sum(len(n) for n in ref_stats if n)
print('ref reads: %d total, %d with >=1 mismatch/indel within +-30bp, total near-site events %d'
      % (tot_ref, with_ref_mm, per_ref_mm))
print('per-read near-site mismatch counts for ref reads with any:',
      sorted(len(n) for n in ref_stats if n))
print('alt reads near-site events:')
for n in alt_stats:
    print('   ', n)