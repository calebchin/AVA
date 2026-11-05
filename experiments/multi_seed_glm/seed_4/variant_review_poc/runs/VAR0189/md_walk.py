import sys, collections, re
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts')
import bam_access

pos0 = 10259769 - 1

def go(bam, label):
    res = {}
    for col in bam.pileup('chr12', pos0-2, pos0+3, truncate=True, stepper='nofilter', max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0: continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None: continue
            if not aln.has_tag('MD'): continue
            seq = aln.query_sequence; qual = aln.query_qualities or None
            md = aln.get_tag('MD'); cigp = aln.cigartuples
            rp = 0; qp = 0; idx = 0; mm = []
            for op, ln in cigp:
                if op in (0, 7, 8):
                    rp_end = rp + ln
                    while rp < rp_end:
                        m2 = re.match(r'\^([ACGTNacgtn]+)', md[idx:])
                        if m2:
                            dl = len(m2.group(1)); idx += len(m2.group(0)); rp += dl; continue
                        m2 = re.match(r'(\d+)', md[idx:])
                        if m2:
                            d = int(m2.group(1)); idx += len(m2.group(1))
                            step = min(d, rp_end - rp)
                            rp += step; qp += step; continue
                        m2 = re.match(r'([ACGTNacgtn])', md[idx:])
                        if m2:
                            b = m2.group(1).upper(); idx += 1
                            gpos = aln.reference_start + rp
                            bq = int(qual[qp]) if qual else 30
                            mm.append((gpos - pos0, b, seq[qp].upper(), bq))
                            rp += 1; qp += 1; continue
                        break
                    rp = rp_end
                elif op == 2:
                    m2 = re.match(r'\^([ACGTNacgtn]+)', md[idx:])
                    if m2: idx += len(m2.group(0))
                    rp += ln
                elif op == 1:
                    qp += ln
                elif op in (4, 5, 6):
                    if op == 4: qp += ln
            res[aln.query_name] = dict(tgt=seq[qpos].upper(), rev=bool(aln.is_reverse),
                                       start=aln.reference_start, cigar=aln.cigarstring,
                                       nm=int(aln.get_tag('NM')), mm=mm, qpos=qpos)
    bam.close()
    pat = collections.defaultdict(lambda: collections.defaultdict(int))
    for n, r in res.items():
        offs = tuple(sorted(o for o, b, rb, q in r['mm']))
        pat[offs][r['tgt']] += 1
    print('#####', label)
    for offs, d in sorted(pat.items()):
        print('  mm_offsets=%-14s reads=%s' % (offstr(offs), dict(d)))
    alts = [(n, r) for n, r in res.items() if r['tgt'] == 'T']
    print('  ALT reads: %d' % len(alts))
    for n, r in alts:
        print('    %s mm=%s' % (n[-12:], [(o, rb + '>' + b, q) for o, b, rb, q in r['mm']]))
    ct = [(n, r) for n, r in res.items() if r['tgt'] == 'C' and any(o == 24 for o, b, rb, q in r['mm'])]
    print('  REF reads with +24 mismatch: %d' % len(ct))
    for n, r in ct[:12]:
        print('    %s mm=%s' % (n[-12:], [(o, rb + '>' + b, q) for o, b, rb, q in r['mm']]))

def offstr(offs):
    s = []
    for o in offs:
        s.append(('+0' if o == 0 else '%+d' % o))
    return ','.join(s)

for label, bam in (('TUMOR', bam_access.open_tumor()), ('NORMAL', bam_access.open_normal())):
    go(bam, label)
