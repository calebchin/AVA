import sys, re
from collections import defaultdict
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts')
import bam_access

POS0 = 159049176          # candidate, 0-based (ref T)
TARGET = POS0 - 25        # 1-based 159049152, ref A, majority base G
HALF = 150

def md_positions(aln):
    """Return dict refpos(0-based)->(refbase, readbase) for mismatches, plus counts of I/D."""
    out = {}
    indels = 0
    md = aln.get_tag('MD') if aln.has_tag('MD') else None
    if md is None:
        return out, indels
    rp = aln.reference_start
    toks = re.findall(r'\d+|\^[A-Za-z]+|[ACGTNacgtn]', md)
    qi = 0
    ci = 0
    cig = aln.cigartuples
    # walk MD tokens along M-blocks; indels encountered via cigar between blocks
    mi = 0
    ref_consumed_by_cig_before_next_m = 0
    for op, l in cig:
        if op in (0, 7, 8):
            # consume MD for this M block
            for k in range(l):
                # find next mismatch in MD at this ref pos? simpler: rebuild mismatch list separately
                pass
            rp += l
        elif op in (2, 3):
            rp += l
            indels += 1
        elif op == 1:
            indels += 1
    # simpler approach: parse MD tokens to list of (refpos, refletter)
    rp = aln.reference_start
    mism = []
    for t in toks:
        if t.isdigit():
            rp += int(t)
        elif t.startswith('^'):
            rp += len(t) - 1
        else:
            mism.append((rp, t))
            rp += 1
    for p, lb in mism:
        out[p] = (lb, None)
    return out, indels


def read_mismatches(aln, half=HALF):
    """map refpos->read base for every aligned base inside window."""
    d = {}
    rp = aln.reference_start
    qi = 0
    for op, l in aln.cigartuples:
        if op in (0, 7, 8):
            for k in range(l):
                if abs(rp - POS0) <= half:
                    d[rp] = aln.query_sequence[qi].upper()
                rp += 1
                qi += 1
        elif op in (2, 3):
            for k in range(l):
                if abs(rp - POS0) <= half:
                    d[rp] = None  # deletion
                rp += 1
        elif op == 1:
            qi += l
        elif op == 4:
            qi += l
    return d


print('Per-read full-read mismatch profiles (window +150), grouped by M25 allele')
for tag, opener in (('TUMOR', bam_access.open_tumor), ('NORMAL', bam_access.open_normal)):
    bam = opener()
    reads = []
    for r in bam.fetch('chr1', POS0 - 1, POS0):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_qcfail:
            continue
        mm = read_mismatches(r)
        if not mm:
            continue
        m25 = mm.get(TARGET)
        p0 = mm.get(POS0)
        # mismatch sites excluding the P0 itself
        sites = sorted(p - POS0 for p, b in mm.items()
                       if p != POS0 and b is not None and b != m25 and True)
        reads.append(dict(qn=r.query_name[-14:], rev=r.is_reverse, mq=r.mapping_quality,
                          m25=m25, p0=(None if p0 is None else p0),
                          nm=r.get_tag('NM') if r.has_tag('NM') else None,
                          cig=r.cigarstring,
                          sites=[(s, mm[POS0 + s]) for s in sites][:6],
                          mate=(r.next_reference_start if r.next_reference_start >= 0 else None),
                          tlen=r.template_length))
    bam.close()
    print('====', tag, ' reads spanning P0:', len(reads))
    for r in sorted(reads, key=lambda x: (str(x['m25']), x['p0'] or 'z', -x['mq'])):
        print('  m25=%-5s p0=%-4s %s MQ%3d NM%-3s %-6s mate>%-9s tlen%-6s othermm=%s' % (
            r['m25'], r['p0'], 'R' if r['rev'] else 'F', r['mq'], r['nm'], r['cig'],
            r['mate'], r['tlen'], r['sites']))