import sys, statistics, collections
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

CHROM, POS = 'chr8', 134551401  # 1-based
POS0 = POS - 1

def reads(fh):
    for r in fh.fetch(CHROM, POS0, POS0 + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        yield r

def stats(fh):
    ref_nm, alt_nm = [], []
    basequals = collections.Counter()
    for r in reads(fh):
        seq = r.query_sequence
        qual = r.query_qualities
        nm = r.get_tag('NM') if r.has_tag('NM') else None
        # cigar walk to find base at POS0
        p, idx = r.reference_start, 0
        target = None
        for op, ln in r.cigartuples or []:
            if op in (0, 7, 8):
                if p <= POS0 < p + ln:
                    off = POS0 - p
                    target = (seq[idx + off], qual[idx + off])
                    break
                p += ln; idx += ln
            elif op in (1,):
                idx += ln
            elif op in (2, 3, 6):
                p += ln if op != 6 or True else 0
                if op in (2, 3):
                    p += 0
            elif op == 4:
                idx += ln
            else:
                p += ln if op in (2, 3) else 0
        if target is None:
            continue
        b, q = target
        basequals[b] += 1
        if b == 'G':
            ref_nm.append(nm)
        elif b == 'A':
            alt_nm.append(nm)
    print('base counts:', dict(basequals))
    for name, arr in (('ref G NM', ref_nm), ('alt A NM', alt_nm)):
        if arr:
            print(name, 'n=%d median=%.1f mean=%.2f min=%s max=%s counts=%s' % (
                len(arr), statistics.median(arr), statistics.mean(arr), min(arr), max(arr), dict(collections.Counter(arr))))
        else:
            print(name, 'n=0')

print('== TUMOR ==')
stats(open_tumor())
print('== NORMAL ==')
stats(open_normal())