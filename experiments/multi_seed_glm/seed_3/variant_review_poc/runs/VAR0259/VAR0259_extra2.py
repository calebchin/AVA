import sys, statistics
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = 'chr2', 54913691, 'G', 'T'
pos0 = POS - 1

th = open_tumor(); nh = open_normal()

def summarize(handle, label):
    print('=====', label)
    reads = list(handle.fetch(CHROM, POS-60, POS+60))
    alts, refs = [], []
    for r in reads:
        if r.is_unmapped or r.is_secondary or r.is_supplementary: continue
        if not (r.reference_start <= pos0 < r.reference_end): continue
        off = pos0 - r.reference_start
        seq = r.query_sequence
        if off < 0 or off >= len(seq): continue
        base = seq[off].upper()
        bq = r.query_qualities[off]
        tag = 'DUP' if r.is_duplicate else ('PRIMARY')
        row = (tag, r.mapq, bq, r.is_reverse, r.reference_start, r.query_name, seq, r.query_qualities, r.cigarstring, r.get_tag('NM') if r.has_tag('NM') else None)
        (alts if base == ALT else refs if base == REF else []).append(row)
    for name, grp in (('ALT', alts), ('REF', refs)):
        print('  %s count=%d' % (name, len(grp)))
        if name == 'ALT':
            for tag, mapq, bq, rev, start, qn, seq, quals, cigar, nm in grp:
                # count mismatches across whole read vs reference stretch
                lo, hi = start, start + len(seq)
                try:
                    fasta = handle.get_reference_sequence
                    refseq = handle.get_reference_sequence(CHROM, lo, hi)
                except Exception:
                    refseq = None
                mm = 0
                if refseq and len(refseq) == len(seq):
                    import re
                    pairs = list(zip(seq.upper(), refseq.upper()))
                    # only count alignment-block mismatches roughly: skip; approximate
                    mm = sum(1 for a,b in pairs if a!=b)
                print('    %s q=%s mapq=%d bq=%d strand=%s start=%d end_dist=%d cigar=%s NM=%s approxMM=%d' % (
                    tag, qn, mapq, bq, '-' if rev else '+', start,
                    (min(off, len(seq)-1-off)) if name=='ALT' else '',
                    cigar, nm, mm))
    return reads

summarize(th, 'TUMOR')
summarize(nh, 'NORMAL')
