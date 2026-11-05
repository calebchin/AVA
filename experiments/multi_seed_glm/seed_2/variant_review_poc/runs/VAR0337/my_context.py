import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal
import pysam

POS = 66126573  # 1-based
chrom = 'chr10'
start0 = POS - 1

def flank_pileup(bam, label, pad=25):
    cols = {}
    indels = []
    fetchreg = f'{chrom}:{POS-pad}-{POS+pad}'
    nreads = 0
    for read in bam.fetch(chrom, start0-pad, start0+pad+1):
        if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
            continue
        nreads += 1
        cigar = read.cigartuples
        # record indels near locus
        for op, ln in cigar:
            if op in (1, 2):
                rp = read.reference_start
                if rp is not None and abs((rp) - start0) < pad:
                    pass
        for qpos, rpos in read.get_aligned_pairs(matches_only=False):
            if rpos is None: continue
            if abs(rpos - start0) <= pad:
                if qpos is None:
                    cols.setdefault(rpos, {'del':0})['del'] = cols.setdefault(rpos, {'del':0}).get('del',0)+1 if op==2 else cols.setdefault(rpos, {'del':0}).get('del',0)
    # simpler: use get_aligned_pairs with matches_only for bases
    agg = {}
    for read in bam.fetch(chrom, start0-pad, start0+pad+1):
        if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
            continue
        for qpos, rpos in read.get_aligned_pairs(matches_only=True):
            if rpos is None: continue
            if abs(rpos - start0) <= pad:
                b = read.query_sequence[qpos].upper()
                q = read.query_qualities[qpos]
                a = agg.setdefault(rpos, {})
                a[b] = a.get(b, 0) + 1
                if q < 20:
                    a['lowq'] = a.get('lowq', 0) + 1
    print(f'== {label} position-by-position flanking pileup (offset rel to variant, refBase, counts A/C/G/T), fwd/rev alt counts at variant:')
    # need ref sequence; use consensus from normal? print raw counts
    for rpos in sorted(agg):
        a = agg[rpos]
        counts = {k: a[k] for k in ('A','C','G','T') if k in a}
        off = rpos - start0
        print(f'  off={off:+d}\t{counts}\tlowq={a.get("lowq",0)}')

flank_pileup(open_tumor(), 'TUMOR')
flank_pileup(open_normal(), 'NORMAL')
