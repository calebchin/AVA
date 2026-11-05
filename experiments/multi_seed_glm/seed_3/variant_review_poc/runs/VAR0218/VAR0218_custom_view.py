import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import collections

POS = 17845756  # 1-based
CHROM = "chr1"

for name, fh in (("TUMOR", open_tumor()), ("NORMAL", open_normal())):
    print("="*20, name, "="*20)
    fwd_alt = rev_alt = fwd_ref = rev_ref = 0
    for r in fh.fetch(CHROM, POS-1, POS):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.mapq == 0:
            continue
        seq = r.query_sequence
        quals = r.query_qualities
        refpos = r.reference_start  # 0-based
        # find query offset covering POS
        off = None
        rp = refpos
        qi = 0
        for ctype, clen in r.cigartuples:
            if ctype in (0,7,8):
                if rp <= POS-1 < rp+clen:
                    off = qi + (POS-1-rp)
                    break
                rp += clen; qi += clen
            elif ctype == 1:
                qi += clen
            elif ctype == 2:
                rp += clen
            elif ctype in (4,5,6):
                qi += clen
        if off is None:
            continue
        base = seq[off]
        bq = quals[off]
        rev = r.is_reverse
        # distance from alt position to read ends along the READ sequence
        if rev:
            dist_to_5p, dist_to_3p = (len(seq)-1-off), off
        else:
            dist_to_5p, dist_to_3p = off, (len(seq)-1-off)
        if base == 'G':
            if rev: rev_alt += 1
            else: fwd_alt += 1
            print(f"ALT {r.query_name} rev={rev} start={refpos+1} mapq={r.mapq} bq={bq} "
                  f"readlen={len(seq)} off={off} d5={dist_to_5p} d3={dist_to_3p} nm={r.get_tag('NM') if r.has_tag('NM') else '?'} "
                  f"ctx={seq[max(0,off-5):off]}[{base}]{seq[off+1:off+6]} qctx={list(quals[max(0,off-3):off+4])} cig={r.cigarstring}")
        elif base == 'A':
            if rev: rev_ref += 1
            else: fwd_ref += 1
    print(f"summary: fwd_alt={fwd_alt} rev_alt={rev_alt} fwd_ref={fwd_ref} rev_ref={rev_ref}")
