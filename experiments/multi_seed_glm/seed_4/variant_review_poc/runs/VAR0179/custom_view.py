import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS, REF, ALT = "chr8", 2919712, "C", "T"  # 1-based

def read_detail(read):
    # full ref positions covered and bases at those positions
    pairs = read.get_aligned_pairs(matches_only=True)
    out = []
    for rp, qp in pairs:
        base = read.query_sequence[qp]
        bq = read.query_qualities[qp]
        out.append((rp, base, int(bq)))
    return out

for label, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
    f = opener()
    print("=" * 20, label)
    for read in f.fetch(CHROM, POS - 1, POS):
        if read.is_unmapped:
            continue
        seq = read.query_sequence
        qual = read.query_qualities
        refpos = None
        base = None
        bq = None
        for rp, qp in read.get_aligned_pairs(matches_only=True):
            if rp == POS - 1:
                refpos, base, bq = rp, seq[qp], int(qual[qp])
                break
        if base is None:
            base, bq = "*", None  # del/skip
        tag = ""
        if base == ALT:
            tag = " <<< ALT"
        mism = []
        md_tups = []
        try:
            for rp, qp in read.get_aligned_pairs(matches_only=True):
                b = seq[qp]
                q = int(qual[qp])
                md_tups.append((rp, b, q))
        except Exception:
            pass
        info = dict(qname=read.query_name, strand="+" if not read.is_reverse else "-",
                    start=read.reference_start + 1, end=read.reference_end,
                    mapq=read.mapping_quality, cigar=read.cigarstring,
                    base=base, bq=bq, nm=read.get_tag("NM") if read.has_tag("NM") else None,
                    dup=read.is_duplicate, sec=read.is_secondary, supp=read.is_supplementary,
                    prop=read.is_proper_pair, tlen=read.template_length)
        print(info, tag)
        if base == ALT:
            # print positions of all mismatches (non-ref bases approximated by quality/no - just list low-BQ and base at target neighbors)
            d = read_detail(read)
            print("   read span with BQs (ref_pos,base,bq) within 10bp of variant:", [x for x in d if abs(x[0] - POS) <= 10])
    f.close()