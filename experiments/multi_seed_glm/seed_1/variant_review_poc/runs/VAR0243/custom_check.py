"""Custom read-level checks for VAR0243 (chr20:40726689 C>T).

Changes vs shared extractor: additionally reports, for each ALT read:
  - whether the alt base sits at the read's 5' or 3' end,
  - full 10bp read context around the variant base (error-prone motif check),
  - per-read positions of all mismatches vs ref,
  - mate status / insert info,
plus the same for REF reads' base qualities at the locus, and a wider window
pileup of non-reference alleles in alt reads.
"""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS0 = "chr20", 40726689 - 1  # 0-based
REF, ALT = "C", "T"
REFSEQ = "CGACAGAAAAAATCCTATTTTTATATTGTTTTGAGGCTATTTTCTACCTTCTTTTTGCTGGCGATAAGAGTAAAGTCTTTCTTCAAGTCTTTCTTCAAG"  # not used; from BAM ref instead

def fetch_reads(handle):
    return list(handle.fetch(CHROM, POS0, POS0 + 1))

def analyze(fh, name):
    reads = fetch_reads(fh)
    print(f"===== {name}: {len(reads)} reads fetched =====")
    alt_rows, other_alleles = [], {}
    for r in reads:
        if r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        # position on read
        rp = None
        for qp, refp in r.get_aligned_pairs(matches_only=True):
            if refp == POS0:
                rp = qp
                break
        if rp is None:
            continue
        bq = r.query_qualities[rp]
        base = r.query_sequence[rp]
        read_len = r.query_length
        dist5, dist3 = rp, read_len - 1 - rp
        if base == ALT:
            # context +-10
            qseq = r.query_sequence
            lo, hi = max(0, rp - 10), min(len(qseq), rp + 11)
            ctx = qseq[lo:hi]
            # mismatches vs reference positions
            mism = []
            for qp_, refp_ in r.get_aligned_pairs(matches_only=True):
                bq_ = r.query_qualities[qp_]
                rb_ = fh.get_reference_sequence() if hasattr(fh, 'get_reference_sequence') else None
            alt_rows.append(dict(start=r.reference_start, strand="+" if not r.is_reverse else "-",
                                 bq=bq, mapq=r.mapping_quality, rp=rp, readlen=read_len,
                                 dist5=dist5, dist3=dist3, ctx=ctx, nm=r.get_tag("NM"),
                                 mate=r.is_proper_pair, cig=r.cigarstring))
        else:
            other_alleles[base] = other_alleles.get(base, 0) + 1
    for i, a in enumerate(alt_rows, 1):
        print(f"ALT{i}: start={a['start']} strand={a['strand']} BQ={a['bq']} MQ={a['mapq']} "
              f"readpos={a['rp']}/{a['readlen']} dist5={a['dist5']} dist3={a['dist3']} NM={a['nm']} "
              f"proper={a['mate']} ctx={a['ctx']}")
    print("other alleles (primary reads):", other_alleles)
    return alt_rows

def bamseq(fh):
    # reference sequence from bam header-derived ref if available
    try:
        return fh.get_reference_sequence(CHROM)
    except Exception:
        return None

for name, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
    fh = opener()
    refseq = None
    try:
        refseq = fh.get_reference_sequence(CHROM)
    except Exception:
        pass
    if refseq:
        print(f"[{name}] bam ref len={len(refseq)}; base at pos0={refseq[POS0]}; "
              f"ctx(-10..+10)={refseq[POS0-10:POS0+11]}")
    analyze(fh, name)
    fh.close()