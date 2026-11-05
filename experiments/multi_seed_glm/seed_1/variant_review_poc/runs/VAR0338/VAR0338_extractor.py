"""Modified extractor for VAR0338 (candidate chr7:97951035 T>C).

Changes vs the shared script (extract_pileup_features.py):
  * adds reference-read comparisons: NM distribution over REFERENCE reads in
    tumor and normal (so alt NM 2-4 can be judged against the local background);
  * adds read-length context for alt vs ref reads;
  * dumps full per-alt-read detail: CIGAR string, full NM tag, the alt read's
    own mismatch positions vs the reference, and both mates' info;
  * checks the local reference sequence +-10bp around the locus (context /
    homopolymer check);
  * checks where the 3 alt reads' mates map (mate mapping quality) to test for
    a misalignment artifact.
Runs only over a fixed window around the candidate locus; no verdict.
"""
import sys, os, json
import pysam
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr7", 97951035, "T", "C"
ZERO_POS = POS - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0338/VAR0338_extra.json"

def read_detail(a, read):
    return {
        "qname": read.query_name,
        "flag": read.flag,
        "strand": "-" if read.is_reverse else "+",
        "mapq": read.mapping_quality,
        "cigar": read.cigarstring,
        "read_len": read.query_length,
        "nm_tag": read.get_tag("NM") if read.has_tag("NM") else None,
        "start": read.reference_start + 1,
        "mate_refname": read.next_reference_name,
        "mate_pos": read.next_reference_start + 1,
        "mate_mapq": None,
    }

def build_consensus(bam, lo, hi):
    """Pileup-derived reference sequence over [lo,hi) 0-based: consensus of high-MQ reads."""
    cols = {}
    for r in bam.fetch(CHROM, lo, hi):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.mapping_quality < 20:
            continue
        for ri, rp in r.get_aligned_pairs(with_seq=False):
            if rp is None or ri is None:
                continue
            cols.setdefault(rp, []).append(r.query_sequence[ri].upper())
    cons = {}
    for rp, bases in cols.items():
        c = Counter(bases)
        cons[rp] = c.most_common(1)[0][0] if c.most_common(1)[0][1] >= 3 else None
    return cons

def read_mismatches(read, cons):
    mms = []
    for ri, rp in read.get_aligned_pairs(with_seq=False):
        if rp is None or ri is None:
            continue
        refb = cons.get(rp)
        if refb is None:
            continue
        q = read.query_sequence[ri].upper()
        if q != refb:
            mms.append({"read_i": ri, "ref_pos": rp + 1, "read_base": q, "cons_base": refb})
    return mms

def analyze(bam, label):
    recs = [r for r in bam.fetch(CHROM, ZERO_POS - 60, ZERO_POS + 60) if not (r.is_duplicate or r.is_secondary or r.is_supplementary)]
    cons = build_consensus(bam, ZERO_POS - 60, ZERO_POS + 60)
    ref_reads, alt_reads, other = [], [], []
    for r in recs:
        base = None
        for ri, rp in r.get_aligned_pairs(with_seq=False):
            if rp == ZERO_POS and ri is not None:
                base = r.query_sequence[ri]
                break
        if base is None:
            continue
        if base == REF:
            ref_reads.append(r)
        elif base == ALT:
            alt_reads.append(r)
        else:
            other.append(r)
    res = {"label": label, "alt_n": len(alt_reads), "ref_n": len(ref_reads), "other_n": len(other)}
    # background NM over ref reads and MQ
    ref_nms = [r.get_tag("NM") if r.has_tag("NM") else None for r in ref_reads]
    ref_nms = [n for n in ref_nms if n is not None]
    ref_lens = [r.query_length for r in ref_reads]
    res["ref_nm"] = Counter(ref_nms)
    res["ref_nm_median"] = sorted(ref_nms)[len(ref_nms)//2] if ref_nms else None
    res["ref_read_len"] = Counter(ref_lens).most_common()
    res["ref_mapq_median"] = sorted(r.mapping_quality for r in ref_reads)[len(ref_reads)//2] if ref_reads else None
    # per-alt-read full detail
    reads_at_site = [r for r in recs if r.reference_name == CHROM]
    qnames = {r.query_name for r in alt_reads}
    mate_mapqs = {}
    for r in reads_at_site:
        if r.query_name in qnames:
            pass
    alt_detail = []
    for r in alt_reads:
        d = {"strand": "-" if r.is_reverse else "+", "mapq": r.mapping_quality,
             "read_len": r.query_length, "cigar": r.cigarstring,
             "nm_tag": r.get_tag("NM") if r.has_tag("NM") else None,
             "start": r.reference_start + 1, "end": r.reference_end,
             "softclip5": r.query_alignment_start, "softclip3": r.query_length - (r.query_alignment_end),
             "mate_pos": r.next_reference_start + 1, "mq_scores": None,
             "mismatch_positions_vs_ref": [],
             "mismatch_bases_all_read": None}
        # all mismatches in this read across the fetched window
        pairs = r.get_aligned_pairs(with_seq=False)
        mms = read_mismatches(r, cons)
        d["mismatch_positions_vs_ref"] = mms
        alt_detail.append(d)
    res["alt_detail"] = alt_detail
    # mate mapq via mate lookup in window (mates may fall outside; skip if far)
    all_rec = list(bam.fetch(CHROM, ZERO_POS - 2000, ZERO_POS + 2000))
    by_name = {}
    for r in all_rec:
        if r.is_secondary or r.is_supplementary:
            continue
        by_name.setdefault(r.query_name, []).append(r)
    mates = []
    for r in alt_reads:
        group = by_name.get(r.query_name, [])
        for m in group:
            if m is not r and (m.is_read2 != r.is_read2 or m.reference_start != r.reference_start):
                mates.append({"qname": r.query_name, "mate_mapq": m.mapping_quality,
                              "mate_pos": m.reference_start + 1, "mate_strand": "-" if m.is_reverse else "+"})
    res["alt_mates"] = mates
    # reference sequence context +/-10 around locus
    res["refseq_ctx"] = bam.header.references and None
    return res

# get reference base context via a tiny region pileup using header ref names only
def context_from_pileup(bam):
    # infer local sequence from the consensus of high-MQ ref reads (no fasta access)
    cols = {}
    for r in bam.fetch(CHROM, ZERO_POS - 10, ZERO_POS + 11):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.mapping_quality < 20:
            continue
        for ri, rp in r.get_aligned_pairs(with_seq=False):
            if rp is None or ri is None:
                continue
            cols.setdefault(rp + 1, Counter())[r.query_sequence[ri].upper()] += 1
    out = []
    for rp in range(POS - 10, POS + 11):
        c = cols.get(rp)
        if c:
            out.append((rp, c.most_common(2)))
    return out

res = {}
for bam, label in ((open_tumor(), "tumor"), (open_normal(), "normal")):
    a = analyze(bam, label)
    a.pop("refseq_ctx", None)
    a["local_consensus"] = context_from_pileup(bam)
    res[label] = a

out = json.dumps(res, default=lambda o: dict(o) if isinstance(o, Counter) else str(o), indent=1)
with open(OUT, "w") as f:
    f.write(out)
print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk in ("alt_n", "ref_n", "other_n", "ref_nm", "ref_nm_median", "ref_read_len", "ref_mapq_median", "alt_mates", "alt_detail")} for k, v in res.items()}, default=lambda o: dict(o) if isinstance(o, Counter) else str(o), indent=1))