import sys, os, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr22", 48775459
POS0 = POS1 - 1

def nm(r):
    t = r.get_tag("NM") if r.has_tag("NM") else None
    return t

def profile(bam, label):
    ref_nm, alt_nm = [], []
    ref_bq, alt_bq = [], []
    ref_starts, alt_starts = [], []
    mq_all = []
    for r in bam.fetch(CHROM, POS0, POS1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        if r.mapping_quality < 20:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        # position in read
        pos_in_read = None
        for qp, rp in r.get_aligned_pairs():
            if rp == POS0 and qp is not None:
                pos_in_read = qp
                break
        if pos_in_read is None:
            continue
        base = seq[pos_in_read]
        bq = qual[pos_in_read]
        n = nm(r)
        mq = r.mapping_quality
        mq_all.append(mq)
        if base == "G":
            ref_nm.append(n if n is not None else -1)
            ref_bq.append(bq)
            ref_starts.append(r.reference_start)
        elif base == "C":
            alt_nm.append(n if n is not None else -1)
            alt_bq.append(bq)
            alt_starts.append(r.reference_start)
    out = {
        "label": label,
        "ref_n": len(ref_nm),
        "alt_n": len(alt_nm),
        "ref_nm_dist": {v: ref_nm.count(v) for v in sorted(set(ref_nm))},
        "alt_nm_dist": {v: alt_nm.count(v) for v in sorted(set(alt_nm))},
        "ref_nm_median": st.median(ref_nm) if ref_nm else None,
        "alt_nm_median": st.median(alt_nm) if alt_nm else None,
        "ref_bq_min": min(ref_bq) if ref_bq else None,
        "alt_bq_min": min(alt_bq) if alt_bq else None,
        "mq_min": min(mq_all) if mq_all else None,
        "distinct_alt_starts": len(set(alt_starts)),
    }
    return out

bt = bam_access.open_tumor()
bn = bam_access.open_normal()

res = [profile(bt, "tumor"), profile(bn, "normal")]

# local sequence context from tumor ref reads: consensus around locus
def context(bam, flank=10):
    from collections import Counter
    cols = {p: Counter() for p in range(POS0 - flank, POS0 + flank + 1)}
    for r in bam.fetch(CHROM, POS0 - flank, POS0 + flank + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        if r.mapping_quality < 20:
            continue
        for qp, rp in r.get_aligned_pairs():
            if rp is not None and rp in cols and qp is not None and not r.is_del and not r.is_refskip:
                cols[rp][r.query_sequence[qp]] += 1
    seq = ""
    for p in range(POS0 - flank, POS0 + flank + 1):
        c = cols[p].most_common(1)[0][0]
        seq += c
    return {"window": f"{chrom_str}:{POS1-flank}-{POS1+flank}", "consensus": seq}

chrom_str = CHROM
try:
    res.append(context(bt))
except Exception as e:
    res.append({"context_error": str(e)})

print(json.dumps(res, indent=2))