"""Extra read-level features for VAR0130 chr22:33944676 C>A.
Custom companion to extract_pileup_features.py (run from my own dir).
Adds: per-fragment pairing / overlap of alt reads, MD-tag mismatch profile of
alt reads near the locus, read-length-relative alt position, local sequence
context, window base-count background, and a tumor-vs-normal likelihood look.
"""
import sys, os, json, math
from collections import Counter, defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr22", 33944676, "C", "A"
POS0 = POS - 1

def base_at(r, refpos):
    for p in r.get_aligned_pairs():
        if p[1] == refpos and p[0] is not None:
            return r.query_sequence[p[0]], r.query_qualities[p[0]]
    return None, None

def per_sample(fh):
    res = {}
    reads = [r for r in fh.fetch(CHROM, POS0, POS0 + 1)
             if not (r.is_unmapped or r.is_secondary or r.is_supplementary)]
    span = list(fh.fetch(CHROM, POS0 - 30, POS0 + 31))

    # local consensus context around the site (+-6) from MQ>=30 primary reads
    context = {}
    for off in range(-6, 7):
        rp = POS0 + off
        cnt = Counter()
        for r in span:
            if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate or r.mapping_quality < 30:
                continue
            b, _ = base_at(r, rp)
            if b is not None:
                cnt[b] += 1
        context[off] = dict(cnt)

    alt_reads, ref_reads = [], []
    for r in reads:
        if r.is_duplicate:
            continue
        b, bq = base_at(r, POS0)
        if b is None:
            continue
        qname = r.query_name
        alt = (b == ALT)
        rec = {
            "qname": qname, "r1r2": "r1" if r.is_read1 else ("r2" if r.is_read2 else "single"),
            "strand": "-" if r.is_reverse else "+",
            "start": r.reference_start + 1, "end": r.reference_end,
            "mate_start": (r.next_reference_start + 1) if (r.next_reference_start is not None and r.next_reference_start >= 0) else None,
            "proper_pair": bool(r.is_proper_pair), "mapq": r.mapping_quality,
            "bq": bq, "base": b,
            "end_dist": min(POS0 - r.reference_start, r.reference_end - 1 - POS0),
            "read_len": r.query_length,
            "rel_pos": round((POS0 - r.reference_start) / max(1, r.query_length), 3),
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "md": r.get_tag("MD") if r.has_tag("MD") else None,
            "sa_tags": r.get_tag("SA") if r.has_tag("SA") else None,
            "xcx": r.query_alignment_length,
        }
        (alt_reads if alt else ref_reads).append(rec)

    res["n_alt"] = len(alt_reads)
    res["n_ref"] = len(ref_reads)
    res["alt_reads"] = alt_reads
    starts = sorted({a["start"] for a in alt_reads})
    res["alt_fragment_starts"] = starts
    res["alt_qname_multiplicity"] = {q: sum(1 for a in alt_reads if a["qname"] == q)
                                     for q in sorted({a["qname"] for a in alt_reads})}
    res["alt_r1r2"] = dict(Counter(a["r1r2"] for a in alt_reads))
    res["alt_mate_starts"] = sorted({a["mate_start"] for a in alt_reads if a["mate_start"]})
    res["alt_inferred_fragments"] = len({(a["qname"]) for a in alt_reads})
    res["local_context_6"] = context
    # window background: per offset counts of each base among MQ>=30 primary reads
    win = {}
    for off in range(-30, 31):
        rp = POS0 + off
        cnt = Counter()
        for r in span:
            if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate or r.mapping_quality < 30:
                continue
            b, _ = base_at(r, rp)
            if b is not None:
                cnt[b] += 1
        win[off] = dict(cnt)
    res["window_counts_30"] = win
    return res

def binom_pmf(k, n, p):
    return math.comb(n, k) * p**k * (1 - p)**(n - k) if 0 <= k <= n else 0.0

def main():
    res = {"tumor": per_sample(open_tumor()), "normal": per_sample(open_normal())}
    tA = res["tumor"]["n_alt"]; tN = tA + res["tumor"]["n_ref"]
    nA = res["normal"]["n_alt"]; nN = nA + res["normal"]["n_ref"]
    vaf = tA / max(1, tN)
    res["quick_stats"] = {
        "tumor_alt": tA, "tumor_depth": tN, "tumor_vaf": round(vaf, 4),
        "normal_alt": nA, "normal_depth": nN,
        "p_zero_in_normal_if_somatic_vaf": round((1 - vaf) ** nN, 5),
        "p_normal_gt0_if_somatic_vaf": round(1 - (1 - vaf) ** nN, 5),
        # P(observing >=4 of 66 alt in tumor | germline het VAF 0.5) ~ 0 (sanity)
        # germline-shared check: P(0 alt in normal | true het vaf 0.5) :
        "germline_shared_check_p0_in_normal_at_vaf0.5": round(0.5 ** nN, 12),
    }
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "extra_features.json")
    with open(out, "w") as f:
        json.dump(res, f, indent=1, default=str)
    print(json.dumps(res["quick_stats"], indent=1))
    for s in ("tumor", "normal"):
        print("---", s)
        print("context +-6 :", res[s]["local_context_6"])
        if s == "tumor":
            for a in res[s]["alt_reads"]:
                print("ALT", a["qname"], a["r1r2"], a["strand"], "start", a["start"],
                      "mate", a["mate_start"], "end_dist", a["end_dist"], "rel",
                      a["rel_pos"], "bq", a["bq"], "mapq", a["mapq"],
                      "NM", a["nm"], "MD", a["md"], "SA", a["sa_tags"],
                      "alen", a["xcx"], "len", a["read_len"])
        print("starts:", res[s]["alt_fragment_starts"])

if __name__ == "__main__":
    main()