"""probe4: per-read mismatch list for tumor+normal alt reads, vs ref consensus built
from tumor ref reads with MAPQ>=40 (tumor) — includes BQ of each mismatched base and of
the matching reference-base observations at that offset for comparison.
Also: Fisher test for alt vs ref NM>=1 among tumor reads, and MAPQ Mann-Whitney-ish stat.
"""
import sys, os, json, collections, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr3", 127619598, "G", "A"
POS0 = POS - 1
W = 50


def aligned_base_map(read, window=W):
    """refpos0 -> (base, bq)"""
    d = {}
    ref = read.reference_start
    q = 0
    for (op, ln) in read.cigartuples or ():
        if op in (0, 7, 8):
            for k in range(ln):
                p = ref + k
                if abs(p - POS0) <= window:
                    d[p] = (read.query_sequence[q + k], read.query_qualities[q + k])
            ref += ln; q += ln
        elif op in (1, 4):
            q += ln
        elif op in (2, 3):
            ref += ln
        else:
            q += ln; ref += ln
    return d


def fetch(label, opener):
    bf = opener()
    reads = []
    for r in bf.fetch(CHROM, POS0 - 2, POS0 + 3):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped or r.is_qcfail:
            continue
        ab0 = aligned_base_map(r, window=0)
        if POS0 not in ab0:
            continue
        reads.append(dict(name=r.query_name, start=r.reference_start,
                          mapq=r.mapping_quality, rev=r.is_reverse, base=ab0[POS0][0],
                          bq0=ab0[POS0][1],
                          nm=r.get_tag("NM") if r.has_tag("NM") else None,
                          cigar=r.cigarstring, rlen=r.query_length,
                          rseq=aligned_base_map(r, window=W)))
    bf.close()
    return reads


def fisher(a, b, c, d):
    """two-sided Fisher for [[a,b],[c,d]] via hypergeometric tail (exact, small n)."""
    n = a + b + c + d
    if n == 0:
        return None
    k = a + c
    r1 = a + b

    def logcomb(x):
        return math.lgamma(x + 1) - math.lgamma(math.floor(x * 0) + 1) if False else sum(math.log(x - i + 1) for i in range(1, int(x) + 1)) - sum(math.log(i) for i in range(1, int(x0) + 1))

    def comb(x, y):
        return math.comb(int(x), int(y))
    def p(k_, r_, n_):
        return comb(r_, k_) * comb(n_ - r_, k_) / comb(n_, k_)
    pv = p(a + c, r1, n)
    lo = (a + c) - min((a + c), (n - r1))
    total = 0.0
    for aa in range(max(0, (a + c) - (n - r1)), min(r1, (a + c)) + 1):
        pr = comb(r1, aa) * comb(n - r1, (a + c) - aa) / comb(n, a + c)
        if pr <= min(pv, 1.0) + 1e-12:
            total += pr
    return min(1.0, total)


def main():
    tum = fetch("tumor", open_tumor)
    nor = fetch("normal", open_normal)
    refbase = collections.defaultdict(collections.Counter)
    for r in tum:
        if r["base"] == REF and r["mapq"] >= 40:
            for p, (b, q) in r["rseq"].items():
                refbase[p][b] += 1
    RB = {p: (c.most_common(1)[0][0] if c else None) for p, c in refbase.items()}
    out = {}
    for lab, reads in (("tumor", tum), ("normal", nor)):
        mmreport = []
        for r in reads:
            if r["base"] != ALT:
                continue
            mms = [(p - POS0, b, q, RB[p]) for p, (b, q) in r["rseq"].items()
                   if RB.get(p) and b != RB[p]]
            mmreport.append(dict(start=r["start"], mapq=r["mapq"], nm=r["nm"], cigar=r["cigar"],
                                 bq_var=r["bq0"], mismatches=mms))
        out[lab] = mmreport
        print(f"### {lab}: {len(mmreport)} alt reads")
        for m in mmreport:
            print(f"  start={m['start']} mq={m['mapq']} nm={m['nm']} bq_var={m['bq_var']} "
                  f"mm(off,altbase,bq,refc)={m['mismatches']}")
        # mismatch offset aggregation for alt reads
        offcnt = collections.Counter()
        bqsum = collections.defaultdict(list)
        for m in mmreport:
            for off, b, q, rb in m["mismatches"]:
                offcnt[off] += 1
                bqsum[off].append((b, q))
        print("  offset aggregation (alt reads):")
        for off, c in sorted(offcnt.items()):
            print(f"   {off:+d}: {c}x  bases={bqsum[off]}")
    # stats
    a = sum(1 for r in tum if r["base"] == ALT and r["nm"] >= 1)
    b = sum(1 for r in tum if r["base"] == ALT and r["nm"] == 0)
    c = sum(1 for r in tum if r["base"] == REF and r["nm"] >= 1)
    dd = sum(1 for r in tum if r["base"] == REF and r["nm"] == 0)
    print(f"tumor NM>=1: alt {a}/{a+b}, ref {c}/{c+dd}, Fisher p={fisher(a, b, c, dd)}")
    alt_mq = [r["mapq"] for r in tum if r["base"] == ALT]
    ref_mq = [r["mapq"] for r in tum if r["base"] == REF]
    print(f"tumor MQ alt n={len(alt_mq)} ge40: {sum(1 for x in alt_mq if x >= 40)}; ref n={len(ref_mq)} ge40: {sum(1 for x in ref_mq if x >= 40)}")
    # normal alt reads vs tumor pattern
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "mismatch_detail.json"), "w") as f:
        json.dump(out, f, indent=1)


if __name__ == "__main__":
    main()