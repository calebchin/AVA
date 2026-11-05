"""VAR0098 custom probe. Changes vs stock extractor:
- per-read CIGAR, NM, mate-MAPQ (via pysam .mate()) for all primary reads at the locus
- ref-read NM/MQ distributions (contrast with alt)
- shared-mismatch scan: per reference offset around POS, alt-read base vs ref-read
  high-MAPQ consensus -- excess shared mismatches on alt reads = diverged-source
  (paralog/repeat) signature.
Output: probe.json in this directory.
"""
import sys, os, json, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr3", 127619598, "G", "A"
POS0 = POS - 1
W = 50


def aligned_base_map(read, window=W):
    d = {}
    ref = read.reference_start
    q = 0
    for (op, ln) in read.cigartuples or ():
        if op in (0, 7, 8):
            for k in range(ln):
                p = ref + k
                if abs(p - POS0) <= window:
                    d[p] = read.query_sequence[q + k]
            ref += ln; q += ln
        elif op in (1, 4):
            q += ln
        elif op in (2, 3):
            ref += ln
        else:
            q += ln; ref += ln
    return d


def probe(label, opener):
    bf = opener()
    reads = []
    for r in bf.fetch(CHROM, POS0 - 2, POS0 + 3):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped or r.is_qcfail:
            continue
        ab = aligned_base_map(r, window=0)
        if POS0 not in ab:
            continue
        qidx = None
        refpos = r.get_reference_positions(full_length=True)
        for i, p in enumerate(refpos):
            if p == POS0:
                qidx = i
                break
        if qidx is None:
            continue
        mq_mate = None
        try:
            m = bf.mate(r)
            if m is not None:
                mq_mate = m.mapping_quality
        except (ValueError, KeyError):
            pass
        reads.append(dict(
            name=r.query_name, start=r.reference_start, cigar=r.cigarstring,
            mapq=r.mapping_quality, rev=r.is_reverse, base=ab[POS0],
            bq=r.query_qualities[qidx],
            nm=r.get_tag("NM") if r.has_tag("NM") else None,
            paired=r.is_paired, mate_start=r.next_reference_start,
            mate_mapq=mq_mate, proper=r.is_proper_pair, rlen=r.query_length,
            rseq=aligned_base_map(r, window=W),
        ))
    refR = [r for r in reads if r["base"] == REF]
    altR = [r for r in reads if r["base"] == ALT]
    otherR = [r for r in reads if r["base"] not in (REF, ALT)]
    cons = collections.defaultdict(collections.Counter)
    for r in refR:
        if r["mapq"] < 40:
            continue
        for p, b in r["rseq"].items():
            cons[p][b] += 1
    refbase = {p: (c.most_common(1)[0][0] if c else None) for p, c in cons.items()}
    scan = {}
    for p in sorted(refbase):
        if refbase[p] is None or abs(p - POS0) > W:
            continue
        nref = sum(1 for r in refR if r["mapq"] >= 40 and p in r["rseq"])
        mref = sum(1 for r in refR if r["mapq"] >= 40 and p in r["rseq"] and r["rseq"][p] != refbase[p])
        nalt = sum(1 for r in altR if r["mapq"] >= 20 and p in r["rseq"])
        malt = sum(1 for r in altR if r["mapq"] >= 20 and p in r["rseq"] and r["rseq"][p] != refbase[p])
        if nref >= 5 and nalt >= 3:
            scan[p] = {"ref_base": refbase[p], "n_ref": nref, "mm_ref": mref,
                       "n_alt": nalt, "mm_alt": malt}
    listing = [{k: v for k, v in r.items() if k != "rseq"} for r in sorted(reads, key=lambda x: (x["base"] != ALT, -x["mapq"]))]
    summary = dict(
        n=len(reads), n_ref=len(refR), n_alt=len(altR), n_other=len(otherR),
        nm_ref_hist={str(k): v for k, v in sorted(collections.Counter(r["nm"] for r in refR).items(), key=lambda x: (x[0] is None, x[0]))},
        nm_alt_hist={str(k): v for k, v in sorted(collections.Counter(r["nm"] for r in altR).items(), key=lambda x: (x[0] is None, x[0]))},
        mq_ref_hist={str(k): v for k, v in sorted(collections.Counter(r["mapq"] for r in refR).items())},
        mq_alt_hist={str(k): v for k, v in sorted(collections.Counter(r["mapq"] for r in altR).items())},
        mq_alt_hist_non0={str(k): v for k, v in sorted(collections.Counter(r["mapq"] for r in altR if r["mapq"] > 0).items())},
        mate_mapq_alt={str(k): v for k, v in sorted(collections.Counter(r["mate_mapq"] for r in altR).items(), key=lambda x: (x[0] is None, x[0]))},
        mate_mapq_ref={str(k): v for k, v in sorted(collections.Counter(r["mate_mapq"] for r in refR).items(), key=lambda x: (x[0] is None, x[0]))},
        rlen_alt={str(k): v for k, v in sorted(collections.Counter(r["rlen"] for r in altR).items())},
        rlen_ref={str(k): v for k, v in sorted(collections.Counter(r["rlen"] for r in refR).items())},
        alt_strands=dict(collections.Counter("-" if r["rev"] else "+" for r in altR)),
    )
    bf.close()
    return {"sample": label, "summary": summary, "scan": {str(p): v for p, v in scan.items()}, "reads": listing}


def main():
    result = {lab: probe(lab, opener) for lab, opener in (("tumor", open_tumor), ("normal", open_normal))}
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "probe.json"), "w") as f:
        json.dump(result, f, indent=1)
    print("wrote probe.json")


if __name__ == "__main__":
    main()