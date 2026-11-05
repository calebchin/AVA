"""probe5: full-read mismatch lists (entire read extent, not +-50 window) for:
- every tumor & normal alt read
- all normal ref reads with NM>=1 (background error context)
Also fragment-overlap check for tumor alt reads (same-start pairs), and
normal ref reads carrying the divergent markers found in tumor alt reads
(offs -30,-26,+22,+40 -> absolute positions).
"""
import sys, os, json, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr3", 127619598, "G", "A"
POS0 = POS - 1
SPAN = 200


def aligned_base_map_full(read):
    d = {}
    ref = read.reference_start
    q = 0
    for (op, ln) in read.cigartuples or ():
        if op in (0, 7, 8):
            for k in range(ln):
                d[ref + k] = (read.query_sequence[q + k], read.query_qualities[q + k])
            ref += ln; q += ln
        elif op in (1, 4):
            q += ln
        elif op in (2, 3):
            ref += ln
        else:
            q += ln; ref += ln
    return d


def fetch(opener):
    bf = opener()
    reads = []
    for r in bf.fetch(CHROM, POS0 - 5, POS0 + 6):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped or r.is_qcfail:
            continue
        m = aligned_base_map_full(r)
        if POS0 not in m:
            continue
        reads.append(dict(name=r.query_name, start=r.reference_start, mapq=r.mapping_quality,
                          rev=r.is_reverse, base=m[POS0][0], bq=m[POS0][1],
                          nm=r.get_tag("NM") if r.has_tag("NM") else None,
                          cigar=r.cigarstring, rlen=r.query_length,
                          mate_start=r.next_reference_start, rseq=m,
                          span=(min(m), max(m))))
    bf.close()
    return reads


def main():
    tum = fetch(open_tumor)
    nor = fetch(open_normal)
    # consensus from ALL ref reads, tumor+normal, MQ>=40
    cons = collections.defaultdict(collections.Counter)
    for reads in (tum, nor):
        for r in reads:
            if r["base"] == REF and r["mapq"] >= 40:
                for p, (b, q) in r["rseq"].items():
                    cons[p][b] += 1
    RB = {p: c.most_common(1)[0][0] for p, c in cons.items()}
    print("consensus span:", min(RB), max(RB), "n offsets:", len(RB))
    out = {}
    for lab, reads in (("tumor", tum), ("normal", nor)):
        print(f"### {lab}")
        for r in sorted(reads, key=lambda x: (x["base"] != ALT, -x["mapq"])):
            if r["base"] == ALT:
                mms = [(p - POS0, b, q) for p, (b, q) in sorted(r["rseq"].items()) if RB.get(p) and b != RB[p]]
                print(f" ALT start={r['start']} mapq={r['mapq']} nm={r['nm']} cq={r['cigar']} "
                      f"bq={r['bq']} mmoff={mms} name={r['name'][:20]} matestart={r['mate_start']}")
        # background: ref reads with NM>=1
        cnt = 0
        for r in reads:
            if r["base"] == REF and r["nm"] is not None and r["nm"] >= 1:
                mms = [(p - POS0, b, q) for p, (b, q) in sorted(r["rseq"].items()) if RB.get(p) and b != RB[p]]
                if cnt < 30:
                    print(f" ref-NM>=1 start={r['start']} mq={r['mq']} nm={r['nm']} mmoff={mms}")
                cnt += 1
        print(f"  ... {cnt} ref reads with NM>=1 total")
        # marker base counts at the divergent offsets among REF reads (both samples)
        for off in (-30, -26, -25, 22, 40):
            ap = POS0 + off
            n = sum(1 for r in reads if r["base"] == REF and ap in r["rseq"])
            c = sum(1 for r in reads if r["base"] == REF and RB.get(ap) and r["rseq"].get(ap, ("",))[0] != RB[ap])
            print(f"  ref reads covering off{off:+d} (pos ap={ap}): n={n} mismatch_to_consensus={c} cons={RB.get(ap)}")
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "probe5.out.json"), "w") as f:
        json.dump({"RB": {str(p): b for p, b in sorted(RB.items())}}, f)


if __name__ == "__main__":
    main()