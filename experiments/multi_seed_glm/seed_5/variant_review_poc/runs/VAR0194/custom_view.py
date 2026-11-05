"""Custom read-level view for VAR0194 chr6:152157933 G>T (v2, no external ref).

Modified-copy additions vs shared extractor:
  - builds a local consensus over a +/-40bp window from high-MQ primary reads
    (majority base per reference position) and lists every mismatch of every
    read against that consensus: position, ref/consensus base, read base, BQ
  - noise profile: mismatches on REF-supporting reads only (the background),
    hotspots, substitution spectrum with BQ distribution
  - the single ALT read's full mismatch list, cigar, strand, placement
  - distinct fragment-start check among all reads incl. mate coordinates
"""
import sys
import json
import statistics
from collections import Counter, defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS, REF, ALT = "chr6", 152157933, "G", "T"  # 1-based
WIN = 40


def analyze(bf, label):
    reads = [r for r in bf.fetch(CHROM, POS - 1 - WIN, POS + WIN)
             if not r.is_secondary and not r.is_supplementary and not r.is_duplicate and not r.is_unmapped]
    # covering set
    cov = [r for r in reads if r.reference_start < POS and r.reference_end is not None and r.reference_end > POS - 1]
    # consensus from high-MQ reads over window
    pile = defaultdict(Counter)
    for r in reads:
        if r.mapping_quality < 20:
            continue
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if POS - 1 - WIN <= rp < POS + WIN:
                pile[rp][r.query_sequence[qp].upper()] += 1
    consensus = {}
    for rp, c in pile.items():
        consensus[rp] = c.most_common(1)[0][0]
    cons_at_pos = consensus.get(POS - 1)

    alt_reads, ref_reads = [], []
    for r in cov:
        b = None
        bq = None
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp == POS - 1:
                b = r.query_sequence[qp].upper()
                bq = r.query_qualities[qp]
        if b is None:
            continue
        (alt_reads if b == ALT else ref_reads).append((r, b, bq))

    def mism(r):
        out = []
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp in consensus:
                cb = consensus[rp]
                qq = r.query_sequence[qp].upper()
                if qq != cb:
                    out.append((rp, cb, qq, r.query_qualities[qp]))
        return out

    def pair_detail(t):
        r, b, bq = t
        return {
            "qname": r.query_name,
            "strand": "-" if r.is_reverse else "+",
            "mapq": r.mapping_quality,
            "start": r.reference_start + 1,
            "end": r.reference_end,
            "tlen": r.template_length,
            "mate_start": (r.next_reference_start + 1) if r.next_reference_id >= 0 else None,
            "base_here": b,
            "bq_here": bq,
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "cigar": r.cigarstring,
            "mismatches": [{"pos1": p + 1, "cons": cb, "read": q, "bq": bq_} for p, cb, q, bq_ in mism(r)],
        }

    # background mismatch spectrum on ref reads
    subs = Counter()
    sub_bq = defaultdict(list)
    hot = Counter()
    nms = []
    for r, b, bq in ref_reads:
        nms.append(len(mism(r)))
        for p, cb, q, bq_ in mism(r):
            subs[f"{cb}>{q}"] += 1
            sub_bq[f"{cb}>{q}"].append(bq_)
            hot[p] += 1
    # consensus depth at pos
    return {
        "label": label,
        "window_reads": len(reads),
        "covering_reads": len(cov),
        "consensus_at_pos": cons_at_pos,
        "consensus_depth_at_pos": pile.get(POS - 1, {}).most_common(),
        "alt_detail": [pair_detail(t) for t in alt_reads],
        "ref_nm_median": statistics.median(nms) if nms else None,
        "ref_nm_max": max(nms) if nms else None,
        "ref_subst_spectrum": {k: {"n": v, "bq_median": (statistics.median(sub_bq[k]) if sub_bq[k] else None)}
                               for k, v in sorted(subs.items(), key=lambda kv: -kv[1])},
        "hotspots_ge3": [{"pos1": p + 1, "n": n} for p, n in sorted(hot.items()) if n >= 3],
        "fragment_starts_alt": sorted({t[0].reference_start + 1 for t in alt_reads}),
        "fragment_starts_ref": sorted({t[0].reference_start + 1 for t in ref_reads})[:20],
    }


def main():
    out = {"variant": f"{CHROM}:{POS} {REF}>{ALT}", "window": f"+/-{WIN}bp"}
    for opener, label in ((open_tumor, "tumor"), (open_normal, "normal")):
        bf = opener()
        out[label] = analyze(bf, label)
    print(json.dumps(out, indent=1, default=str))
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0194/custom_view.json", "w") as f:
        json.dump(out, f, indent=1, default=str)


if __name__ == "__main__":
    main()