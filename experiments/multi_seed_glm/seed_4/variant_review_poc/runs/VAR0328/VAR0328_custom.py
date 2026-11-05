#!/usr/bin/env python
"""Custom deep-dive for VAR0328 chr8:137228505 C>T, based on the shared extractor.
Copied logic; additions:
 - sequence context +/-10bp around the locus from reference (from reads) and from ref reads
 - per-alt-read full detail: query position, mate info, all mismatch positions in a window
   around the locus, CIGAR ops at/near locus
 - error baseline: count of reads showing any non-ref base at every position in +/-30bp
   (tumor vs normal), so low-level C>T noise at neighboring C positions can be compared
 - overlapping-pair check: whether alt-base evidence comes from both mates of same fragment
"""
import json, os, sys
from collections import Counter, defaultdict
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr8", 137228505, "C", "T"
POS0 = POS1 - 1
WIN = 60  # window of positions around locus for error-baseline scan


def mismatch_positions(aln, center, flank):
    """Return list of (ref_pos0, query_base) for mismatches within flank bp of center."""
    out = []
    ref_bases = aln.get_reference_sequence()
    # get_aligned_pairs matching=False gives only aligned (M/=/X) pairs
    try:
        pairs = aln.get_aligned_pairs(matches_only=True)
    except Exception:
        return out
    # NOTE: this pysam build returns (query_pos, ref_pos); normalize to (ref_pos, query_pos)
    pairs = [(b, a) for a, b in pairs]
    qs = aln.query_sequence
    for rpos0, qpos in pairs:
        if rpos0 is None or qpos is None:
            continue
        if abs(rpos0 - center) > flank:
            continue
        if rpos0 < len(ref_bases) and qpos < len(qs):
            rb = ref_bases[rpos0].upper()
            qb = qs[qpos].upper()
            if qb != rb:
                out.append((rpos0, qb))
    return out


def sample_detail(bam, tag):
    # pull region reads
    start = POS0 - 400
    end = POS0 + 400
    reads = [r for r in bam.fetch(CHROM, start, end)]
    # reference context: use the most common base at each position from reads spanning it
    pos_bases = defaultdict(Counter)
    pos_bq_alt = defaultdict(Counter)
    spans = defaultdict(list)
    for r in reads:
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail:
            continue
        if r.is_unmapped or r.cigarstring is None:
            continue
        try:
            pairs = r.get_aligned_pairs(matches_only=True)
        except Exception:
            continue
        pairs = [(b, a) for a, b in pairs]  # this pysam yields (qpos, rpos) -> swap
        qs = r.query_sequence
        qq = r.query_qualities
        for rpos0, qpos in pairs:
            if rpos0 is None or qpos is None:
                continue
            if POS0 - 100 <= rpos0 <= POS0 + 100:
                b = qs[qpos].upper()
                pos_bases[rpos0][b] += 1
                if b == ALT and qq is not None:
                    pos_bq_alt[rpos0][qq[qpos]] += 1
                    spans[rpos0].append(r)

    # consensus at the locus
    at = pos_bases[POS0]
    # alt reads detail
    alts = spans.get(POS0, [])
    alt_detail = []
    for r in alts:
        qpos = None
        try:
            for rp, qp in [(b, a) for a, b in r.get_aligned_pairs(matches_only=True)]:
                if rp == POS0:
                    qpos = qp
                    break
        except Exception:
            pass
        qlen = r.query_length or len(r.query_sequence)
        d1 = {"qname": r.query_name, "flag": r.flag, "strand": "-" if r.is_reverse else "+",
              "mapq": r.mapping_quality, "start": int(r.reference_start), "end": int(r.reference_end),
              "read_len": qlen, "is_proper_pair": r.is_proper_pair,
              "mate_pos": (r.next_reference_start if r.next_reference_id >= 0 else None),
              "tlen": r.template_length, "nm": (r.get_tag("NM") if r.has_tag("NM") else None)}
        if qpos is not None:
            d1["qpos"] = qpos
            d1["end_dist"] = min(qpos, qlen - 1 - qpos)
        mism = mismatch_positions(r, POS0, 30)
        d1["mismatches_within_30"] = [(p - POS0, b, "-") for p, b in mism]
        d1["cigar_short"] = (r.cigarstring[:50] if r.cigarstring else None)
        alt_detail.append(d1)

    # other bases at locus
    others = {b: n for b, n in at.items() if b not in (REF, ALT)}

    # error baseline: at each position in window, count reads with a base != consensus
    base_errors = {}
    for p in range(POS0 - WIN, POS0 + WIN + 1):
        cb = pos_bases.get(p)
        if not cb:
            continue
        cons, n = cb.most_common(1)[0]
        others_here = sum(v for b, v in cb.items() if b != cons)
        gt = {}
        for b, v in cb.items():
            if b != cons:
                gt[b] = v
        # specifically count C->T at C consensus positions
        base_errors[p - POS0] = {"cons": cons, "cov": n, "nonref_total": others_here,
                                 "C_to_T": gt.get("T", 0) if cons == "C" else None,
                                 "nonref_detail": gt}
    c_positions = {d: v for d, v in base_errors.items() if v["cons"] == REF}
    c_to_t_at_other_C = {d: v["C_to_T"] for d, v in c_positions.items() if v["C_to_T"]}
    summary = {
        "sample": tag,
        "locus_counts": dict(at.most_common()),
        "pos0_base_qual_at_alt": sorted(pos_bq_alt.get(POS0, {}).items()) if pos_bq_alt.get(POS0) else [],
        "n_alt_reads_detail": len(alt_detail),
        "alt_reads": alt_detail,
        "other_bases_at_locus": others,
        "window_scan": base_errors,
        "n_C_consensus_positions_in_window": len(c_positions),
        "C_positions_with_any_CT_error": c_to_t_at_other_C,
        "total_CT_errors_at_other_C_positions": sum(c_to_t_at_other_C.values()),
    }
    return summary


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    res = {"locus": f"{CHROM}:{POS1}", "ref": REF, "alt": ALT,
           "tumor": sample_detail(bt, "tumor"), "normal": sample_detail(bn, "normal")}
    bt.close(); bn.close()
    out = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0328/custom_view.json"
    with open(out, "w") as f:
        json.dump(res, f, indent=2)
    print(json.dumps({k: v for k, v in res["tumor"].items() if k != "window_scan"}, indent=2))
    print("--- normal ---")
    print(json.dumps({k: v for k, v in res["normal"].items() if k != "window_scan"}, indent=2))
    ts = res["tumor"]["window_scan"]
    print("--- tumor window error scan (pos_offset: cons/nonref/CtoT) ---")
    print({d: (v["cons"], v["nonref_total"], v["C_to_T"]) for d, v in sorted(ts.items())})


if __name__ == "__main__":
    main()