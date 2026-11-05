#!/usr/bin/env python
"""Second custom deep-dive for VAR0328: subpopulation / error-baseline analysis."""
import sys, collections, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr8", 137228505, "C", "T"
POS0 = POS1 - 1


def norm_pairs(aln):
    return [(b, a) for a, b in aln.get_aligned_pairs(matches_only=True)]


def describe(aln, qpos):
    qlen = aln.query_length or len(aln.query_sequence)
    nm = aln.get_tag("NM") if aln.has_tag("NM") else None
    bq = aln.query_qualities[qpos] if aln.query_qualities is not None else None
    return dict(qname=aln.query_name, rd=int(aln.flag & 0xC0), strand="-" if aln.is_reverse else "+",
                read_len=qlen, qpos=qpos, end_dist=min(qpos, qlen - 1 - qpos), bq=int(bq) if bq is not None else None,
                mapq=aln.mapping_quality, nm=nm, start=int(aln.reference_start),
                tile_laneflowcell=(aln.query_name.split(":")[:4]))


def sample(bam, tag):
    reads = [r for r in bam.fetch(CHROM, POS0 - 400, POS0 + 400)]
    spans = []
    for r in reads:
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail or r.is_unmapped:
            continue
        try:
            pairs = norm_pairs(r)
        except Exception:
            continue
        for rp, qp in pairs:
            if rp == POS0:
                spans.append((r, qp, r.query_sequence[qp].upper()))
                break
    lens = [r.query_length or len(r.query_sequence) for r, _, _ in spans]
    nms = [r.get_tag("NM") for r, _, _ in spans if r.has_tag("NM")]
    rdp = collections.Counter(int(r.flag & 0xC0) >> 6 for r, _, _ in spans)  # 1=R1,2=R2
    strands = collections.Counter("-" if r.is_reverse else "+" for r, _, _ in spans)
    len_hist = collections.Counter(l >= 100 for l in lens)
    nonref = [(r, qp, b) for r, qp, b in spans if b != REF]
    nonref_detail = [dict(describe(r, qp) | {"obs": b}) for r, qp, b in nonref]
    # short-vs-long error rate among spanning reads
    short = [i for i, (r, _, b) in enumerate(spans) if (r.query_length or 0) < 70]
    res = dict(
        n_span=len(spans),
        len_lt100=len_hist[False], len_ge100=len_hist[True],
        read_len_range=(min(lens), max(lens)),
        strand_counts=dict(strands), r1_r2={str(k): v for k, v in rdp.items()},
        nm_hist={str(k): v for k, v in collections.Counter(nms).items()},
        median_nm=len(nms) and sorted(nms)[len(nms) // 2],
        nonref_count=len(nonref), nonref_detail=nonref_detail,
    )
    return res


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    t = sample(bt, "tumor"); n = sample(bn, "normal")
    bt.close(); bn.close()
    print(json.dumps(t, indent=2))
    print("--- normal ---")
    print(json.dumps(n, indent=2))


if __name__ == "__main__":
    main()