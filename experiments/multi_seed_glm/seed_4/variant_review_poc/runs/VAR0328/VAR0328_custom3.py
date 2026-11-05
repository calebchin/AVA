#!/usr/bin/env python
"""Third custom deep-dive: profile EVERY non-ref event in a +/-60bp window (tumor+normal),
with read class (R1/R2, strand, length, NM, end_dist, BQ), so the 3 alt reads can be
compared against the local error background / other C>T events."""
import sys, collections, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr8", 137228505, "C", "T"
POS0 = POS1 - 1
WIN = 120


def norm_pairs(aln):
    return [(b, a) for a, b in aln.get_aligned_pairs(matches_only=True)]


def describe(aln, qpos, rpos, b):
    qlen = aln.query_length or len(aln.query_sequence)
    nm = aln.get_tag("NM") if aln.has_tag("NM") else None
    bq = aln.query_qualities[qpos] if aln.query_qualities is not None else None
    return dict(off=rpos - POS0, obs=b, rd=(1 if (aln.flag & 0x40) else 2 if (aln.flag & 0x80) else 0),
                strand="-" if aln.is_reverse else "+", read_len=qlen, qpos=qpos,
                end_dist=min(qpos, qlen - 1 - qpos), bq=int(bq) if bq is not None else None,
                mapq=aln.mapping_quality, nm=nm)


def sample(bam):
    reads = [r for r in bam.fetch(CHROM, POS0 - WIN, POS0 + WIN)]
    posc = collections.defaultdict(collections.Counter)
    for r in reads:
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail or r.is_unmapped:
            continue
        try:
            pairs = norm_pairs(r)
        except Exception:
            continue
        for rp, qp in pairs:
            if POS0 - WIN <= rp <= POS0 + WIN:
                posc[rp][r.query_sequence[qp].upper()] += 1
    cons = {}
    for rp, c in posc.items():
        b, n = c.most_common(1)[0]
        if n / sum(c.values()) >= 0.8:
            cons[rp] = b
    events = []
    per_class_err = collections.Counter()
    per_class_cov = collections.Counter()
    for r in reads:
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail or r.is_unmapped:
            continue
        try:
            pairs = norm_pairs(r)
        except Exception:
            continue
        qs = r.query_sequence
        for rp, qp in pairs:
            if rp not in cons or abs(rp - POS0) > WIN:
                continue
            short = (r.query_length or 150) < 70
            rd = 1 if (r.flag & 0x40) else (2 if (r.flag & 0x80) else 0)
            per_class_cov[(rd, short)] += 1
            b = qs[qp].upper()
            if b != cons[rp]:
                events.append(describe(r, qp, rp, b))
                per_class_err[(rd, short)] += 1
    return dict(events=sorted(events, key=lambda e: e["off"]),
                per_class_cov={f"{k[0]}_short={k[1]}": v for k, v in sorted(per_class_cov.items())},
                per_class_err={f"{k[0]}_short={k[1]}": v for k, v in sorted(per_class_err.items())})


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    t = sample(bt); n = sample(bn)
    bt.close(); bn.close()
    print("== TUMOR ==")
    print("per-class covered bases:", t["per_class_cov"])
    print("per-class error count :", t["per_class_err"])
    print(f"n events: {len(t['events'])}")
    print(json.dumps(t["events"], indent=1))
    print("== NORMAL ==")
    print("per-class covered bases:", n["per_class_cov"])
    print("per-class error count :", n["per_class_err"])
    print(f"n events: {len(n['events'])}")
    print(json.dumps(n["events"], indent=1))


if __name__ == "__main__":
    main()