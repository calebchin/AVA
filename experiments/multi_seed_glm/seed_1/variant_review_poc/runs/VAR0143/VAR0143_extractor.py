#!/usr/bin/env python
"""Modified extractor for VAR0143 (my copy).

Changes vs the shared script (extract_pileup_features.py):
  1. Adds a +/-30bp neighboring-context scan: per-column majority-base profile built
     from primary reads with BQ>=25, and for each alt read a count of deviations
     (mismatches) it carries in that window -> distinguishes generally noisy reads
     from clean reads carrying the alt base.
  2. Reports per-alt-read query position (qpos), read length, and mate information
     (mate start / proper pair) to check read-pair overlap artifact.
  3. Reports nearby indel / CIGAR-event burden (I/D/N ops) within +/-30bp for alt
     vs ref reads.
  4. Reports the number of alt reads whose qpos sits within 30bp of the read end
     measured with the raw query length, plus the raw base-call context string
     (5bp around the locus) per alt read to look for homopolymer context.
All data comes only from the two alignment files via bam_access. No labels.
"""
import argparse, json, os, sys, statistics as st
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
import pysam

FLANK = 30


def softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def cigar_events_in_window(aln, pos0, half):
    """Count I/D/N/S events whose reference position falls in [pos0-half, pos0+half]."""
    ivs = []
    reflen = 0
    rpos = aln.reference_start
    for op, l in (aln.cigartuples or []):
        if op in (0, 7, 8, 2, 3):  # M/=/X/D/N consume reference
            ivs.append((rpos, rpos + l, op if op != 0 else None, l))
            rpos += l
        elif op == 1:  # I
            ivs.append((rpos, rpos, 1, l))
    lo, hi = pos0 - half, pos0 + half
    ins = sum(l for s, e, op, l in ivs if op == 1 and lo <= s <= hi)
    dele = sum(l for s, e, op, l in ivs if op == 2 and lo <= s <= hi)
    nskip = sum(l for s, e, op, l in ivs if op == 3 and lo <= s <= hi)
    return dict(ins=ins, dele=dele, nskip=nskip)


def fetch_reads(bam, chrom, pos1, half=FLANK):
    pos0 = pos1 - 1
    reads = []
    for aln in bam.fetch(chrom, max(0, pos0 - half), pos0 + half + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        if aln.query_sequence is None:
            continue
        reads.append(aln)
    return reads


def build_majority(reads, chrom, pos1, half=FLANK):
    pos0 = pos1 - 1
    cols = {}
    for aln in reads:
        q = aln.query_qualities
        if q is None:
            continue
        for qp, rp in aln.get_aligned_pairs(matches_only=True):
            if rp is None or qp is None or not (pos0 - half <= rp <= pos0 + half):
                continue
            if qp >= len(q) or q[qp] < 25:
                continue
            b = aln.query_sequence[qp].upper()
            cols.setdefault(rp, Counter())[b] += 1
    maj = {rp: c.most_common(1)[0][0] for rp, c in cols.items() if sum(c.values()) >= 10}
    return maj


def profile(reads, chrom, pos1, ref, alt, half=FLANK):
    pos0 = pos1 - 1
    ref = ref.upper(); alt = alt.upper()
    maj = build_majority(reads, chrom, pos1, half)
    at_site = []
    for aln in reads:
        qpos = None
        pairs = aln.get_aligned_pairs(matches_only=True)
        for qp, rp in pairs:
            if rp == pos0:
                qpos = qp
                break
        base = bq = None
        if qpos is not None:
            base = aln.query_sequence[qpos].upper()
            if aln.query_qualities is not None:
                bq = int(aln.query_qualities[qpos])
        at_site.append(dict(aln=aln, qpos=qpos, base=base, bq=bq,
                            is_rev=bool(aln.is_reverse)))
    ref_r = [r for r in at_site if r["base"] == ref]
    alt_r = [r for r in at_site if r["base"] == alt]
    oth_r = [r for r in at_site if r["base"] not in (ref, alt) and r["base"] is not None]

    # per-alt-read context features
    alt_detail = []
    for r in alt_r:
        aln = r["aln"]
        q = aln.query_qualities
        mism = []
        for qp, rp in aln.get_aligned_pairs(matches_only=True):
            if rp in maj and qp is not None and rp != pos0:
                b = aln.query_sequence[qp].upper()
                bb = int(q[qp]) if q is not None else 0
                if b != maj[rp] and bb >= 20:
                    mism.append((rp, b, maj[rp], bb))
        ev = cigar_events_in_window(aln, pos0, half)
        qlen = aln.query_length or len(aln.query_sequence)
        qpos = r["qpos"]
        ctx = ""
        if qpos is not None:
            s = max(0, qpos - 2)
            ctx = aln.query_sequence[s:qpos + 3].upper()
        alt_detail.append(dict(
            strand=("-" if aln.is_reverse else "+"), bq=r["bq"],
            mapq=int(aln.mapping_quality), ref_start=int(aln.reference_start),
            read_len=qlen, qpos=qpos,
            dist_to_read_end=min(qpos, qlen - 1 - qpos) if qpos is not None else None,
            nm=(int(aln.get_tag("NM")) if aln.has_tag("NM") else None),
            softclip=softclip_len(aln),
            window_mism_bq20=len(mism),
            window_mism_list=[f"{rp}{a}>{b}(BQ{q_})" for rp, a, b, q_ in mism[:10]],
            indel_events=ev,
            tlen=int(aln.template_length),
            mate_start=(int(aln.next_reference_start) if aln.next_reference_start is not None else None),
            ctx=ctx,
            end_is_alt_side=(qpos is not None and (qlen - 1 - qpos) < qpos)))

    ref_detail_mism = []
    for r in ref_r:
        aln = r["aln"]
        q = aln.query_qualities
        n = 0
        for qp, rp in aln.get_aligned_pairs(matches_only=True):
            if rp in maj and rp != pos0 and q is not None and qp is not None and qp < len(q):
                b = aln.query_sequence[qp].upper()
                if b != maj[rp] and q[qp] >= 20:
                    n += 1
        ref_detail_mism.append(n)

    def med(v):
        v = [x for x in v if x is not None]
        return round(float(st.median(v)), 3) if v else None

    out = dict(
        primary_depth=len(ref_r) + len(alt_r) + len(oth_r),
        ref_count=len(ref_r), alt_count=len(alt_r), other_count=len(oth_r),
        alt_fwd=sum(1 for r in alt_r if not r["is_rev"]),
        alt_rev=sum(1 for r in alt_r if r["is_rev"]),
        ref_fwd=sum(1 for r in ref_r if not r["is_rev"]),
        ref_rev=sum(1 for r in ref_r if r["is_rev"]),
        other_detail=[dict(base=r["base"], bq=r["bq"], strand="-" if r["is_rev"] else "+",
                           mapq=int(r["aln"].mapping_quality),
                           ref_start=int(r["aln"].reference_start)) for r in oth_r],
        alt_window_mismatch_bq20_median=med([d["window_mism_bq20"] for d in alt_detail]),
        ref_window_mismatch_bq20_median=med(ref_detail_mism),
        ref_window_mismatch_bq20_mean=round(float(st.mean(ref_detail_mism)), 3) if ref_detail_mism else None,
        alt_read_position_stats=dict(
            qpos_list=[d["qpos"] for d in alt_detail],
            read_len_list=[d["read_len"] for d in alt_detail]),
        majority_ctx_10bp={rp: maj.get(rp) for rp in range(pos0 - 5, pos0 + 6)},
        alt_reads=alt_detail,
    )
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()

    report = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}",
                  ref=a.ref.upper(), alt=a.alt.upper(), flank=FLANK)
    bt = bam_access.open_tumor()
    report["tumor"] = profile(fetch_reads(bt, a.chrom, a.pos), a.chrom, a.pos, a.ref, a.alt)
    bt.close()
    bn = bam_access.open_normal()
    report["normal"] = profile(fetch_reads(bn, a.chrom, a.pos), a.chrom, a.pos, a.ref, a.alt)
    bn.close()
    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)

    t = report["tumor"]
    print(f"TUMOR  depth={t['primary_depth']} ref={t['ref_count']} alt={t['alt_count']} other={t['other_count']} "
          f"strand(f/r)={t['alt_fwd']}/{t['alt_rev']}")
    print(f"  alt window-mismatch(BQ>=20) median={t['alt_window_mismatch_bq20_median']}  "
          f"ref median={t['ref_window_mismatch_bq20_median']} mean={t['ref_window_mismatch_bq20_mean']}")
    print(f"  majority ctx +/-5bp: {''.join(str(t['majority_ctx_10bp'][rp]) for rp in sorted(t['majority_ctx_10bp']))}")
    for d in t["alt_reads"]:
        print(f"  ALT {d['strand']} BQ={d['bq']} MQ={d['mapq']} qpos={d['qpos']}/{d['read_len']} "
              f"end_dist={d['dist_to_read_end']} NM={d['nm']} sc={d['softclip']} "
              f"win_mism={d['window_mism_bq20']} indel={d['indel_events']} TLEN={d['tlen']} "
              f"mate={d['mate_start']} ctx={d['ctx']} start={d['ref_start']}")
        if d["window_mism_list"]:
            print(f"       mismatches: {d['window_mism_list']}")
    print(f"  other-base reads: {t['other_detail']}")
    n = report["normal"]
    print(f"NORMAL depth={n['primary_depth']} ref={n['ref_count']} alt={n['alt_count']} other={n['other_count']}")


if __name__ == "__main__":
    main()