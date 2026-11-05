#!/usr/bin/env python
"""VAR0115 extended read-level extractor (modified copy of the shared script).

Derived from scripts/extract_pileup_features.py, restructured to use a single
bam.fetch() over a +/-60bp window (single remote stream).
Additions beyond the shared script (all read-level, no annotations):
  * local consensus sequence context +/-6bp around the locus (complexity check)
  * indel presence within +/-10bp of the locus (indel-adjacent artifact check)
  * per-read local mismatch burden in a +/-20bp window (excluding the locus base)
    for alt reads and ref reads -> local misalignment signature
  * whether the alt base falls in the first/last 2 bases of the read
  * read1/read2 and mate-insert-distance for alt reads
"""
import argparse, json, os, sys, statistics as st
from collections import Counter
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access


def softclip_len(a):
    if a.cigartuples is None:
        return 0
    return sum(l for op, l in a.cigartuples if op == 4)


def profile(bam, chrom, pos1, ref, alt):
    pos0 = pos1 - 1
    ref = ref.upper(); alt = alt.upper()
    reads = list(bam.fetch(chrom, max(pos0 - 120, 0), pos0 + 120))
    # per-position base counts within +/-6bp for local context
    ctx_bases = {d: [] for d in range(-6, 7)}
    indel_counts = {}
    prim = []
    for a in reads:
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        if a.is_unmapped or a.query_sequence is None:
            continue
        try:
            refseq = a.get_reference_sequence().upper()
        except Exception:
            continue
        if a.cigartuples is None:
            continue
        rp = a.reference_start
        qi = 0
        cig = a.cigartuples
        pairs = []  # (refpos, qidx)
        for op, l in cig:
            if op in (0, 7, 8):
                for i in range(l):
                    pairs.append((rp + i, qi + i))
                rp += l; qi += l
            elif op == 1:
                qi += l
            elif op == 2 or op == 3:
                if op == 2:
                    for i in range(l):
                        d = (rp + i) - pos0
                        if -10 <= d <= 10:
                            indel_counts[d] = indel_counts.get(d, 0) + 1
                    indel_counts["D_anchor_%d" % ((rp - pos0))] = indel_counts.get("D_anchor_%d" % (rp - pos0), 0) + 1
                rp += l
            elif op == 4:
                qi += l
            else:
                pass
        qpos = None
        for t, q in pairs:
            if t == pos0:
                qpos = q
                break
        # context bases
        for t, q in pairs:
            d = t - pos0
            if -6 <= d <= 6 and 0 <= q < len(a.query_sequence):
                ctx_bases[d].append(a.query_sequence[q].upper())
        mm20 = 0
        if qpos is not None:
            for t, q in pairs:
                if t == pos0:
                    continue
                if -20 <= t - pos0 <= 20 and t < len(refseq) and q < len(a.query_sequence):
                    rb = refseq[t]
                    qb = a.query_sequence[q].upper()
                    if rb in "ACGT" and qb != rb:
                        mm20 += 1
        # indel flag near locus from cigar
        ind_near = 0
        cur = a.reference_start
        for op, l in cig:
            if op == 1 and -10 <= cur - pos0 <= 10:
                ind_near += 1
            if op == 2 and any(-10 <= (cur + i) - pos0 <= 10 for i in range(l)):
                ind_near += 1
            if op in (0, 7, 8, 2):
                cur += l
        qlen = a.query_length or len(a.query_sequence)
        prim.append(dict(
            base=(a.query_sequence[qpos].upper() if qpos is not None else None),
            bq=(int(a.query_qualities[qpos]) if (qpos is not None and a.query_qualities is not None) else None),
            mapq=int(a.mapping_quality), is_rev=bool(a.is_reverse),
            edist=(min(qpos, qlen - 1 - qpos) if qpos is not None else None),
            read_len=qlen, qpos=qpos,
            nm=(int(a.get_tag("NM")) if a.has_tag("NM") else None),
            softclip=softclip_len(a), proper=bool(a.is_proper_pair),
            ref_start=int(a.reference_start),
            mate_start=(int(a.next_reference_start) if (a.is_paired and a.next_reference_start > 0) else None),
            is_read1=(bool(a.is_read1) if a.is_paired else None),
            is_read2=(bool(a.is_read2) if a.is_paired else None),
            mm20=mm20, ind20=ind_near))

    alt_r = [r for r in prim if r["base"] == alt]
    ref_r = [r for r in prim if r["base"] == ref]
    oth_r = [r for r in prim if r["base"] not in (ref, alt) and r["base"] is not None and r["qpos"] is not None]

    def agg(v):
        v = [x for x in v if x is not None]
        if not v:
            return dict(n=0, mean=None, median=None, min=None, max=None)
        return dict(n=len(v), mean=round(float(st.mean(v)), 3), median=round(float(st.median(v)), 3),
                    min=float(min(v)), max=float(max(v)))

    ctx = []
    for d in range(-6, 7):
        cnt = Counter(ctx_bases[d])
        ctx.append(dict(off=d, cons=(cnt.most_common(1)[0][0] if cnt else None), depth=len(ctx_bases[d])))
    indels = {k: v for k, v in indel_counts.items() if not k.startswith("D_anchor")}

    out = dict(
        primary_depth=sum(1 for r in prim if r["qpos"] is not None),
        ref=len(ref_r), alt=len(alt_r), other=len(oth_r),
        alt_strand_fwd=sum(1 for r in alt_r if not r["is_rev"]),
        alt_strand_rev=sum(1 for r in alt_r if r["is_rev"]),
        alt_read1=sum(1 for r in alt_r if r["is_read1"] is True),
        alt_read2=sum(1 for r in alt_r if r["is_read2"] is True),
        alt_in_first_or_last2bp=sum(1 for r in alt_r if r["qpos"] is not None and
                                    (r["qpos"] <= 1 or (r["read_len"] - r["qpos"]) <= 2)),
        alt_bq=agg([r["bq"] for r in alt_r]), ref_bq=agg([r["bq"] for r in ref_r]),
        alt_mq=agg([r["mapq"] for r in alt_r]), ref_mq=agg([r["mapq"] for r in ref_r]),
        alt_mm20=agg([r["mm20"] for r in alt_r]), ref_mm20=agg([r["mm20"] for r in ref_r]),
        alt_mm20_gt0=sum(1 for r in alt_r if r["mm20"] > 0),
        ref_mm20_gt0=sum(1 for r in ref_r if r["mm20"] > 0),
        alt_ind20_reads=sum(1 for r in alt_r if r["ind20"] > 0),
        ref_ind20_reads=sum(1 for r in ref_r if r["ind20"] > 0),
        alt_mate_dist=agg([(r["mate_start"] - r["ref_start"]) if r["mate_start"] is not None else None for r in alt_r]),
        alt_no_mate=sum(1 for r in alt_r if r["mate_start"] is None),
        other_base_breakdown=dict(Counter(r["base"] for r in oth_r)),
        local_context=ctx, pileup_indels_nearby=indels,
        ref_mq_hist=dict(Counter(r["mapq"] // 10 * 10 for r in ref_r)),
        alt_table=[dict(strand="-" if r["is_rev"] else "+", bq=r["bq"], mq=r["mapq"], edist=r["edist"],
                        read_len=r["read_len"], nm=r["nm"], softclip=r["softclip"], start=r["ref_start"],
                        mm20=r["mm20"], ind20=r["ind20"], read1=r["is_read1"],
                        mate_shift=(None if r["mate_start"] is None else r["mate_start"] - r["ref_start"]))
                   for r in alt_r[:200]],
    )
    return out, prim


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()
    report = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}", ref=a.ref.upper(),
                  alt=a.alt.upper(), note="extended read-level view (modified extractor copy, single fetch)")
    for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        try:
            bam = opener()
        except Exception as e:
            report[name] = dict(error=f"open failed: {e}")
            continue
        try:
            s, prim = profile(bam, a.chrom, a.pos, a.ref, a.alt)
        except Exception as e:
            s = dict(error=f"profile failed: {e!r}")
            prim = []
        try:
            bam.close()
        except Exception:
            pass
        report[name] = s
        report[name + "_mm20_hist"] = dict(Counter(r["mm20"] for r in prim))
    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)
    for tag, s in (("TUMOR ", report["tumor"]), ("NORMAL", report["normal"])):
        if "error" in s:
            print(tag, "ERROR", s); continue
        print(f"{tag} depth={s['primary_depth']} ref={s['ref']} alt={s['alt']} other={s['other']} "
              f"strand={s['alt_strand_fwd']}/{s['alt_strand_rev']} read1={s['alt_read1']} read2={s['alt_read2']} "
              f"first/last2bp={s['alt_in_first_or_last2bp']} altMQmed={s['alt_mq']['median']} refMQmed={s['ref_mq']['median']} "
              f"altBQmed={s['alt_bq']['median']} altMM20med={s['alt_mm20']['median']} altMM20>0={s['alt_mm20_gt0']} "
              f"refMM20>0={s['ref_mm20_gt0']} altIND20reads={s['alt_ind20_reads']} refIND20reads={s['ref_ind20_reads']} "
              f"mateShift={s['alt_mate_dist']} otherBases={s['other_base_breakdown']}")
        print(tag, "context:", "".join((c["cons"] or "?") for c in s["local_context"]))
        print(tag, "indels_nearby:", s["pileup_indels_nearby"])
        print(tag, "refMQ_hist:", s["ref_mq_hist"])
    print(f"full: {a.out}")


if __name__ == "__main__":
    main()