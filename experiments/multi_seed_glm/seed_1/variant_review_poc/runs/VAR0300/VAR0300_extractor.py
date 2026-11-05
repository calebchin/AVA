#!/usr/bin/env python
"""VAR0300 modified extractor (copy of extract_pileup_features.py).

Added features beyond the shared script (all computed from the alignment files
only):
  - exact query index + read length for alt reads, and a BQ profile
    (qpos +/- 5) to reveal a tail/quality-cliff effect;
  - read query name + mate position + cigar (fragment overlap vs distinct molecules,
    indel proximity);
  - windowed pileup (pos-60..pos+60): per-position count of reads calling 'A',
    reads with BQ<20, and del/skip -> is this a locally noisy stretch of reference?
No verdict code; evidence only.
"""
import argparse, json, sys, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

WINDOW = 60


def profile(bam, chrom, pos1, ref, alt):
    pos0 = pos1 - 1
    ref = ref.upper(); alt = alt.upper()

    rows, detail = [], []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            qpos = pr.query_position
            seq = aln.query_sequence or ""
            quals = aln.query_qualities
            base = seq[qpos].upper() if (qpos is not None and seq) else None
            rows.append(dict(
                base=base, is_rev=bool(aln.is_reverse), mapq=int(aln.mapping_quality),
                qpos=qpos, qlen=len(seq),
                bq=(int(quals[qpos]) if qpos is not None and quals is not None else None),
                ref_start=int(aln.reference_start),
                nm=(int(aln.get_tag("NM")) if aln.has_tag("NM") else None),
                del_skip=(qpos is None)))
            if base == alt and qpos is not None and quals is not None:
                lo, hi = max(0, qpos - 5), min(len(seq), qpos + 6)
                min_indel_dist = None
                if aln.cigartuples:
                    cum = 0
                    for op, l in aln.cigartuples:
                        if op in (1, 2):
                            d = abs(cum - qpos)
                            if min_indel_dist is None or d < min_indel_dist:
                                min_indel_dist = d
                        if op in (0, 1, 2, 7, 8):
                            cum += l
                detail.append(dict(
                    qname=aln.query_name, is_rev=bool(aln.is_reverse),
                    mapq=int(aln.mapping_quality), qpos=qpos, qlen=len(seq),
                    bq=int(quals[qpos]),
                    bq_profile=[int(q) for q in quals[lo:hi]],
                    nm=(int(aln.get_tag("NM")) if aln.has_tag("NM") else None),
                    min_indel_dist=min_indel_dist, cigar=aln.cigarstring,
                    ref_start=int(aln.reference_start),
                    mate_ref=int(aln.next_reference_start)))

    prim = [r for r in rows if not r["del_skip"]]
    alt_r = [r for r in prim if r["base"] == alt]
    ref_r = [r for r in prim if r["base"] == ref]

    win = []
    last_aln = None
    for col in bam.pileup(chrom, pos0 - WINDOW, pos0 + WINDOW + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000, min_base_quality=0,
                          ignore_overlaps=False):
        rp = col.reference_pos
        if rp < pos0 - WINDOW or rp > pos0 + WINDOW:
            continue
        nb = na = nlow = ndel = 0
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            last_aln = aln
            nb += 1
            if pr.is_del or pr.is_refskip:
                ndel += 1
                continue
            seq = aln.query_sequence or ""
            quals = aln.query_qualities
            qp = pr.query_position
            if qp is None or not seq:
                continue
            if seq[qp].upper() == "A":
                na += 1
            if quals is not None and int(quals[qp]) < 20:
                nlow += 1
        win.append(dict(pos=rp + 1, n=nb, otherA=na, lowQ=nlow, delSkip=ndel))

    ref_bqs = [r["bq"] for r in ref_r if r["bq"] is not None]
    ref_nms = [r["nm"] for r in ref_r if r["nm"] is not None]
    s = dict(depth=len(prim), ref=len(ref_r), alt=len(alt_r),
             alt_strand=dict(rev=sum(1 for r in alt_r if r["is_rev"]),
                             fwd=sum(1 for r in alt_r if not r["is_rev"])),
             alt_qpos=[r["qpos"] for r in alt_r],
             alt_qlen=[r["qlen"] for r in alt_r],
             alt_bq=[r["bq"] for r in alt_r],
             alt_qnames=[r for r in alt_r],
             ref_bq_median=(st.median(ref_bqs) if ref_bqs else None),
             ref_bq_lt20=sum(1 for r in ref_r if r["bq"] is not None and r["bq"] < 20),
             ref_nm_median=(st.median(ref_nms) if ref_nms else None),
             alt_detail=detail)
    # window stats relative to the site
    site_w = [w for w in win if w["pos"] == pos1]
    s["window_site"] = site_w[0] if site_w else None
    s["window_n_positions"] = len(win)
    s["window_positions_otherA_gt0"] = [w for w in win if w["otherA"] > 0]
    s["window_max_otherA"] = max((w["otherA"] for w in win), default=None)
    s["window_max_lowQ"] = max((w["lowQ"] for w in win), default=None)
    s["window_mean_lowQ_frac"] = (round(sum(w["lowQ"] / w["n"] for w in win if w["n"]) / len(win), 4)
                                  if win else None)
    return s


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()

    bt = bam_access.open_tumor()
    t = profile(bt, a.chrom, a.pos, a.ref, a.alt); bt.close()
    bn = bam_access.open_normal()
    n = profile(bn, a.chrom, a.pos, a.ref, a.alt); bn.close()

    rep = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}",
               ref=a.ref.upper(), alt=a.alt.upper(),
               tumor=t, normal=n, window=WINDOW)
    with open(a.out, "w") as fh:
        json.dump(rep, fh, indent=2, default=str)
    print(json.dumps({k: v for k, v in rep.items() if k in
                      ("variant_id", "locus", "ref", "alt", "window")},
                     indent=2, default=str))


if __name__ == "__main__":
    main()