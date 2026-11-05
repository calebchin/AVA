#!/usr/bin/env python
"""VAR0019 custom follow-up extractor (copied from shared extract_pileup_features.py).

Changes vs. shared script (analysis-only additions, same read access pattern):
  1. Window pileup (pos +/- FLANK) to build a per-column pseudo-consensus
     (majority base among BQ>=20 reads), then for each ALT read list every
     position where the read disagrees with that consensus -> detects a shared
     neighboring-mismatch signature (mis-mapped paralog / tiled artifact).
  2. Read lengths for alt and ref reads, so alt_readend_dist can be judged
     relative to expected (~uniform position -> mean dist ~ read_len/4).
  3. REF-read baselines: NM distribution, end_dist distribution, MQ breakdown,
     so alt features can be compared to what ordinary reads at this locus look
     like (e.g. is NM>=1 common for ref reads too?).
  4. Alt reads only: consensus-mismatch positions flagged if within +/-10bp of
     the variant (contiguous-block signature) and simple mate info
     (mate unmapped / mate on another chromosome) for the MQ0 alt reads.
"""
import argparse, json, os, sys, statistics as st
from collections import Counter
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

FLANK = 60


def softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


def window_report(bam, chrom, pos1, ref, alt):
    pos0 = pos1 - 1
    win0, win1 = pos0 - FLANK, pos0 + FLANK + 1
    # pass 1: consensus per column from all primary, non-dup reads, BQ>=20
    cols = {}
    for col in bam.pileup(chrom, win0, win1, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        counts = Counter()
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            if aln.query_qualities is not None and aln.query_qualities[qp] < 20:
                continue
            counts[aln.query_sequence[qp].upper()] += 1
        if counts:
            base, n = counts.most_common(1)[0]
            cols[col.reference_pos] = dict(cons=base, n=n, counts=dict(counts))
    # pass 2: reads carrying variant base at pos0
    alt_reads, ref_reads = [], []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qp].upper()
            bq = int(aln.query_qualities[qp]) if aln.query_qualities is not None else None
            if base not in (ref, alt):
                continue
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            # walk the aligned template to map every consensus disagreement
            mismatches = []
            for qr, rp in aln.get_aligned_pairs(matches_only=True):
                if not (win0 <= rp <= win0 + 2 * FLANK):
                    continue
                rb = aln.query_sequence[qr].upper()
                cc = cols.get(rp)
                if cc is None:
                    continue
                # consensus only meaningful if column is well covered
                if cc["n"] < 5:
                    continue
                if rb != cc["cons"] and rp != pos0:
                    cbq = aln.query_qualities[qr] if aln.query_qualities is not None else 0
                    if cbq >= 20:
                        mismatches.append(dict(rel=rp - pos0, read_base=rb,
                                               consensus_base=cc["cons"], bq=cbq))
            rec = dict(base=base, bq=bq, mapq=int(aln.mapping_quality),
                       is_rev=aln.is_reverse, nm=nm, read_len=aln.query_length,
                       end_dist=min(qp, (aln.query_length or 1) - 1 - qp),
                       ref_start=int(aln.reference_start), softclip=softclip_len(aln),
                       consensus_mismatches=mismatches,
                       mate_unmapped=bool(aln.mate_is_unmapped),
                       mate_other_chrom=bool(aln.next_reference_id != aln.reference_id
                                             and aln.next_reference_id >= 0))
            (alt_reads if base == alt else ref_reads).append(rec)

    def close_block(mism):
        near = [m for m in mism if abs(m["rel"]) <= 10]
        return near

    out = dict(
        alt_n=len(alt_reads), ref_n=len(ref_reads),
        alt_read_len=agg([r["read_len"] for r in alt_reads]),
        ref_read_len=agg([r["read_len"] for r in ref_reads]),
        ref_nm=agg([r["nm"] for r in ref_reads]),
        ref_nm_ge1=sum(1 for r in ref_reads if (r["nm"] or 0) >= 1),
        ref_nm_ge2=sum(1 for r in ref_reads if (r["nm"] or 0) >= 2),
        ref_end_dist=agg([r["end_dist"] for r in ref_reads]),
        ref_within_30bp_of_end=sum(1 for r in ref_reads if r["end_dist"] <= 30),
        ref_mapq0=sum(1 for r in ref_reads if r["mapq"] == 0),
        ref_mapq_lt20=sum(1 for r in ref_reads if r["mapq"] < 20),
        alt_mapq0=sum(1 for r in alt_reads if r["mapq"] == 0),
        alt_mism_ge1=sum(1 for r in alt_reads if len(r["consensus_mismatches"]) >= 1),
        alt_mism_near10_ge1=sum(1 for r in alt_reads if len(close_block(r["consensus_mismatches"])) >= 1),
        alt_reads_detail=[
            dict(mapq=r["mapq"], bq=r["bq"], strand=("-" if r["is_rev"] else "+"),
                 nm=r["nm"], read_len=r["read_len"], end_dist=r["end_dist"],
                 ref_start=r["ref_start"], mate_unmapped=r["mate_unmapped"],
                 mate_other_chrom=r["mate_other_chrom"],
                 mism=[m["rel"] for m in r["consensus_mismatches"]])
            for r in alt_reads],
        ref_mapq_hist=dict(Counter(r["mapq"] for r in ref_reads)),
        alt_mapq_hist=dict(Counter(r["mapq"] for r in alt_reads)),
    )
    # per-column alt sightings (any non-consensus base with count>=2) within window
    odd_cols = []
    for rp in sorted(cols):
        c = cols[ rp]
        for b, n in c["counts"].items():
            if b != c["cons"] and n >= 3 and abs(rp - pos0) > 0:
                odd_cols.append(dict(rel=rp - pos0, base=b, count=n, col_depth=c["n"]))
    out["window_other_variantish_columns"] = odd_cols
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
    report["tumor_window"] = window_report(bt, a.chrom, a.pos, a.ref.upper(), a.alt.upper())
    bt.close()
    bn = bam_access.open_normal()
    report["normal_window"] = window_report(bn, a.chrom, a.pos, a.ref.upper(), a.alt.upper())
    bn.close()
    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)
    for tag in ("tumor_window", "normal_window"):
        w = report[tag]
        print(f"# {tag}: alt_n={w['alt_n']} ref_n={w['ref_n']} "
              f"alt_read_len={w['alt_read_len']['median']} ref_read_len={w['ref_read_len']['median']} "
              f"refNM(med)={w['ref_nm']['median']} refNM>=1={w['ref_nm_ge1']} refend<=30={w['ref_within_30bp_of_end']}/{w['ref_n']} "
              f"refMQ0={w['ref_mapq0']} altMQ0={w['alt_mapq0']} altMism>=1={w['alt_mism_ge1']} altMismNear10>=1={w['alt_mism_near10_ge1']}")
        print(f"#   alt_mapq_hist={w['alt_mapq_hist']} ref_mapq_hist={w['ref_mapq_hist']}")
        print(f"#   odd_cols={w['window_other_variantish_columns'][:10]}")
        for r in w["alt_reads_detail"]:
            print(f"#   altread mapq={r['mapq']} bq={r['bq']} strand={r['strand']} nm={r['nm']} "
                  f"len={r['read_len']} end=${r['end_dist']} misms={r['mism']} mate_unmapped={r['mate_unmapped']} mate_other_chrom={r['mate_other_chrom']}")


if __name__ == "__main__":
    main()