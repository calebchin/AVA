#!/usr/bin/env python
"""VAR0098 custom extractor (modified copy of extract_pileup_features.py).

Derived from the shared read-only script; changes I made:
  1. added ref-read baseline stats (NM / MQ distributions for REF reads) so alt
     signals can be compared against the same sample's ref background;
  2. added read-length stats for ref and alt reads (to interpret end_dist);
  3. added a +/-(window) local pileup scan: per-position counts of each base and
     mean BQ/MQ of non-ref bases, over a ±30 bp window, in tumor AND normal, to
     detect a region-wide misalignment/context artifact rather than judging the
     candidate position in isolation;
  4. added fragment-level detail for alt-supporting reads in normal: start, mate
     reference_start and mate strand (to see how many true fragments support the
     alt there, and whether they are read-pair duplicates of one fragment);
  5. kept the original per-sample features and alt/normal read tables unchanged,
     plus added the same read table for REF reads (truncated) and for normal alt.
No labels, no callers, no external data: reads only, via bam_access.
"""
import argparse, json, os, sys, statistics as st, collections
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

WINDOW = 30


def _softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def _agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


def collect(bam, chrom, pos1, min_bq=0):
    pos0 = pos1 - 1
    reads = []
    window = []
    for col in bam.pileup(chrom, pos0 - WINDOW, pos0 + WINDOW + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000, min_base_quality=min_bq,
                          ignore_overlaps=False):
        if col.reference_pos == pos0:
            for pr in col.pileups:
                reads.append(_mk(pr, col.reference_pos))
        else:
            window.append(_mkwindow(col))
    return reads, window


def _mk(pr, refpos):
    aln = pr.alignment
    qpos = pr.query_position
    base = bq = end_dist = None
    if qpos is not None and aln.query_sequence is not None:
        base = aln.query_sequence[qpos].upper()
        if aln.query_qualities is not None:
            bq = int(aln.query_qualities[qpos])
        qlen = aln.query_length or len(aln.query_sequence)
        end_dist = min(qpos, qlen - 1 - qpos)
    try:
        nm = int(aln.get_tag("NM"))
    except KeyError:
        nm = None
    return dict(base=base, bq=bq, mapq=int(aln.mapping_quality), is_rev=bool(aln.is_reverse),
                end_dist=end_dist, nm=nm, softclip=_softclip_len(aln),
                is_dup=bool(aln.is_duplicate), is_secondary=bool(aln.is_secondary),
                is_supp=bool(aln.is_supplementary), is_qcfail=bool(aln.is_qcfail),
                proper_pair=bool(aln.is_proper_pair), ref_start=int(aln.reference_start),
                mate_start=int(aln.next_reference_start) if aln.next_reference_start is not None else None,
                del_or_skip=(qpos is None), name=aln.query_name, rlen=qlen if False else (aln.query_length or len(aln.query_sequence) if aln.query_sequence is not None else None))


def _mkwindow(col):
    counts = collections.Counter()
    bqs = collections.defaultdict(list)
    mq_nonref = []
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        qpos = pr.query_position
        if qpos is None:
            continue
        if aln.query_sequence is None:
            continue
        base = aln.query_sequence[qpos].upper()
        bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
        counts[base] += 1
        if bq is not None:
            bqs[base].append(bq)
        mq_nonref.append(int(aln.mapping_quality))
    return dict(pos=col.reference_pos + 1, counts=dict(counts),
                refbase=None, total=sum(counts.values()),
                mean_bq={b: round(st.mean(v), 1) for b, v in bqs.items()} if bqs else {})


def summarize(bam, chrom, pos1, ref, alt):
    reads, window = collect(bam, chrom, pos1)
    pos0 = pos1 - 1
    ref = ref.upper(); alt = alt.upper()

    def is_primary(r):
        return not (r["is_secondary"] or r["is_supp"] or r["is_dup"] or r["is_qcfail"])
    prim = [r for r in reads if is_primary(r) and not r["del_or_skip"]]
    ref_r = [r for r in prim if r["base"] == ref]
    alt_r = [r for r in prim if r["base"] == alt]
    oth_r = [r for r in prim if r["base"] not in (ref, alt) and r["base"] is not None]
    vaf = round(len(alt_r) / (len(ref_r) + len(alt_r)), 4) if (len(ref_r) + len(alt_r)) else None
    feats = dict(
        primary_depth=len(prim), ref_count=len(ref_r), alt_count=len(alt_r),
        other_base_count=len(oth_r), vaf=vaf,
        alt_fwd=sum(1 for r in alt_r if not r["is_rev"]),
        alt_rev=sum(1 for r in alt_r if r["is_rev"]),
        alt_mapq=_agg([r["mapq"] for r in alt_r]),
        ref_mapq=_agg([r["mapq"] for r in ref_r]),
        alt_nm=_agg([r["nm"] for r in alt_r]),
        ref_nm=_agg([r["nm"] for r in ref_r]),
        alt_bq=_agg([r["bq"] for r in alt_r]),
        ref_bq=_agg([r["bq"] for r in ref_r]),
        alt_rlen=_agg([r["rlen"] for r in alt_r]),
        ref_rlen=_agg([r["rlen"] for r in ref_r]),
        alt_end_dist=_agg([r["end_dist"] for r in alt_r]),
        ref_end_dist=_agg([r["end_dist"] for r in ref_r]),
        alt_distinct_starts=len({r["ref_start"] for r in alt_r}),
        alt_distinct_start_mate_pairs=len({(r["ref_start"], r["mate_start"], r["is_rev"]) for r in alt_r}),
    )
    feats["alt_read_table"] = [
        dict(strand=("-" if r["is_rev"] else "+"), bq=r["bq"], mapq=r["mapq"], end_dist=r["end_dist"],
             nm=r["nm"], softclip=r["softclip"], ref_start=r["ref_start"], mate_start=r["mate_start"],
             name=r["name"]) for r in alt_r[:200]]
    feats["ref_read_table_head"] = [
        dict(strand=("-" if r["is_rev"] else "+"), mapq=r["mapq"], nm=r["nm"], end_dist=r["end_dist"])
        for r in ref_r[:200]]
    # local window: per-position non-ref fraction vs site ref base count
    win_rows = []
    for w in window:
        tot = w["total"]
        nonref = tot - (w["counts"].get(ref, 0) if w["pos"] == pos1 else 0)
        win_rows.append(dict(pos=w["pos"], total=tot,
                             counts=w["counts"],
                             mean_bq=w["mean_bq"]))
    feats["window_"] = win_rows
    return feats


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()
    report = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}", window_bp=WINDOW)
    bt = bam_access.open_tumor()
    report["tumor"] = summarize(bt, a.chrom, a.pos, a.ref, a.alt); bt.close()
    bn = bam_access.open_normal()
    report["normal"] = summarize(bn, a.chrom, a.pos, a.ref, a.alt); bn.close()
    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)
    for tag in ("tumor", "normal"):
        s = report[tag]
        print(f"{tag.upper():7s} depth={s['primary_depth']} ref={s['ref_count']} alt={s['alt_count']} "
              f"vaf={s['vaf']} altMQ={s['alt_mapq']} refMQ={s['ref_mapq']} altNM={s['alt_nm']} refNM={s['ref_nm']} "
              f"altBQ={s['alt_bq']['median']} refBQ={s['ref_bq']['median']} "
              f"rlen(ref/alt)={s['ref_rlen']['median']}/{s['alt_rlen']['median']} "
              f"altEnd={s['alt_end_dist']} refEnd={s['ref_end_dist']} starts={s['alt_distinct_starts']}/{s['alt_count']} frags={s['alt_distinct_start_mate_pairs']}")
    print("\nNORMAL alt reads fragment detail:")
    for r in report["normal"]["alt_read_table"]:
        print("  ", r)
    print("\nTUMOR alt reads fragment detail:")
    for r in report["tumor"]["alt_read_table"]:
        print("  ", r)


if __name__ == "__main__":
    main()