#!/usr/bin/env python
"""VAR0202 custom view -- copy of extract_pileup_features.py with extra features:
  * ref-read NM background (is alt-read NM anomalous?)
  * per-read full mismatch profile for alt reads (are other mismatched bases present?)
  * side-of-read distance for alt base (3'/5' end bias, not min distance)
  * window pileup context +-30bp: low-BQ mismatch burden near the site, other
    low-level alt alleles among ref reads
  * one-sided distance from alt base to the actual read end
"""
import argparse, json, os, sys, statistics as st
import collections
import pysam
from scipy.stats import fisher_exact
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access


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


def base_profile(bam, chrom, pos1, ref, alt):
    """Full per-read detail at the site, no filtering."""
    pos0 = pos1 - 1
    ref = ref.upper(); alt = alt.upper()
    reads = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = bq = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    bq = int(aln.query_qualities[qpos])
                qlen = aln.query_length or len(aln.query_sequence)
                end_dist_min = min(qpos, qlen - 1 - qpos)
                one_side = ("5'" if (qpos <= qlen - 1 - qpos) or aln.is_reverse == False else "3'")
                # distance to 3' (sequencing) end regardless of strand
                dist_3p = qpos if aln.is_reverse else (qlen - 1 - qpos)
                dist_5p = (qlen - 1 - qpos) if aln.is_reverse else qpos
            else:
                end_dist_min = dist_3p = dist_5p = None
                one_side = None
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            reads.append(dict(base=base, bq=bq, mapq=int(aln.mapping_quality),
                              is_rev=bool(aln.is_reverse), end_dist_min=end_dist_min,
                              dist_3p=dist_3p, dist_5p=dist_5p, nm=nm,
                              softclip=softclip_len(aln),
                              is_dup=bool(aln.is_duplicate),
                              is_secondary=bool(aln.is_secondary),
                              is_supp=bool(aln.is_supplementary),
                              is_qcfail=bool(aln.is_qcfail),
                              ref_start=int(aln.reference_start),
                              del_or_skip=(qpos is None)))
    return reads


def window_context(bam, chrom, pos1, window=30):
    """Per-position base counts and low-BQ mismatch info across the window."""
    pos0 = pos1 - 1
    out = []
    for col in bam.pileup(chrom, max(0, pos0 - window), pos0 + window + 1,
                          truncate=False, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos + 1
        if not (pos0 - window <= col.reference_pos <= pos0 + window):
            continue
        counts = collections.Counter()
        lowbq_mismatch = 0
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qpos].upper()
            q = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else -1
            counts[b] += 1
            if q < 20:
                lowbq_mismatch += 1
        refb = counts.most_common(1)[0][0] if counts else None
        altbases = {b: c for b, c in counts.items() if b != refb}
        out.append(dict(pos=p, depth=sum(counts.values()), counts=dict(counts),
                        nonconsensus=sum(altbases.values()), lowbq_sum=lowbq_mismatch))
    return out


def mismatch_positions(bam, chrom, pos0, ref, alt_reads_meta):
    """For each alt read, report reference-aligned positions of mismatches and the
    base+quality at the variant site from that read."""
    detail = []
    for m in alt_reads_meta:
        detail.append(dict(start=m["ref_start"], strand=("-" if m["is_rev"] else "+"),
                           bq=m["bq"], dist_3p=m["dist_3p"], dist_5p=m["dist_5p"], nm=m["nm"]))
    return detail


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", default="chr19")
    ap.add_argument("--pos", type=int, default=14419592)
    ap.add_argument("--ref", default="G")
    ap.add_argument("--alt", default="T")
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default="VAR0202")
    a = ap.parse_args()
    pos0 = a.pos - 1

    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    report = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}", ref=a.ref.upper(),
                  alt=a.alt.upper())

    for name, bam in (("tumor", bt), ("normal", bn)):
        reads = base_profile(bam, a.chrom, a.pos, a.ref, a.alt)
        prim = [r for r in reads if not (r["is_secondary"] or r["is_supp"] or r["is_dup"] or r["is_qcfail"])
                and r["base"] is not None]
        ref_r = [r for r in prim if r["base"] == a.ref.upper()]
        alt_r = [r for r in prim if r["base"] == a.alt.upper()]
        oth = [r for r in prim if r["base"] not in (a.ref.upper(), a.alt.upper())]
        fwd_alt = sum(1 for r in alt_r if not r["is_rev"])
        # ref NM background
        ref_nm = agg([r["nm"] for r in ref_r])
        # alt reads: distances to 3'/5' ends
        d3 = [r["dist_3p"] for r in alt_r if r["dist_3p"] is not None]
        d5 = [r["dist_5p"] for r in alt_r if r["dist_5p"] is not None]
        bq_hist = collections.Counter(r["bq"] for r in alt_r)
        # low-BQ alt reads: what are their starts / strand?
        sect = dict(
            primary_depth=len(ref_r) + len(alt_r) + len(oth),
            ref_count=len(ref_r), alt_count=len(alt_r), other_count=len(oth),
            other_bases=dict(collections.Counter(r["base"] for r in oth)),
            vaf_from_reads=round(len(alt_r) / (len(ref_r) + len(alt_r)), 4) if (ref_r or alt_r) else None,
            alt_strand_fwd=fwd_alt, alt_strand_rev=len(alt_r) - fwd_alt,
            ref_strand_fwd=sum(1 for r in ref_r if not r["is_rev"]),
            ref_strand_rev=len(ref_r) - sum(1 for r in ref_r if not r["is_rev"]),
            ref_nm=ref_nm,
            alt_nm=agg([r["nm"] for r in alt_r]),
            alt_baseq=agg([r["bq"] for r in alt_r]),
            alt_bq_hist={str(k): v for k, v in sorted(bq_hist.items(), key=lambda kv: (kv[0] is None, kv[0]))},
            alt_baseq_lt20=sum(1 for r in alt_r if r["bq"] is not None and r["bq"] < 20),
            alt_mapq=agg([r["mapq"] for r in alt_r]),
            alt_dist_3p_end=agg(d3), alt_dist_5p_end=agg(d5),
            alt_within_10bp_of_3p_end=sum(1 for d in d3 if d <= 10),
            alt_distinct_fragment_starts=len({r["ref_start"] for r in alt_r}),
            alt_softclipped_reads=sum(1 for r in alt_r if r["softclip"] > 0),
            alt_read_table=[dict(strand=("-" if r["is_rev"] else "+"), bq=r["bq"],
                                 dist_3p=r["dist_3p"], dist_5p=r["dist_5p"], nm=r["nm"],
                                 ref_start=r["ref_start"]) for r in alt_r[:200]],
        )
        report[name] = sect

    # window context in tumor: mismatch burden around the locus
    report["tumor"]["window_context"] = window_context(bt, a.chrom, a.pos, 30)
    # ref-read (non-alt) BQ of ref bases near ends vs alt: also compute ref-base BQ
    # distribution stratified by read position (is BQ<20 common among ref bases too?)
    reads_n = base_profile(bt, a.chrom, a.pos, a.ref, a.alt)
    prim_n = [r for r in reads_n if r["base"]]
    ref_r_n = [r for r in prim_n if r["base"] == a.ref.upper() and r["dist_3p"] is not None]
    report["tumor"]["ref_base_by_dist3p_10"] = dict(
        n_le10=sum(1 for r in ref_r_n if r["dist_3p"] <= 10),
        lowbq_le10=sum(1 for r in ref_r_n if r["dist_3p"] <= 10 and r["bq"] < 20),
        n_gt30=sum(1 for r in ref_r_n if r["dist_3p"] > 30),
        lowbq_gt30=sum(1 for r in ref_r_n if r["dist_3p"] > 30 and r["bq"] < 20))

    bt.close(); bn.close()
    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)

    t = report["tumor"]; n = report["normal"]
    print(f"TUMOR  depth={t['primary_depth']} ref={t['ref_count']} alt={t['alt_count']} other={t['other_count']} vaf={t['vaf_from_reads']} strand(f/r)={t['alt_strand_fwd']}/{t['alt_strand_rev']} refNM={t['ref_nm']} altNM={t['alt_nm']} altBQ={t['alt_baseq']} altBQhist={t['alt_bq_hist']} dist3p={t['alt_dist_3p_end']} dist5p={t['alt_dist_5p_end']} starts={t['alt_distinct_fragment_starts']}")
    print(f"NORMAL depth={n['primary_depth']} ref={n['ref_count']} alt={n['alt_count']} other={n['other_count']}")
    print(f"REF base BQ by position: {report['tumor']['ref_base_by_dist3p_10']}")
    win = report["tumor"]["window_context"]
    center = next(w for w in win if w["pos"] == a.pos)
    print(f"WINDOW: locus pos counts={center['counts']} ; sites with >20pct nonconsensus:", [ (w['pos'], w['nonconsensus'], w['counts']) for w in win if w['nonconsensus'] / max(1, w['depth']) > 0.15 ][:12])


if __name__ == "__main__":
    main()