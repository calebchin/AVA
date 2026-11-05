#!/usr/bin/env python
"""Read-level (IGV-equivalent) feature extractor for a single candidate SNV.

Streams reads at one locus from the TUMOR and NORMAL alignment files and emits a
structured pileup-feature report as JSON. It ONLY extracts evidence -- no verdict.
Feature definitions are identical for every variant. It reads only the two
alignment files (via the bam_access helper) and never any label/annotation file.
"""
import argparse, json, os, sys, statistics as st
import pysam
from scipy.stats import fisher_exact  # module-level: absence must fail loudly,
# not silently null out strand_bias_fisher_p in a pattern uncorrelated with biology
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access  # open_tumor() / open_normal(); source locations encapsulated

END_NEAR = 5    # bp: strict "near read end" threshold for clustering
END_NEAR_SOP = 30   # bp: Barnell et al. manual-review SOP end-of-reads convention


def _agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


def _softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def profile_sample(bam, chrom, pos1, ref, alt):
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
            reads.append(dict(base=base, bq=bq, mapq=int(aln.mapping_quality),
                              is_rev=bool(aln.is_reverse), end_dist=end_dist, nm=nm,
                              softclip=_softclip_len(aln), is_dup=bool(aln.is_duplicate),
                              is_secondary=bool(aln.is_secondary), is_supp=bool(aln.is_supplementary),
                              is_qcfail=bool(aln.is_qcfail), proper_pair=bool(aln.is_proper_pair),
                              ref_start=int(aln.reference_start), del_or_skip=(qpos is None)))

    def is_primary(r):
        return not (r["is_secondary"] or r["is_supp"] or r["is_dup"] or r["is_qcfail"])
    prim = [r for r in reads if is_primary(r) and not r["del_or_skip"]]
    ref_r = [r for r in prim if r["base"] == ref]
    alt_r = [r for r in prim if r["base"] == alt]
    oth_r = [r for r in prim if r["base"] not in (ref, alt) and r["base"] is not None]
    n_ref, n_alt, n_oth = len(ref_r), len(alt_r), len(oth_r)
    denom = n_ref + n_alt
    vaf = round(n_alt / denom, 4) if denom else None
    alt_fwd = sum(1 for r in alt_r if not r["is_rev"]); alt_rev = n_alt - alt_fwd
    ref_fwd = sum(1 for r in ref_r if not r["is_rev"]); ref_rev = n_ref - ref_fwd
    sb_p = None
    if n_alt and n_ref:
        _, sb_p = fisher_exact([[alt_fwd, alt_rev], [ref_fwd, ref_rev]])
        sb_p = round(float(sb_p), 5)
    end_dists = [r["end_dist"] for r in alt_r if r["end_dist"] is not None]
    near_end = sum(1 for d in end_dists if d <= END_NEAR)
    near_end_sop = sum(1 for d in end_dists if d <= END_NEAR_SOP)
    distinct_starts = len({r["ref_start"] for r in alt_r})
    dup_alt = sum(1 for r in reads if r["base"] == alt and r["is_dup"])
    sec_supp_alt = sum(1 for r in reads if r["base"] == alt and (r["is_secondary"] or r["is_supp"]))

    feats = dict(
        total_reads_at_site=len(reads), primary_depth=n_ref + n_alt + n_oth,
        ref_count=n_ref, alt_count=n_alt, other_base_count=n_oth,
        del_or_skip_count=sum(1 for r in reads if r["del_or_skip"]),
        vaf_from_reads=vaf, alt_strand_fwd=alt_fwd, alt_strand_rev=alt_rev,
        ref_strand_fwd=ref_fwd, ref_strand_rev=ref_rev, strand_bias_fisher_p=sb_p,
        alt_baseq=_agg([r["bq"] for r in alt_r]), ref_baseq=_agg([r["bq"] for r in ref_r]),
        alt_baseq_lt20=sum(1 for r in alt_r if r["bq"] is not None and r["bq"] < 20),
        alt_mapq=_agg([r["mapq"] for r in alt_r]), ref_mapq=_agg([r["mapq"] for r in ref_r]),
        alt_mapq0_count=sum(1 for r in alt_r if r["mapq"] == 0),
        alt_mapq_lt20=sum(1 for r in alt_r if r["mapq"] < 20),
        alt_readend_dist=_agg(end_dists), alt_within_5bp_of_end=near_end,
        alt_frac_near_end=round(near_end / n_alt, 3) if n_alt else None,
        alt_within_30bp_of_end=near_end_sop,
        alt_frac_near_end_30=round(near_end_sop / n_alt, 3) if n_alt else None,
        alt_nm=_agg([r["nm"] for r in alt_r]), alt_softclip=_agg([r["softclip"] for r in alt_r]),
        alt_softclipped_reads=sum(1 for r in alt_r if r["softclip"] > 0),
        alt_distinct_fragment_starts=distinct_starts,
        alt_frac_distinct_starts=round(distinct_starts / n_alt, 3) if n_alt else None,
        alt_proper_pair=sum(1 for r in alt_r if r["proper_pair"]),
        alt_duplicate_reads=dup_alt, alt_secondary_or_supp_reads=sec_supp_alt,
    )
    feats["alt_read_table"] = [
        dict(strand=("-" if r["is_rev"] else "+"), bq=r["bq"], mapq=r["mapq"],
             end_dist=r["end_dist"], nm=r["nm"], softclip=r["softclip"], ref_start=r["ref_start"])
        for r in alt_r[:200]]
    return feats


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int, help="1-based position")
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()

    # header carries NO source location / dataset identifiers
    report = dict(
        variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}", chrom=a.chrom, pos=a.pos,
        ref=a.ref.upper(), alt=a.alt.upper(), genome="GRCh38", coord="1-based",
        end_near_bp=END_NEAR, end_near_sop_bp=END_NEAR_SOP, samples=["tumor", "normal"],
        note=("Feature extractor output only; no verdict. For extra views, open the "
              "alignment files with:  from bam_access import open_tumor, open_normal"),
    )
    bt = bam_access.open_tumor()
    report["tumor"] = profile_sample(bt, a.chrom, a.pos, a.ref, a.alt); bt.close()
    bn = bam_access.open_normal()
    report["normal"] = profile_sample(bn, a.chrom, a.pos, a.ref, a.alt); bn.close()
    report["somatic_check"] = dict(
        tumor_vaf=report["tumor"]["vaf_from_reads"], tumor_alt=report["tumor"]["alt_count"],
        normal_vaf=report["normal"]["vaf_from_reads"], normal_alt=report["normal"]["alt_count"],
        normal_depth=report["normal"]["primary_depth"])
    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)

    def line(tag, s):
        return (f"{tag} depth={s['primary_depth']} ref={s['ref_count']} alt={s['alt_count']} "
                f"vaf={s['vaf_from_reads']} strand(f/r)={s['alt_strand_fwd']}/{s['alt_strand_rev']} "
                f"SBp={s['strand_bias_fisher_p']} altBQ(med/min)={s['alt_baseq']['median']}/{s['alt_baseq']['min']} "
                f"BQ<20={s['alt_baseq_lt20']} altMQ(med)={s['alt_mapq']['median']} MQ0={s['alt_mapq0_count']} "
                f"nearEnd={s['alt_within_5bp_of_end']}/{s['alt_count']} NM(med/max)={s['alt_nm']['median']}/{s['alt_nm']['max']} "
                f"softclip={s['alt_softclipped_reads']} distinctStarts={s['alt_distinct_fragment_starts']}/{s['alt_count']} "
                f"dup={s['alt_duplicate_reads']} sec/supp={s['alt_secondary_or_supp_reads']}")
    print(f"# {report['variant_id']} {report['locus']} {report['ref']}>{report['alt']} (full record: {a.out})")
    print(line("TUMOR ", report["tumor"]))
    print(line("NORMAL", report["normal"]))
    print(f"# per-read alt table ({len(report['tumor']['alt_read_table'])} tumor rows) is in the --out JSON if you need it.")


if __name__ == "__main__":
    main()



# ---- VAR0092 additional features (appended by adjudication agent) ----
# Modifications vs the shared extractor (original body above untouched):
#  1. ref-read NM/BQ/end-distance baselines, to judge whether the alt reads' NM 3-4 and
#     their low BQ are unusual for this locus
#  2. BQ-of-nonref-bases split by distance-from-read-end (quality-decay check)
#  3. alt-read detail: CIGAR, MD tag, cycle position, which read end, mate ref start
#  4. mate-overlap concordance: for each read at the site, whether its mate pair fragment
#     also covers the site and what base the mate shows
#  5. +/-60bp window: neighboring mismatch hotspots and indel/skip burden
import pysam
from collections import Counter


def _offset_at(aln, pos0):
    """Query offset aligned to reference pos0, walking CIGAR; None if not covered."""
    if not (aln.reference_start <= pos0 < (aln.reference_end or aln.reference_start)):
        return None
    qpos = 0
    refl = aln.reference_start
    for op, l in (aln.cigartuples or []):
        if op in (0, 7, 8):            # M/=/X
            if refl <= pos0 < refl + l:
                return qpos + (pos0 - refl)
            refl += l; qpos += l
        elif op == 1:                  # I
            qpos += l
        elif op in (2, 3):             # D/N
            refl += l
            if refl > pos0:
                return None
        elif op == 4:                  # S
            qpos += l
    return None


def _extra_site_reads(bam, chrom, pos0, ref):
    """One pass over all primary reads covering the site: per-read base/bq/nm/cycle/etc."""
    rows = {}
    for r in bam.fetch(contig=chrom, start=pos0, stop=pos0 + 1):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail:
            continue
        if r.query_sequence is None:
            continue
        off = _offset_at(r, pos0)
        if off is None:
            continue
        try: nm = int(r.get_tag("NM"))
        except KeyError: nm = None
        bq = int(r.query_qualities[off]) if r.query_qualities else None
        qlen = r.query_length or len(r.query_sequence)
        rows.setdefault(r.query_name, []).append(dict(
            base=r.query_sequence[off].upper(), bq=bq, nm=nm,
            mapq=int(r.mapping_quality), qlen=qlen, qoff=off,
            end_dist=min(off, qlen - 1 - off), end_side="left" if off <= qlen - 1 - off else "right",
            rev=r.is_reverse, ref_start=int(r.reference_start),
            md=(r.get_tag("MD") if r.has_tag("MD") else None),
            cigar=r.cigarstring, proper=r.is_proper_pair,
            mate_refstart=(int(r.next_reference_start) if r.next_reference_start >= 0 else None),
            mate_revid=(r.next_reference_name if r.next_reference_name else None)))
    return rows


def collect(bam, chrom, pos1, ref, alt, window=60):
    pos0 = pos1 - 1
    site = _extra_site_reads(bam, chrom, pos0, ref)
    single = {qn: rs[0] for qn, rs in site.items() if len(rs) == 1}
    double = {qn: rs for qn, rs in site.items() if len(rs) > 1}

    # 1. ref baselines
    ref_rows = [r for r in single.values() if r["base"] == ref]
    nms = [r["nm"] for r in ref_rows if r["nm"] is not None]
    bqs = [r["bq"] for r in ref_rows if r["bq"] is not None]
    eds = [r["end_dist"] for r in ref_rows]
    ref_baseline = dict(
        n=len(ref_rows),
        NM_distribution=dict(sorted(Counter(nms).items())),
        NM_ge3_fraction=round(sum(1 for v in nms if v >= 3) / max(len(nms), 1), 3),
        BQ_lt20_count=sum(1 for b in bqs if b < 20),
        BQ_lt25_count=sum(1 for b in bqs if b < 25),
        BQ_lt25_values=dict(sorted(Counter(b for b in bqs if b < 25).items())),
        end_dist_within30_fraction=round(sum(1 for d in eds if d <= 30) / max(len(eds), 1), 3),
        ref_BQ_by_enddist=dict(sorted(Counter(
            ("le30" if r["end_dist"] <= 30 else "gt30") for r in ref_rows).items())))

    # 2/3. alt + other nonref read detail, and nonref BQ vs distance-from-end
    alt_rows = [r for r in single.values() if r["base"] == alt]
    other_rows = [r for qn, r in single.items() if r["base"] not in (ref, alt)]
    nonref_by_enddist = {}
    for r in single.values():
        if r["base"] != ref and r["bq"] is not None:
            k = "le30" if r["end_dist"] <= 30 else "gt30"
            nonref_by_enddist.setdefault(k, []).append((r["base"], r["bq"], r["end_dist"]))

    # 4. mate-overlap concordance (reads whose mate also covers the site)
    mate_pairs = []
    for qn, rs in double.items():
        mate_pairs.append(dict(qname=qn, segs=[dict(base=x["base"], bq=x["bq"], rev=x["rev"],
                                                    qlen=x["qlen"], qoff=x["qoff"]) for x in rs]))
    # also: alts' mate fragment (even without overlap) for start-position context
    alt_mates = [dict(qname=qn, mate_refstart=r["mate_refstart"], mate_chrom=r["mate_revid"],
                      proper=r["proper"], ref_start=r["ref_start"]) for qn, r in single.items()
                 if r["base"] == alt]

    # 5. window context via pileup (neighboring non-ref signal + indel/skip burden)
    mism, delskip = {}, {}
    for col in bam.pileup(chrom, pos0 - window, pos0 + window + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        for pr in col.pileups:
            aln, qpos = pr.alignment, pr.query_position
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            if qpos is None:
                delskip[p - pos0] = delskip.get(p - pos0, 0) + 1
                continue
            if aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            if base != ref:
                mism.setdefault(p - pos0, []).append((base, bq))
    window_ctx = dict(
        window_half_bp=window,
        nonref_sites_by_offset={str(o): dict(n=len(v), bases=sorted(set(b for b, _ in v)),
                                             min_bq=min(q for _, q in v if q is not None)
                                             if any(q is not None for _, q in v) else None)
                                for o, v in sorted(mism.items())},
        del_skip_by_offset={str(o): n for o, n in sorted(delskip.items()) if n},
    )
    return dict(
        ref_baseline=ref_baseline,
        alt_read_details=alt_rows,
        other_read_details=other_rows,
        nonref_by_enddist={k: dict(n=len(v), items=sorted(v, key=lambda t: -t[1])) for k, v in nonref_by_enddist.items()},
        mate_overlap_rows=mate_pairs,
        alt_read_mates=alt_mates,
        window_context=window_ctx,
        covered_read_names=len(site),
    )


def main_extra():
    import argparse, json, os, sys
    sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
    import bam_access
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    bt = bam_access.open_tumor(); bn = bam_access.open_normal()
    rep = dict(
        tumor=collect(bt, a.chrom, a.pos, a.ref.upper(), a.alt.upper()),
        normal=collect(bn, a.chrom, a.pos, a.ref.upper(), a.alt.upper()))
    bt.close(); bn.close()
    with open(a.out, "w") as fh:
        json.dump(rep, fh, indent=2)
    print("extra features written to", a.out)


if __name__ == "__main__":
    main_extra()
