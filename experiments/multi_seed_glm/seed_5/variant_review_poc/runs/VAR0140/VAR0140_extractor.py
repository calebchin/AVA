#!/usr/bin/env python
"""VAR0140 variant of extract_pileup_features.py (my modified copy).

Base features are identical to the shared extractor (copied unchanged).
ADDITIONS in extra_profile(), appended to each sample dict under "extra":
  alt_read_names / fragment analysis : read QNAMEs of alt reads, mate coverage and
      mate base at the locus (overlap concordance), read length + query position
      of the alt call, tlen/insert size, and distinct QNAME-pair count.
  ref_nm / ref_read_table_bq20       : NM distribution of ref reads (background),
      and ref reads with low NM vs high NM (are alt reads just the mismatchy ones?).
  lowbq_site_calls                   : all site calls with BQ<=15, with base + BQ
      (is a low-BQ miscall -> G a recurring pattern at this exact column?)
  local_error_profile(window)        : for each column in +/-50 bp, the consensus
      (majority base of BQ>=25 calls) and the count of BQ<=15 calls that disagree
      with that consensus -> is this locus a low-BQ error hotspot vs neighbours?
  nearby_indels                      : covering reads with I/D CIGAR ops whose
      reference span falls within +/-5 bp of the locus.
  expected_alt_miscalls              : Poisson lambda of alt-allele miscalls expected
      from the reported base qualities (per-call perr=10^(-BQ/10) split over the 3
      non-called bases), plus Poisson one-sided p-value for the observed alt count.
"""
import argparse, json, os, sys, statistics as st
import pysam
from scipy.stats import fisher_exact, poisson
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

END_NEAR = 5
END_NEAR_SOP = 30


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
                              ref_start=int(aln.reference_start), del_or_skip=(qpos is None),
                              qname=aln.query_name, aln=aln, qpos=qpos))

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
    feats["_alt_r"] = alt_r
    feats["_ref_r"] = ref_r
    feats["_read_objs"] = reads
    return feats


def extra_profile(bam, chrom, pos1, ref, alt, feats, window=50):
    """My additions - fragment identity, low-BQ hotspot profile, expected miscalls."""
    pos0 = pos1 - 1
    ref = ref.upper(); alt = alt.upper()
    alt_r = feats["_alt_r"]; ref_r = feats["_ref_r"]; reads = feats["_read_objs"]

    # ---- alt reads: names, mate concordance, read geometry ----
    alt_rows = []
    for r in alt_r:
        aln = r["aln"]; qpos = r["qpos"]
        qlen = aln.query_length or len(aln.query_sequence or "")
        row = dict(qname=aln.query_name, strand=("-" if aln.is_reverse else "+"),
                   read_len=qlen, qpos_in_read=qpos, dist_to_left=qpos,
                   dist_to_right=(qlen - 1 - qpos) if qlen else None,
                   bq=r["bq"], mapq=r["mapq"], nm=r["nm"], tlen=aln.template_length,
                   mate_start=(aln.next_reference_start if aln.next_reference_start >= 0 else None))
        mate_base = mate_cov = None
        try:
            mate = bam.mate(aln)
            mate_cov = mate.reference_start <= pos0 < mate.reference_end
            if mate_cov:
                for p, q in mate.get_aligned_pairs(matches_only=True):
                    if p == pos0:
                        mate_base = mate.query_sequence[q].upper() if mate.query_sequence else None
                        break
        except (ValueError, OSError):
            mate_cov = None
        row["mate_covers_site"] = mate_cov
        row["mate_base_at_site"] = mate_base
        alt_rows.append(row)

    frag_names = {r["qname"] for r in alt_r}
    mate_both_alt = sum(1 for x in alt_rows if x["mate_covers_site"] and x["mate_base_at_site"] == alt)
    mate_cov_any = sum(1 for x in alt_rows if x["mate_covers_site"])
    distinct_mates = len({(x["qname"], x["strand"]) for x in alt_rows})

    # ---- background mismatch: ref reads NM split ----
    ref_nm = [r["nm"] for r in ref_r]
    ref_nm_ge2 = sum(1 for v in ref_nm if v is not None and v >= 2)
    ref_low_bq = [r for r in ref_r if r["bq"] is not None and r["bq"] <= 15]

    # ---- low-BQ calls at the exact site (hotspot in-column check) ----
    lowbq_calls = [dict(base=r["base"], bq=r["bq"], nm=r["nm"],
                        strand=("-" if r["is_rev"] else "+"))
                   for r in reads if r["bq"] is not None and r["bq"] <= 15
                   and not r["del_or_skip"]]

    # ---- local window: per-column low-BQ disagreement profile ----
    wstart, wend = pos0 - window, pos0 + window + 1
    cols = []
    for col in bam.pileup(chrom, wstart, wend, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        calls = []
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            q = pr.query_position
            if q is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[q].upper()
            bq = int(aln.query_qualities[q]) if aln.query_qualities is not None else None
            calls.append((b, bq))
        hi = [b for b, bq in calls if bq is not None and bq >= 25]
        if not hi:
            continue
        consensus = max(set(hi), key=hi.count)
        lowdis = [(b, bq) for b, bq in calls if bq is not None and bq <= 15 and b != consensus]
        cols.append(dict(pos=col.reference_pos + 1, consensus=consensus,
                         depth=len(calls), lowbq_disagree=len(lowdis),
                         lowbq_disagree_bases=[b for b, _ in lowdis]))
    site_lowdis = sum(c["lowbq_disagree"] for c in cols if c["pos"] == pos1)
    neighbour_sites = [c for c in cols if c["pos"] != pos1]
    tot_neigh_lowdis = sum(c["lowbq_disagree"] for c in neighbour_sites)
    n_neigh = len(neighbour_sites)
    prof = dict(window_bp=window, n_columns_with_data=n_neigh,
                total_lowbq_disagree_calls=tot_neigh_lowdis,
                mean_lowbq_disagree_per_col=round(tot_neigh_lowdis / n_neigh, 4) if n_neigh else None,
                max_lowbq_disagree_any_col=max([c["lowbq_disagree"] for c in neighbour_sites], default=0),
                site_lowbq_disagree=site_lowdis,
                site_profile=cols)

    # ---- nearby indels among covering reads ----
    nearby_indels = []
    for r in reads:
        aln = r["aln"]
        if aln.cigartuples is None:
            continue
        rp = aln.reference_start
        for op, ln in aln.cigartuples:
            if op in (1, 2) and rp - 5 <= pos0 <= rp + ln + 5:
                nearby_indels.append(dict(qname=aln.query_name, op=op, length=ln,
                                          approx_ref_pos=rp))
            if op in (0, 2, 3, 7, 8):
                rp += ln
    indels = dict(n_reads_with_nearby_indel=len({i["qname"] for i in nearby_indels}),
                  events=nearby_indels[:50])

    # ---- expected alt miscalls from base qualities (Poisson test) ----
    lam = 0.0
    for r in reads:
        if r["del_or_skip"] or r["base"] is None or r["bq"] is None:
            continue
        perr = 10 ** (-r["bq"] / 10.0)
        if r["base"] != alt:
            lam += perr / 3.0  # error mass split over the 3 non-called bases
    n_callable = sum(1 for r in reads if not r["del_or_skip"] and r["base"] is not None)
    obs_alt = feats["alt_count"]
    p_obs = float(poisson.sf(obs_alt - 1, lam)) if lam > 0 else None

    extra = dict(
        alt_read_names=alt_rows,
        alt_distinct_qnames=len(frag_names),
        alt_reads_with_mate_covering_site=mate_cov_any,
        alt_reads_mate_also_alt=mate_both_alt,
        alt_distinct_strand_qname_pairs=distinct_mates,
        ref_nm=_agg(ref_nm), ref_nm_ge2=ref_nm_ge2, ref_nm_ge2_frac=round(ref_nm_ge2 / len(ref_r), 3) if ref_r else None,
        ref_reads_bq_le15=len(ref_low_bq),
        lowbq_site_calls=lowbq_calls,
        lowbq_site_calls_n=len(lowbq_calls),
        local_error_profile={k: v for k, v in prof.items() if k != "site_profile"},
        site_column=next((c for c in prof["site_profile"] if c["pos"] == pos1), None),
        nearby_indels=indels,
        expected_alt_miscalls_lambda=round(lam, 4),
        n_callable_reads=n_callable,
        poisson_p_observed_alt=p_obs,
    )
    return extra


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()

    report = dict(
        variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}", chrom=a.chrom, pos=a.pos,
        ref=a.ref.upper(), alt=a.alt.upper(), genome="GRCh38", coord="1-based",
        end_near_bp=END_NEAR, end_near_sop_bp=END_NEAR_SOP, samples=["tumor", "normal"],
        note=("VAR0140 modified extractor: base features identical to shared script; "
              "adds extra_profile with fragment/mate identity, low-BQ error profile, "
              "nearby indels and expected-miscall Poisson test"),
    )
    bt = bam_access.open_tumor()
    report["tumor"] = profile_sample(bt, a.chrom, a.pos, a.ref, a.alt)
    report["tumor"]["extra"] = extra_profile(bt, a.chrom, a.pos, a.ref, a.alt, report["tumor"])
    bt.close()
    bn = bam_access.open_normal()
    report["normal"] = profile_sample(bn, a.chrom, a.pos, a.ref, a.alt)
    report["normal"]["extra"] = extra_profile(bn, a.chrom, a.pos, a.ref, a.alt, report["normal"])
    bn.close()
    report["somatic_check"] = dict(
        tumor_vaf=report["tumor"]["vaf_from_reads"], tumor_alt=report["tumor"]["alt_count"],
        normal_vaf=report["normal"]["vaf_from_reads"], normal_alt=report["normal"]["alt_count"],
        normal_depth=report["normal"]["primary_depth"])

    def line(tag, s, e):
        return (f"{tag} depth={s['primary_depth']} ref={s['ref_count']} alt={s['alt_count']} "
                f"vaf={s['vaf_from_reads']} strand(f/r)={s['alt_strand_fwd']}/{s['alt_strand_rev']} "
                f"SBp={s['strand_bias_fisher_p']} altBQ(med/min)={s['alt_baseq']['median']}/{s['alt_baseq']['min']} "
                f"altMQ(med)={s['alt_mapq']['median']} nearEnd30={s['alt_within_30bp_of_end']}/{s['alt_count']} "
                f"NM(alt med/ref med)={s['alt_nm']['median']}/{e['ref_nm']['median']} "
                f"distinctQnames={e['alt_distinct_qnames']} mateAlsoAlt={e['alt_reads_mate_also_alt']}/{e['alt_reads_with_mate_covering_site']} "
                f"lowBQsiteCalls={e['lowbq_site_calls_n']} siteLowDis={e['site_column']['lowbq_disagree'] if e['site_column'] else None} "
                f"expectedMiscalls={e['expected_alt_miscalls_lambda']} poissonP={e['poisson_p_observed_alt']}")
    print(f"# {report['variant_id']} {report['locus']} {report['ref']}>{report['alt']}")
    print(line("TUMOR ", report["tumor"], report["tumor"]["extra"]))
    print(line("NORMAL", report["normal"], report["normal"]["extra"]))
    for skey in ("tumor", "normal"):
        for k in ("_alt_r", "_ref_r", "_read_objs"):
            report[skey].pop(k, None)
    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)


if __name__ == "__main__":
    main()