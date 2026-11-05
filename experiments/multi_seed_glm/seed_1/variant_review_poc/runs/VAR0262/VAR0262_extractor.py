#!/usr/bin/env python
"""VAR0262 private copy of extract_pileup_features.py.

Based on the shared extractor (identical core features), plus extra diagnostics
I added for this adjudication:
  1. REF-read end-distance distribution and NM distribution (per-strand) so the
     alt reads' end clustering / mismatch burden can be compared to the local
     background rather than judged in isolation.
  2. Distinct read NAMES (qnames) among alt reads, to detect two mates of the
     same fragment both carrying the alt (overlapping-pair inflation).
  3. Neighborhood damage/context scan: within +/-150 bp around the locus, tally
     low-frequency mismatches against the local consensus base, split by
     mismatch type and read strand, to look for a one-strand C>T (deamination /
     FFPE oxidative-damage) signature among the same kind of reads.
"""
import argparse, json, os, sys, statistics as st
import pysam
from scipy.stats import fisher_exact, binomtest
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

END_NEAR = 5
END_NEAR_SOP = 30
WINDOW = 150
MIN_VAF_MISMATCH = 0.02   # for neighborhood "low-frequency mismatch" scan
MIN_COUNT_MISMATCH = 2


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


def _qname(aln):
    return aln.query_name.split("/")[0]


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
                              read_len=aln.query_length,
                              softclip=_softclip_len(aln), is_dup=bool(aln.is_duplicate),
                              is_secondary=bool(aln.is_secondary), is_supp=bool(aln.is_supplementary),
                              is_qcfail=bool(aln.is_qcfail), proper_pair=bool(aln.is_proper_pair),
                              qname=_qname(aln), ref_start=int(aln.reference_start),
                              del_or_skip=(qpos is None)))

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
    alt_end = [r["end_dist"] for r in alt_r if r["end_dist"] is not None]
    ref_end = [r["end_dist"] for r in ref_r if r["end_dist"] is not None]
    near_end = sum(1 for d in alt_end if d <= END_NEAR)
    near_end_sop = sum(1 for d in alt_end if d <= END_NEAR_SOP)
    distinct_starts = len({r["ref_start"] for r in alt_r})
    dist_qnames = len({r2["qname"] for r2 in alt_r})
    dup_alt = sum(1 for r in reads if r["base"] == alt and r["is_dup"])
    sec_supp_alt = sum(1 for r in reads if r["base"] == alt and (r["is_secondary"] or r["is_supp"]))

    # per-read-length and reference-length context for end-dist interpretation
    ref_len = _agg([r["read_len"] for r in prim if r["read_len"] is not None])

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
        read_len=ref_len,
        alt_readend_dist=_agg(alt_end), alt_within_5bp_of_end=near_end,
        alt_frac_near_end=round(near_end / n_alt, 3) if n_alt else None,
        alt_within_30bp_of_end=near_end_sop,
        alt_frac_near_end_30=round(near_end_sop / n_alt, 3) if n_alt else None,
        ref_readend_dist=_agg(ref_end),
        ref_enddist_le30_frac=(round(sum(1 for d in ref_end if d <= END_NEAR_SOP) / len(ref_end), 3)
                               if ref_end else None),
        ref_nm=_agg([r["nm"] for r in ref_r]),
        ref_nm_by_strand=dict(
            fwd=_agg([r["nm"] for r in ref_r if not r["is_rev"] and r["nm"] is not None]),
            rev=_agg([r["nm"] for r in ref_r if r["is_rev"] and r["nm"] is not None])),
        alt_nm=_agg([r["nm"] for r in alt_r]), alt_softclip=_agg([r["softclip"] for r in alt_r]),
        alt_softclipped_reads=sum(1 for r in alt_r if r["softclip"] > 0),
        alt_distinct_fragment_starts=distinct_starts,
        alt_distinct_qnames=dist_qnames,
        alt_frac_distinct_starts=round(distinct_starts / n_alt, 3) if n_alt else None,
        alt_proper_pair=sum(1 for r in alt_r if r["proper_pair"]),
        alt_duplicate_reads=dup_alt, alt_secondary_or_supp_reads=sec_supp_alt,
    )
    feats["alt_read_table"] = [
        dict(qname=r["qname"], strand=("-" if r["is_rev"] else "+"), bq=r["bq"],
             mapq=r["mapq"], end_dist=r["end_dist"], nm=r["nm"], softclip=r["softclip"],
             ref_start=r["ref_start"])
        for r in alt_r[:200]]
    return feats


def _strand_of(read_base, local_ref, is_rev):
    """Return 'alt' if read base differs from local consensus."""
    if read_base is None or local_ref is None:
        return None
    return "mismatch" if read_base != local_ref else "ref"


def neighborhood_scan(bam, chrom, pos1, window=WINDOW):
    """Low-frequency mismatch scan around the locus: for each covered position,
    tally read bases against the position's majority (consensus) base, split by
    read strand; report mismatch-count/type rows for positions where at least
    MIN_COUNT_MISMATCH reads disagree with consensus."""
    pos0 = pos1 - 1
    start0, end0 = max(0, pos0 - window), pos0 + window + 1
    rows = []
    per_read_mm = {}
    qname_mm_fwd = {}
    for col in bam.pileup(chrom, start0, end0, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        tally = {}
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qpos].upper()
            rev = bool(aln.is_reverse)
            try:
                bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            except Exception:
                bq = None
            tally.setdefault((b, rev), 0)
            tally[(b, rev)] += 1
            # per-read mismatch tally across the window
            qn = aln.query_name.split("/")[0]
            key = (qn, rev, int(aln.reference_start))
            per_read_mm.setdefault(key, 0)
        if not tally:
            continue
        n_tot = sum(tally.values())
        # consensus base among primary reads, majority base regardless of strand
        base_counts = {}
        for (b, rev), c in tally.items():
            base_counts[b] = base_counts.get(b, 0) + c
        cons = max(base_counts.items(), key=lambda kv: kv[1])[0]
        if n_tot >= 20:
            mm_counts = {}
            fwd_mm = rev_mm = 0
            for (b, rev), c in tally.items():
                if b != cons:
                    mm_counts[b] = mm_counts.get(b, 0) + c
                    if rev:
                        rev_mm += c
                    else:
                        fwd_mm += c
            if mm_counts:
                total_mm = sum(mm_counts.values())
                if total_mm >= MIN_COUNT_MISMATCH and total_mm / n_tot <= 0.25:
                    rows.append(dict(pos=p + 1, consensus=cons, depth=n_tot, mism=total_mm,
                                     vaf=round(total_mm / n_tot, 4),
                                     fwd_mm=fwd_mm, rev_mm=rev_mm,
                                     alt_types=dict(mm_counts)))
    rows.sort(key=lambda r: r["pos"])
    return rows[:400], per_read_mm


def damage_signature(bam, chrom, pos1, window=WINDOW):
    """Count, in a +/-window, read bases that disagree with the local consensus
    base among reads where the consensus is C (or G on the reverse read's
    reference orientation): classic C>T / G>A FFPE-deamination and oxidative
    damage signals are strand-coordinated. We report counts of
    consensus-C -> T on forward reads and consensus-G -> A on reverse reads
    (same physical event), plus the same for reverse reads."""
    pos0 = pos1 - 1
    start0, end0 = max(0, pos0 - window), pos0 + window + 1
    c_t_fwd = g_a_rev = c_t_rev = g_a_fwd = 0
    c_depth_fwd = g_depth_rev = c_depth_rev = g_depth_fwd = 0
    for col in bam.pileup(chrom, start0, end0, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        tally = {}
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qpos].upper()
            rev = bool(aln.is_reverse)
            tally.setdefault((b, rev), 0)
            tally[(b, rev)] += 1
        if not tally:
            continue
        base_counts = {}
        for (b, rev), c in tally.items():
            base_counts[b] = base_counts.get(b, 0) + c
        cons = max(base_counts.items(), key=lambda kv: kv[1])[0]
        n_tot = sum(tally.values())
        if n_tot < 20:
            continue
        for (b, rev), c in tally.items():
            if b == cons:
                continue
            if cons == "C" and not rev:
                if b == "T":
                    c_t_fwd += c
            elif cons == "G" and rev:
                if b == "A":
                    g_a_rev += c
            elif cons == "C" and rev:
                if b == "T":
                    c_t_rev += c
            elif cons == "G" and not rev:
                if b == "A":
                    g_a_fwd += c
        if cons == "C":
            c_depth_fwd += tally.get(("C", False), 0)
            c_depth_rev += tally.get(("C", True), 0)
        elif cons == "G":
            g_depth_rev += tally.get(("G", True), 0)
            g_depth_fwd += tally.get(("G", False), 0)
    return dict(window_bp=window,
                C_depth_fwd=c_depth_fwd, C_depth_rev=c_depth_rev,
                G_depth_fwd=g_depth_fwd, G_depth_rev=g_depth_rev,
                CtoT_mismatches_fwd=c_t_fwd, CtoT_mismatches_rev=c_t_rev,
                GtoA_mismatches_rev=g_a_rev, GtoA_mismatches_fwd=g_a_fwd)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()

    report = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}", chrom=a.chrom,
                  pos=a.pos, ref=a.ref.upper(), alt=a.alt.upper(), genome="GRCh38",
                  coord="1-based", end_near_bp=END_NEAR, end_near_sop_bp=END_NEAR_SOP,
                  samples=["tumor", "normal"],
                  note="VAR0262 private extractor copy: base features + ref-read enddist/NM baselines, qname counting, neighborhood low-frequency mismatch scan, strand-coordinated damage signature scan.")

    bt = bam_access.open_tumor()
    report["tumor"] = profile_sample(bt, a.chrom, a.pos, a.ref, a.alt)
    scan_rows, _ = neighborhood_scan(bt, a.chrom, a.pos)
    report["neighborhood_lowfreq_mismatch_scan"] = scan_rows
    report["damage_signature_scan_tumor"] = damage_signature(bt, a.chrom, a.pos)
    report["neighbor_CtoT_like_sites"] = [r for r in scan_rows
        if (r["consensus"] == "C" and r["alt_types"].get("T")) or
           (r["consensus"] == "G" and r["alt_types"].get("A"))]
    bt.close()

    bn = bam_access.open_normal()
    report["normal"] = profile_sample(bn, a.chrom, a.pos, a.ref, a.alt)
    report["damage_signature_scan_normal"] = damage_signature(bn, a.chrom, a.pos)
    bn.close()

    report["somatic_check"] = dict(
        tumor_vaf=report["tumor"]["vaf_from_reads"], tumor_alt=report["tumor"]["alt_count"],
        normal_vaf=report["normal"]["vaf_from_reads"], normal_alt=report["normal"]["alt_count"],
        normal_depth=report["normal"]["primary_depth"])

    # a binomial sanity check on strand coordination of the alt reads
    t = report["tumor"]
    if t["alt_count"]:
        one_side = max(t["alt_strand_fwd"], t["alt_strand_rev"])
        report["alt_all_one_side_binom_p"] = round(float(
            binomtest(one_side, t["alt_count"], 0.5).pvalue), 5)

    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)

    def line(tag, s):
        return (f"{tag} depth={s['primary_depth']} ref={s['ref_count']} alt={s['alt_count']} "
                f"vaf={s['vaf_from_reads']} strand(f/r)={s['alt_strand_fwd']}/{s['alt_strand_rev']} "
                f"SBp={s['strand_bias_fisher_p']} altBQ(med/min)={s['alt_baseq']['median']}/{s['alt_baseq']['min']} "
                f"BQ<20={s['alt_baseq_lt20']} refEnd<=30bpFrac={s.get('ref_enddist_le30_frac')} "
                f"refEndDist(med)={s.get('ref_readend_dist', {}).get('median')} "
                f"refNM(med)={s.get('ref_nm', {}).get('median')} altNM(med)={s['alt_nm']['median']} "
                f"qnames={s['alt_distinct_qnames']}/{s['alt_count']} "
                f"distinctStarts={s['alt_distinct_fragment_starts']}/{s['alt_count']} "
                f"readLen={s['read_len']['median']}")
    print(f"# {report['variant_id']} {report['locus']} {report['ref']}>{report['alt']} (full: {a.out})")
    print(line("TUMOR ", report["tumor"]))
    print(line("NORMAL", report["normal"]))
    print("alt_all_one_side_binom_p:", report["alt_all_one_side_binom_p"])
    print("neighborhood low-freq mismatch sites (<25% vaf, >=2 reads, depth>=20):")
    for r in scan_rows:
        print("   ", r)
    print("damage signature tumor:", report["damage_signature_scan_tumor"])
    print("damage signature normal:", report["damage_signature_scan_normal"])


if __name__ == "__main__":
    main()