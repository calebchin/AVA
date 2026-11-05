#!/usr/bin/env python
"""Read-level (IGV-equivalent) feature extractor for a single candidate SNV.

Streams reads at one locus from the TUMOR and NORMAL alignment files and emits a
structured pileup-feature report as JSON. It ONLY extracts evidence -- no verdict.
Feature definitions are identical for every variant. It reads only the two
alignment files (via the bam_access helper) and never any label/annotation file.
"""
import argparse, json, os, sys, statistics as st
from math import lgamma
import pysam
from scipy.stats import fisher_exact  # module-level: absence must fail loudly,
# not silently null out strand_bias_fisher_p in a pattern uncorrelated with biology
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # my copy's dir
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")  # shared helper (read-only use)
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


def _binom_sf_lower_tail_zero(k, p_mean, n):
    """Poisson approximation of P(X >= k) with lambda = n*p_mean."""
    lam = n * p_mean
    # survival = 1 - CDF(k-1); small lam makes this ~1, large k*lam small
    if lam <= 0:
        return 1.0
    cdf = 0.0
    term = pow(2.718281828459045, -lam)
    for i in range(k):
        cdf += term
        term *= lam / (i + 1)
        if term < 1e-300:
            break
    return max(0.0, 1.0 - cdf)


def local_context_profile(bam, chrom, pos1, ref, alt, flank=20):
    """LOCAL-CONTEXT features (my extension).

    For each column within +/- `flank` bp of the site, pile up reads and call the
    majority base; then record, per primary read, which columns disagree with the
    local consensus. This separates 'alt reads carry a private pile of nearby
    mismatches' (misalignment/paralog artifact) from 'alt reads look like their
    ref neighbors' (clean base substitution). No reference genome needed.
    """
    pos0 = pos1 - 1
    lo, hi = pos0 - flank, pos0 + flank + 1
    per_col = {}   # ref_pos -> {read_name: base}
    per_qual = {}  # ref_pos -> {read_name: bq}
    for col in bam.pileup(chrom, lo, hi, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        d = {}
        dq = {}
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[pr.query_position].upper()
            d[aln.query_name] = b
            bq = aln.query_qualities[pr.query_position] if aln.query_qualities else None
            dq[aln.query_name] = bq
        per_col[col.reference_pos] = d
        per_qual[col.reference_pos] = dq

    site = pos0
    consensus = {}
    for p, d in per_col.items():
        if p == site:
            consensus[p] = ref
            continue
        counts = {}
        for b in d.values():
            counts[b] = counts.get(b, 0) + 1
        best, best_n = None, 0
        for b, c in counts.items():
            if c > best_n:
                best, best_n = b, c
        consensus[p] = best

    cols = [p for p in sorted(per_col) if p != site]
    mismatch_sets = {}  # read_name -> set of columns disagreeing with consensus
    for p in cols:
        for rn, b in per_col[p].items():
            if b != consensus[p] and b not in ("N",):
                mismatch_sets.setdefault(rn, set()).add(p)
    # per-read table restricted to reads carrying the site allele
    site_reads = per_col.get(site, {})
    alt_names = {rn for rn, b in site_reads.items() if b == alt}
    ref_names = {rn for rn, b in site_reads.items() if b == ref}

    def mm_stats(names, base_n):
        n_mm = [len(mismatch_sets.get(rn, ())) for rn in names]
        return _agg([float(x) for x in n_mm]) if base_n else dict(n=0, mean=None,
                                                                  median=None, min=None, max=None)

    alt_mm = mm_stats(alt_names, len(alt_names))
    ref_mm = mm_stats(ref_names, len(ref_names))
    alt_with_mm = sum(1 for rn in alt_names if mismatch_sets.get(rn))
    # modal mismatch pattern among alt reads (private artifacts share patterns)
    pat_counts = {}
    for rn in alt_names:
        pat = tuple(sorted(mismatch_sets.get(rn, ())))
        pat_counts[pat] = pat_counts.get(pat, 0) + 1
    modal_pat, modal_n = max(pat_counts.items(), key=lambda kv: kv[1]) if pat_counts else ((), 0)
    # single most common off-consensus neighbor column among ANY read (hot column test)
    col_mm = {}
    for rn, ps in mismatch_sets.items():
        for p in ps:
            col_mm[p] = col_mm.get(p, 0) + 1
    hot_col = max(col_mm.items(), key=lambda kv: kv[1]) if col_mm else (None, 0)

    # cycle position of the alt base within its read (0..1)
    qpos_frac = []
    # re-derive qpos fractions via one more pileup at the site
    for col2 in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                           max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        for pr in col2.pileups:
            aln = pr.alignment
            qlen = aln.query_length or (len(aln.query_sequence) if aln.query_sequence else None)
            if qlen and pr.query_position is not None:
                qpos_frac.append(round(pr.query_position / qlen, 3))

    return dict(
        flank_bp=flank,
        n_cols_with_any_mm=len(col_mm),
        alt_mm_positions=alt_mm,             # mismatches vs local consensus, alt reads
        ref_mm_positions=ref_mm,             # same for ref reads
        alt_reads_with_any_flankmm=alt_with_mm,
        modal_alt_pattern_count=modal_n,     # alt reads sharing the exact modal mismatch pattern
        modal_pattern_size=len(modal_pat),
        hotspot_column=hot_col[0],
        hotspot_mm_reads=hot_col[1],
        qpos_frac=_agg(qpos_frac),
    )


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
        ref_nm=_agg([r["nm"] for r in ref_r]),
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
    report["tumor"] = profile_sample(bt, a.chrom, a.pos, a.ref, a.alt)
    report["tumor"]["local_context"] = local_context_profile(bt, a.chrom, a.pos, a.ref, a.alt)
    bt.close()
    bn = bam_access.open_normal()
    report["normal"] = profile_sample(bn, a.chrom, a.pos, a.ref, a.alt)
    report["normal"]["local_context"] = local_context_profile(bn, a.chrom, a.pos, a.ref, a.alt)
    bn.close()
    # crude error-model tail: per-read chance the alt base is a sequencing error,
    # taken from alt BQ mean (Q40.9 ~ 8e-5); Poisson-approx binomial SF
    report["somatic_check"] = dict(
        tumor_vaf=report["tumor"]["vaf_from_reads"], tumor_alt=report["tumor"]["alt_count"],
        normal_vaf=report["normal"]["vaf_from_reads"], normal_alt=report["normal"]["alt_count"],
        normal_depth=report["normal"]["primary_depth"])
    n = report["tumor"]["primary_depth"]
    bq_alt = report["tumor"]["alt_baseq"]["mean"]
    p_err = None
    if bq_alt is not None:
        p_err = pow(10, -bq_alt / 10.0)
        report["somatic_check"]["poisson_approx_p_altcount_vs_BQerror"] = \
            float(_binom_sf_lower_tail_zero(report["tumor"]["alt_count"], p_err, n))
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
