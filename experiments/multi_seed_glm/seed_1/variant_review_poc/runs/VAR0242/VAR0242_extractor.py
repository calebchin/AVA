#!/usr/bin/env python
"""Read-level (IGV-equivalent) feature extractor for a single candidate SNV.

VAR0242 copy. Base logic identical to the shared extractor; ADDITIONS by me
(VAR0242 adjudicator), clearly marked below:
  1. alt_frac_along_read        -- fractional position of the alt base within the
                                   read body (position-spread check, complements
                                   end-distance).
  2. alt_window_extra_mismatch  -- for each tumor alt read, how many additional
                                   base disagreements vs the local pileup
                                   consensus within +/-10bp of the locus
                                   (local misalignment / damage-context check).
  3. ref_nm_distribution        -- NM distribution on REF reads (site-noise
                                   baseline: reads carrying only ref should not
                                   be mismatch-heavy).
  4. alt_read_positions_spread  -- distinct (query_start, read-length) pattern
                                   count among alt reads (library-diversity check).
No verdict is emitted; evidence only.
"""
import argparse, json, os, sys, statistics as st
from collections import Counter
import pysam
from scipy.stats import fisher_exact
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")  # helper lives with the shared tools
import bam_access  # open_tumor() / open_normal()

END_NEAR = 5
END_NEAR_SOP = 30
CTX = 10  # my addition: +/-10bp window for local-mismatch context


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
    frac_pos = []  # MY ADDITION 1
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
                if base == alt:  # MY ADDITION 1
                    frac_pos.append(round(qpos / qlen, 3) if qlen else None)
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

    # ---------------- MY ADDITIONS (VAR0242) ----------------
    # 1) fractional along-read position of the alt base (position spread)
    fp = [v for v in frac_pos if v is not None]
    feats["alt_frac_along_read"] = dict(
        n=len(fp), values=fp[:200],
        mean=round(float(st.mean(fp)), 3) if fp else None,
        stdev=round(float(st.pstdev(fp)), 3) if len(fp) > 1 else None,
        n_in_middle_third=sum(1 for v in fp if 1 / 3 <= v <= 2 / 3) if fp else 0)

    # 2) alt reads: additional base disagreements vs pileup consensus in +/-CTX bp
    #    (only runs for the tumor where there are alt reads; consensus per column
    #    = most common base with >=5 reads of support, excluding the hotspot itself)
    alt_key = None
    if n_alt:
        col_counts = {}       # rpos -> Counter of bases
        col_read_bases = {}   # rpos -> {read_key: base}
        for pc in bam.pileup(chrom, max(pos0 - CTX, 0), pos0 + CTX + 1, truncate=False,
                             stepper="nofilter", max_depth=1_000_000,
                             min_base_quality=0, ignore_overlaps=False):
            rpos = pc.reference_pos
            c = Counter(); rb = {}
            for pr in pc.pileups:
                aln = pr.alignment
                qp = pr.query_position
                if qp is None or aln.query_sequence is None:
                    continue
                b = aln.query_sequence[qp].upper()
                c[b] += 1
                rb[(aln.query_name, int(aln.reference_start))] = b
            col_counts[rpos] = c
            col_read_bases[rpos] = rb
        consensus = {rpos: c.most_common(1)[0][0]
                     for rpos, c in col_counts.items() if sum(c.values()) >= 5}
        alt_keys = {k for k, b in col_read_bases.get(pos0, {}).items() if b == alt}
        # identify alt-carrying reads directly from the pos0 column data
        alt_read_keys = alt_keys
        per_read_extra = Counter()
        for rpos in sorted(col_read_bases):
            if rpos == pos0 or rpos not in consensus:
                continue
            for key, b in col_read_bases[rpos].items():
                if key not in alt_read_keys:
                    continue
                if b != consensus[rpos]:
                    per_read_extra[key] += 1
        vals = list(per_read_extra.values())
        # background: per-column disagreement among reads NOT carrying the alt
        bg = []
        for rpos in sorted(col_read_bases):
            if rpos == pos0 or rpos not in consensus:
                continue
            mm = 0; cov = 0
            for key, b in col_read_bases[rpos].items():
                if key in alt_read_keys:
                    continue
                cov += 1
                if b != consensus[rpos]:
                    mm += 1
            if cov:
                bg.append(mm / cov)
        feats["alt_window_extra_mismatch"] = dict(
            window_bp=CTX,
            n_alt_reads_scanned=len(alt_read_keys),
            alt_reads_with_0_extra=(n_alt - len(vals)) if n_alt else None,
            mean=round(float(st.mean(vals)), 3) if vals else 0.0,
            max=int(max(vals)) if vals else 0,
            background_extra_mm_per_col_mean=round(float(st.mean(bg)), 5) if bg else None)
        # 3) NM distribution on REF reads (site-noise baseline)
        feats["ref_nm_distribution"] = dict(Counter(r["nm"] for r in ref_r if r["nm"] is not None))
        # 4) distinct (ref_start, strand) combinations among alt reads
        feats["alt_unique_ref_starts_and_strands"] = len(
            {(r["ref_start"], r["is_rev"]) for r in alt_r})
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

    report = dict(
        variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}", chrom=a.chrom, pos=a.pos,
        ref=a.ref.upper(), alt=a.alt.upper(), genome="GRCh38", coord="1-based",
        end_near_bp=END_NEAR, end_near_sop_bp=END_NEAR_SOP, samples=["tumor", "normal"],
        note=("Feature extractor output only; no verdict. VAR0242 copy: adds "
              "alt_frac_along_read, alt_window_extra_mismatch (+/-10bp consensus scan), "
              "ref_nm_distribution, alt_unique_ref_starts_and_strands."),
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
    extra = ""
    t = report["tumor"]
    if "alt_window_extra_mismatch" in t:
        e = t["alt_window_extra_mismatch"]
        f = t["alt_frac_along_read"]
        extra = (f"\n# EXTRA: altExtraMM(0/+mean/max)={e['alt_reads_with_0_extra']}/"
                 f"{e['mean']}/{e['max']} bgMMperCol={e['background_extra_mm_per_col_mean']} "
                 f"fracAlongRead(mean/sd/mid)={f['mean']}/{f['stdev']}/{f['n_in_middle_third']} "
                 f"refNM={t['ref_nm_distribution']} uniqStartsStrand={t['alt_unique_ref_starts_and_strands']}")
    print(f"# {report['variant_id']} {report['locus']} {report['ref']}>{report['alt']} (full record: {a.out})")
    print(line("TUMOR ", report["tumor"]))
    print(line("NORMAL", report["normal"]))
    print(extra)
    print(f"# per-read alt table ({len(report['tumor']['alt_read_table'])} tumor rows) is in the --out JSON if you need it.")


if __name__ == "__main__":
    main()