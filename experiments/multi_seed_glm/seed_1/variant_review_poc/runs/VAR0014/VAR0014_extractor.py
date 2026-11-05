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
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")  # shared read-only helper dir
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


def window_features(bam, chrom, pos1, ref, alt, window=60):
    """Extra derived features: per-read mismatch map vs reference within +/-window,
    locus sequence context, template identity of alt reads, per-position alt counts."""
    pos0 = pos1 - 1
    lo, hi = pos0 - window, pos0 + window + 1
    # per-read mismatch profiles across the window
    profiles = {}  # qname+strand -> dict
    for col in bam.pileup(chrom, lo, hi, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0,
                          ignore_overlaps=False, fasta=None):
        rp = col.reference_pos
        ref_base = None
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            key = (aln.query_name, aln.is_reverse, aln.reference_start)
            d = profiles.setdefault(key, dict(mismatches={}, covers_site=False, is_alt_read=False))
            if rp == pos0:
                d["covers_site"] = True
                if base == alt.upper():
                    d["is_alt_read"] = True
            if rp != pos0:
                # reference base of this column = most common base among high-BQ reads
                if ref_base is None:
                    counts = {}
                    for pr2 in col.pileups:
                        q2 = pr2.query_position
                        if q2 is None or pr2.alignment.query_sequence is None:
                            continue
                        b2 = pr2.alignment.query_sequence[q2].upper()
                        counts[b2] = counts.get(b2, 0) + 1
                    ref_base = max(counts, key=counts.get) if counts else None
                if base != ref_base:
                    d["mismatches"].setdefault(rp, []).append(bq)
    alt_prof, ref_prof = [], []
    for key, d in profiles.items():
        if not d["covers_site"]:
            continue
        # only keep reads whose column at the site was actually observed (covers_site set
        # even for ref reads); is_alt_read flag distinguishes
        mm = {rp: bqs for rp, bqs in d["mismatches"].items()}
        out_mm = {rp: bqs for rp, bqs in mm.items()
                  if bqs and all(b is not None and b >= 20 for b in bqs)}
        entry = dict(is_alt=d["is_alt_read"], n_mm=len(mm),
                     n_mm_bq20=len(out_mm),
                     mm_positions=sorted(mm.keys()),
                     mm_rel=[rp - pos0 for rp in sorted(mm.keys())],
                     non_variant_mm=[rp - pos0 for rp in sorted(mm.keys()) if rp != pos0])
        (alt_prof if d["is_alt_read"] else ref_prof).append(entry)

    def summ(rows):
        pass

    # simpler summary: alt reads' mismatches excluding the variant position itself
    alt_extra = [r for r in alt_prof if r["non_variant_mm"]]
    ref_prof_summary = dict(
        n=len(ref_prof),
        mean_mm_per_read=round(sum(r["n_mm"] for r in ref_prof) / len(ref_prof), 3) if ref_prof else None,
        frac_with_any_mm=round(sum(1 for r in ref_prof if r["n_mm"] > 0) / len(ref_prof), 3) if ref_prof else None,
        frac_with_extra_mm_excl_site=round(
            sum(1 for r in ref_prof if r["n_mm"] - 1 > 0) / len(ref_prof), 3) if ref_prof else None,
        mean_mm_excl_site_per_read=round(
            sum(max(r["n_mm"] - 1, 0) for r in ref_prof) / len(ref_prof), 3) if ref_prof else None,
    )
    # alt-read mismatch details
    alt_details = [dict(mm_rel=r["mm_rel"], non_variant_mm_rel=r["non_variant_mm"],
                        n_mm=r["n_mm"]) for r in alt_prof]
    alt_mm_excl_site = [len(r["non_variant_mm"]) for r in alt_prof]
    alt_summary = dict(
        n=len(alt_prof),
        alt_reads_with_variant_mismatch=sum(1 for r in alt_prof if pos0 in r["mm_positions"]),
        mean_mm_per_read=round(sum(r["n_mm"] for r in alt_prof) / len(alt_prof), 3) if alt_prof else None,
        mean_mm_excl_site_per_read=round(sum(alt_mm_excl_site) / len(alt_prof), 3) if alt_prof else None,
        alt_reads_with_other_bq20_mismatch=sum(
            1 for k, d in profiles.items() if d["is_alt_read"] and
            any(b is not None and b >= 20 for rp, bqs in d["mismatches"].items() for b in bqs if rp != pos0)),
    )
    # locus sequence context from a consensus of reads (window +/-10), read-derived only
    consensus = {}
    for col in bam.pileup(chrom, pos0 - 10, pos0 + 11, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        counts = {}
        for pr in col.pileups:
            q2 = pr.query_position
            if q2 is None or pr.alignment.query_sequence is None:
                continue
            b2 = pr.alignment.query_sequence[q2].upper()
            bq2 = int(pr.alignment.query_qualities[q2]) if pr.alignment.query_qualities is not None else 0
            if bq2 >= 20:
                counts[b2] = counts.get(b2, 0) + 1
        if counts:
            consensus[col.reference_pos + 1] = max(counts, key=counts.get)
    ctx = "".join(consensus.get(p, "?") for p in range(pos1 - 10, pos1 + 11))
    per_position_alt = {str(p): n for p, n in
                        ((col.reference_pos + 1,
                          sum(1 for pr in col.pileups
                              if pr.query_position is not None and pr.alignment.query_sequence is not None
                              and pr.alignment.query_sequence[pr.query_position].upper() == alt.upper()
                              and (pr.alignment.query_qualities is None or pr.alignment.query_qualities[pr.query_position] >= 20)))
                         for col in bam.pileup(chrom, lo, hi, truncate=False, stepper="nofilter",
                                               max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False))}
    return dict(
        window_bp=window,
        alt_read_mismatch_summary=alt_summary,
        ref_read_mismatch_summary=ref_prof_summary,
        alt_read_mismatch_details=alt_details,
        locus_context_minus10_plus10=ctx,
        context_variant_index=10,
        per_position_alt_count_highbq=per_position_alt,
    )


def template_features(bam, chrom, pos1, ref, alt):
    """Fragment/template identity of supporting reads: distinct QNAMEs, mate offsets."""
    pos0 = pos1 - 1
    names = {}
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            if aln.query_sequence[qpos].upper() == alt.upper():
                names.setdefault(aln.query_name, []).append(dict(
                    is_reverse=aln.is_reverse, is_read1=aln.is_read1, is_read2=aln.is_read2,
                    is_dup=aln.is_duplicate, ref_start=int(aln.reference_start),
                    next_ref_start=int(aln.next_reference_start or -1),
                    tlen=aln.template_length, mapq=int(aln.mapping_quality)))
    frag_info = []
    for qn, segs in names.items():
        frag_info.append(dict(qname_hash=hash(qn) % 10_000_007, n_segments=len(segs), segs=segs))
    return dict(n_supporting_reads=len(names.values().__iter__.__next__()) if False else sum(len(s) for s in names.values()),
                distinct_qnames=len(names),
                qnames_with_both_mates=len([1 for _, s in names.items() if len(s) > 1]),
                fragments=frag_info)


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
    # --- extra derived features (VAR0014 custom copy) ---
    import math
    bt = bam_access.open_tumor()
    report["tumor"]["extra_window"] = window_features(bt, a.chrom, a.pos, a.ref, a.alt)
    report["tumor"]["extra_templates"] = template_features(bt, a.chrom, a.pos, a.ref, a.alt)
    bt.close()
    bn = bam_access.open_normal()
    report["normal"]["extra_window"] = window_features(bn, a.chrom, a.pos, a.ref, a.alt)
    report["normal"]["extra_templates"] = template_features(bn, a.chrom, a.pos, a.ref, a.alt)
    bn.close()
    # binomial expectation of seeing 0 alt reads in normal given tumor VAF
    nt = report["normal"]["primary_depth"] or 0
    vaf = report["tumor"]["vaf_from_reads"]
    p0 = None
    if nt and vaf is not None:
        p0 = (1.0 - vaf) ** nt
    report["extra_notes"] = dict(
        binomial_p_zero_alt_in_normal_given_tumor_vaf=(round(p0, 8) if p0 is not None else None))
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
