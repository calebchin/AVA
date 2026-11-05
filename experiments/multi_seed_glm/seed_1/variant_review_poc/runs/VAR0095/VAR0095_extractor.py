#!/usr/bin/env python
"""VAR0095 extension of the shared pileup feature extractor.

Copied from scripts/extract_pileup_features.py and extended locally (shared
script untouched) to add features I judge relevant for a 1-alt-read candidate:
  - NM / MAPQ distribution of the PRIMARY REF reads in the same sample
    (is the alt read's NM=8 / MQ=41 atypical for this locus?)
  - per-read mismatch map of the alt read (mismatch count in +/-20bp around
    the site, its BQ at the site vs its mean BQ over aligned bases)
  - background error context in the tumor: count of low-BQ (<20) mismatches
    to the per-column consensus across a +/-50bp window among primary reads
  - full record of the alt read: qname, strand, CIGAR, mate, start/end
Base profile_sample, END_NEAR/END_NEAR_SOP and report formatting are unchanged
from the original; extras are added as new keys: samples[*]["ref_read_quality_context"],
samples[*]["alt_read_detail"], samples[*]["window_noise_50bp"].
"""
import argparse, json, os, sys, statistics as st
from collections import Counter
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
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


# --- NEW: extras added on top of the original feature set -------------------

def build_consensus(bam, chrom, lo, hi):
    """Per-column consensus base / ref-estimate from high-BQ (>=25) primary reads."""
    cons = {}
    for col in bam.pileup(chrom, lo, hi, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0,
                          ignore_overlaps=False):
        rpos = col.reference_pos
        if rpos is None or not (lo <= rpos < hi):
            continue
        votes = Counter()
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if qpos is None or aln.query_sequence is None or aln.query_qualities is None:
                continue
            if int(aln.query_qualities[qpos]) >= 25:
                votes[aln.query_sequence[qpos].upper()] += 1
        if votes:
            cons[rpos] = votes.most_common(1)[0][0]
    return cons


def window_noise(bam, chrom, pos0, window=50, consensus=None):
    """Low-BQ mismatch burden among primary reads across +/-window bp."""
    lo, hi = max(0, pos0 - window), pos0 + window + 1
    if consensus is None:
        consensus = build_consensus(bam, chrom, lo, hi)
    low_bq_mismatches = 0
    bqs = []
    for col in bam.pileup(chrom, lo, hi, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0,
                          ignore_overlaps=False):
        rpos = col.reference_pos
        if rpos is None or not (lo <= rpos < hi) or rpos not in consensus:
            continue
        ref_base = consensus[rpos]
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if qpos is None or aln.query_sequence is None or aln.query_qualities is None:
                continue
            b = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos])
            if b != ref_base and bq < 20:
                low_bq_mismatches += 1
                bqs.append(bq)
    n_cols = len([c for c in consensus if c not in (pos0 - window - 1,)]) or 1
    return dict(window_bp=window, columns_with_consensus=len(consensus),
                low_bq_mismatches=low_bq_mismatches,
                low_bq_mismatches_per_column=round(low_bq_mismatches / n_cols, 3),
                median_bq_of_low_bq_mismatches=float(st.median(bqs)) if bqs else None)


def alt_read_detail(prs, pos0, consensus):
    rows = []
    for pr in prs:
        aln = pr.alignment
        qpos = pr.query_position
        if qpos is None or aln.query_sequence is None:
            continue
        if aln.query_sequence[qpos].upper() != "G":
            continue
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        seq = aln.query_sequence
        quals = aln.query_qualities
        bq = int(quals[qpos]) if quals is not None else None
        mean_bq = round(float(st.mean(list(quals))), 2) if quals is not None else None
        mism_20 = mism_total = 0
        mism_lowbq_20 = 0
        for (qp2, rpos) in aln.get_aligned_pairs(matches_only=True):
            if rpos is None or qp2 is None or rpos not in consensus:
                continue
            bq2 = int(quals[qp2]) if quals is not None else None
            if seq[qp2].upper() != consensus[rpos]:
                mism_total += 1
                if abs(rpos - pos0) <= 20:
                    mism_20 += 1
                    if bq2 is not None and bq2 < 20:
                        mism_lowbq_20 += 1
        detail = dict(
            qname=aln.query_name, strand=("-" if aln.is_reverse else "+"),
            bq_at_site=bq, mean_read_bq=mean_bq,
            mapq=int(aln.mapping_quality),
            nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
            cigar=aln.cigarstring, ref_start=int(aln.reference_start),
            ref_end=int(aln.reference_end), read_len=len(seq),
            end_dist=min(qpos, len(seq) - 1 - qpos),
            mismatches_within_20bp_of_site=mism_20,
            low_bq_mismatches_within_20bp=mism_lowbq_20,
            mismatches_total_vs_consensus=mism_total,
            low_bq_bases_in_read=sum(1 for q in quals if int(q) < 20) if quals is not None else None,
            mate_start=None, is_proper_pair=bool(aln.is_proper_pair),
        )
        try:
            ms = aln.mate_reference_start
            detail["mate_start"] = int(ms) if ms is not None else None
        except (ValueError, AttributeError):
            pass
        rows.append(detail)
    return rows


def _op_offsets(ct, seqlen):
    return ()  # unused placeholder


def ref_read_dists(prs, ref):
    nm, mq = [], []
    for pr in prs:
        aln = pr.alignment
        qpos = pr.query_position
        if qpos is None or aln.query_sequence is None:
            continue
        if aln.query_sequence[qpos].upper() != ref:
            continue
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        try:
            nm.append(int(aln.get_tag("NM")))
        except KeyError:
            pass
        mq.append(int(aln.mapping_quality))
    return dict(nm=_agg(nm), mapq=_agg(mq),
                reads_with_mapq_below_max=sum(1 for m in mq if m < 60))
# --- end new ---------------------------------------------------------------


def profile_sample(bam, chrom, pos1, ref, alt):
    pos0 = pos1 - 1
    ref = ref.upper(); alt = alt.upper()
    reads = []
    collected_prs = []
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
            collected_prs.append(pr)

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
        from scipy.stats import fisher_exact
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
    # NEW features (consensus estimated from high-BQ reads at the site itself)
    site_consensus = {pos0: ref}
    feats["ref_read_quality_context"] = ref_read_dists(collected_prs, ref)
    feats["alt_read_detail"] = alt_read_detail(collected_prs, pos0,
                                               build_consensus(bam, chrom, max(0, pos0 - 30), pos0 + 31))
    feats["window_noise_50bp"] = window_noise(bam, chrom, pos0, 50)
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
        note=("VAR0095 extended extractor: base features identical to shared script; "
              "added ref_read_quality_context, alt_read_detail, window_noise_50bp"),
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
    print(json.dumps({s: dict(alt_read_detail=report[s]["alt_read_detail"],
                              ref_context=report[s]["ref_read_quality_context"],
                              window_noise=report[s]["window_noise_50bp"])
                      for s in ("tumor", "normal")}, indent=2))


if __name__ == "__main__":
    main()