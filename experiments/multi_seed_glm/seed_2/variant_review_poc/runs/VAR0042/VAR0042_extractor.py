#!/usr/bin/env python
"""Modified copy of extract_pileup_features.py for VAR0042 adjudication.

Changes vs the shared script (documented per task instructions):
  1. Added REF-read comparators for every alt-read feature that could be
     locus-global rather than alt-specific: ref read-end distance agg +
     frac within 5/30 bp of end, ref NM agg, ref distinct fragment starts,
     ref duplicate count, ref read length agg.
  2. Added MD-tag mismatch signatures: per read the list of mismatched
     reference positions, plus an alt-reads-vs-ref-reads comparison of
     whether alt reads share an identical extra-mismatch signature
     (misalignment/mappability artifact signature) or scattered unique ones.
  3. Added a +/-30 bp local pileup window in tumor and normal (primary,
     non-dup, non-qcfail reads): per-position base counts, so neighboring
     candidate mismatches, homopolymer/run context, and local base
     composition around the locus are visible.
  4. Added read-length agg for alt reads (to sanity-check end-distance
     interpretation) and alt-read per-position distribution stats.
All original features and the original output schema are preserved; new
keys are added under "extra_features" / "window_pileup".
"""
import argparse, json, os, sys, statistics as st
import pysam
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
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


def _md_mismatch_positions(aln):
    """Reference positions of mismatches (from MD tag, excluding dels)."""
    try:
        md = aln.get_tag("MD")
    except KeyError:
        return None, None
    if not isinstance(md, str):
        return None, None
    out = []
    num = ""
    i = 0
    cur_ref = aln.reference_start
    dels = []
    for ch in md:
        if ch.isdigit():
            num += ch
        else:
            if num:
                cur_ref += int(num)
                num = ""
            if ch == "^":
                # deletion: consume following letters
                continue
            if ch.isalpha():
                if ch != "N":  # N in MD means no-call on ref, still a mismatch-ish
                    out.append(cur_ref)
                cur_ref += 1
    if num:
        pass
    return out, len(md)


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
            mdl, _ = _md_mismatch_positions(aln)
            reads.append(dict(base=base, bq=bq, mapq=int(aln.mapping_quality),
                              is_rev=bool(aln.is_reverse), end_dist=end_dist, nm=nm,
                              softclip=_softclip_len(aln), is_dup=bool(aln.is_duplicate),
                              is_secondary=bool(aln.is_secondary), is_supp=bool(aln.is_supplementary),
                              is_qcfail=bool(aln.is_qcfail), proper_pair=bool(aln.is_proper_pair),
                              ref_start=int(aln.reference_start), del_or_skip=(qpos is None),
                              qpos=qpos, qlen=(aln.query_length if aln.query_length else None),
                              md_mismatch_pos=mdl))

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

    # ---- NEW: ref-read comparators ----
    ref_end_dists = [r["end_dist"] for r in ref_r if r["end_dist"] is not None]
    ref_nm = [r["nm"] for r in ref_r if r["nm"] is not None]
    alt_qlen = [r["qlen"] for r in alt_r if r["qlen"] is not None]
    ref_qlen = [r["qlen"] for r in ref_r if r["qlen"] is not None]

    # ---- NEW: MD mismatch signatures ----
    def sig(r):
        ps = r["md_mismatch_pos"]
        if ps is None:
            return None
        return tuple(sorted(ps))
    alt_sigs = [sig(r) for r in alt_r if sig(r) is not None]
    ref_sigs = [sig(r) for r in ref_r if sig(r) is not None]
    sig_counts = Counter(alt_sigs)
    shared_altsig_n = max(sig_counts.values()) if sig_counts else 0
    # number of alt reads whose mismatch signature is identical to >=1 REF read's signature
    ref_sig_set = Counter(ref_sigs)
    alt_sig_also_in_ref = sum(c for s, c in sig_counts.items() if s in ref_sig_set)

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

    # ---- NEW extra features ----
    extra = dict(
        ref_readend_dist=_agg(ref_end_dists),
        ref_within_5bp_of_end=sum(1 for d in ref_end_dists if d <= END_NEAR),
        ref_within_30bp_of_end=sum(1 for d in ref_end_dists if d <= END_NEAR_SOP),
        ref_frac_near_end=round(sum(1 for d in ref_end_dists if d <= END_NEAR) / len(ref_end_dists), 3) if ref_end_dists else None,
        ref_frac_near_end_30=round(sum(1 for d in ref_end_dists if d <= END_NEAR_SOP) / len(ref_end_dists), 3) if ref_end_dists else None,
        ref_nm=_agg(ref_nm),
        ref_nm_dist=dict(sorted(Counter(ref_nm).items())),
        alt_nm_dist=dict(sorted(Counter([r["nm"] for r in alt_r if r["nm"] is not None]).items())),
        ref_readlen=_agg(ref_qlen), alt_readlen=_agg(alt_qlen),
        ref_distinct_fragment_starts=len({r["ref_start"] for r in ref_r}),
        ref_duplicate_reads=sum(1 for r in reads if r["base"] == ref and r["is_dup"]),
        alt_md_signatures=dict((str(":".join(map(str, s))) if s else "none", c) for s, c in sig_counts.most_common(10)),
        alt_most_common_signature_read_share=round(shared_altsig_n / len(alt_sigs), 3) if alt_sigs else None,
        alt_sig_also_seen_in_ref_reads=alt_sig_also_in_ref,
        alt_qpos=_agg([r["qpos"] for r in alt_r if r["qpos"] is not None]),
        ref_qpos=_agg([r["qpos"] for r in ref_r if r["qpos"] is not None]),
    )
    return feats, extra


def window_pileup(bam, chrom, pos1, half=30):
    """Per-position base composition over [pos-half, pos+half], primary non-dup reads."""
    pos0 = pos1 - 1
    lo, hi = max(0, pos0 - half), pos0 + half + 1
    rows = []
    acgt = ("A", "C", "G", "T")
    for col in bam.pileup(chrom, lo, hi, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        counts = Counter()
        d = 0
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qpos].upper()
            counts[b] += 1
            d += 1
        rows.append(dict(pos=col.reference_pos + 1, depth=d,
                         A=counts.get("A", 0), C=counts.get("C", 0),
                         G=counts.get("G", 0), T=counts.get("T", 0),
                         oth=d - sum(counts.get(b, 0) for b in acgt)))
    return rows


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
        note="Modified extractor copy (VAR0042_extractor.py): adds ref comparators, MD mismatch signatures, +/-30bp window pileup.",
    )
    bt = bam_access.open_tumor()
    ft, ext = profile_sample(bt, a.chrom, a.pos, a.ref, a.alt)
    report["tumor"] = dict(ft, extra_features=ext)
    report["tumor"]["window_pileup"] = window_pileup(bt, a.chrom, a.pos)
    bt.close()
    bn = bam_access.open_normal()
    fn, extn = profile_sample(bn, a.chrom, a.pos, a.ref, a.alt)
    report["normal"] = dict(fn, extra_features=extn)
    report["normal"]["window_pileup"] = window_pileup(bn, a.chrom, a.pos)
    bn.close()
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
    for s in ("tumor", "normal"):
        e = report[s]["extra_features"]
        print(f"  {s}: refNearEnd30={e['ref_within_30bp_of_end']}/{s and report[s]['ref_count']} "
              f"refFrac30={e['ref_frac_near_end_30']} refNM={e['ref_nm']} refLen={e['ref_readlen']['median']} "
              f"altLen={e['alt_readlen']['median']} altQpos(med)={e['alt_qpos']['median']} "
              f"topAltMDshare={e['alt_most_common_signature_read_share']} altSigInRef={e['alt_sig_also_seen_in_ref_reads']}")


if __name__ == "__main__":
    main()