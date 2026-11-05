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
                              ref_start=int(aln.reference_start), del_or_skip=(qpos is None),
                              qpos=(int(qpos) if qpos is not None else None),
                              qlen=(aln.query_length if aln.query_sequence is not None else None),
                              name=aln.query_name))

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

    # --- VAR0299 additions (custom, this copy only) ---
    # 1) CONTROL: end_dist distribution for REF reads at the same locus. If the
    #    locus itself sits near the ends of typical reads, end-clustering of alt
    #    reads is locus-intrinsic, not an artifact signature.
    ref_ed = [r["end_dist"] for r in ref_r if r["end_dist"] is not None]
    feats["ref_readend_dist"] = _agg(ref_ed)
    feats["ref_frac_within_30bp"] = round(
        sum(1 for d in ref_ed if d <= 30) / len(ref_ed), 3) if ref_ed else None
    feats["ref_frac_within_15bp"] = round(
        sum(1 for d in ref_ed if d <= 15) / len(ref_ed), 3) if ref_ed else None
    feats["alt_frac_within_15bp"] = round(
        sum(1 for d in end_dists if d <= 15) / len(end_dists), 3) if end_dists else None
    # 2) Pair flags + local mismatch window for alt reads.
# 2) Pair flags for alt reads, and a +/-10bp local non-consensus scan.
    alt_pair_info = []
    for col2 in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                           max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col2.reference_pos != pos0:
            continue
        for pr in col2.pileups:
            aln = pr.alignment
            if aln.query_sequence is None or pr.query_position is None:
                continue
            b = aln.query_sequence[pr.query_position].upper()
            if b != alt or aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            # local scan +/-10bp of covered reference around this read: count
            # non-consensus (non-ref) bases in the read at each nearby column
            window = []
            for off in range(-10, 11):
                p0b = pos0 + off
                matched = False
                for colB in bam.pileup(chrom, p0b, p0b + 1, truncate=True,
                                       stepper="nofilter", max_depth=1_000_000,
                                       min_base_quality=0, ignore_overlaps=False):
                    if colB.reference_pos != p0b:
                        continue
                    for prB in colB.pileups:
                        if prB.alignment.query_name != aln.query_name:
                            continue
                        if prB.alignment.is_read2 != aln.is_read2:
                            continue
                        if prB.alignment.reference_start != aln.reference_start:
                            continue
                        if prB.query_position is None:
                            window.append("del")
                        else:
                            bb = prB.alignment.query_sequence[prB.query_position].upper()
                            window.append("." if bb == ref else bb)
                        matched = True
                    break
                if not matched:
                    window.append("nc")  # column outside this read's ref span
            alt_pair_info.append(dict(
                name=aln.query_name, read1=not bool(aln.is_read2),
                proper=aln.is_proper_pair,
                mate_start=(aln.next_reference_start if aln.next_reference_start >= 0 else None),
                mate_rev=aln.mate_is_reverse,
                cigar=(aln.cigarstring or "")[:60],
                window="|".join(window)))
    feats["alt_pair_and_local_window"] = alt_pair_info
    # 3) Per-read query-position detail for ALL primary reads at the site.
    qlens = [r["qlen"] for r in prim if r["qlen"] is not None]
    feats["read_len"] = _agg(qlens)
    feats["all_read_detail"] = [
        dict(base=r["base"], strand=("-" if r["is_rev"] else "+"), bq=r["bq"],
             mapq=r["mapq"], end_dist=r["end_dist"], qpos=r["qpos"], qlen=r["qlen"],
             nm=r["nm"], softclip=r["softclip"], ref_start=r["ref_start"],
             read_name=r["name"])
        for r in prim[:400]]
    # 4) Consensus context: bases observed a few bp on each side of the site
    #    (to check homopolymer / repetitive context near the locus).
    ctx = {}
    for off in (-2, -1, 1, 2):
        p0 = pos0 + off
        b = {}
        for col in bam.pileup(chrom, p0, p0 + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0,
                              ignore_overlaps=False):
            if col.reference_pos != p0:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                if aln.query_sequence is None or pr.query_position is None:
                    continue
                if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                    continue
                bb = aln.query_sequence[pr.query_position].upper()
                b[bb] = b.get(bb, 0) + 1
        ctx[off] = b
    feats["context_5prime_and_3prime"] = ctx
    # 5) Fragment-level redundancy among ref reads (control for distinctStarts)
    feats["ref_distinct_fragment_starts"] = len({r["ref_start"] for r in ref_r})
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
