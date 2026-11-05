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
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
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
                              qname=aln.query_name, is_read1=bool(aln.is_read1),
                              qlen=aln.query_length, qpos=qpos,
                              mate_start=int(aln.next_reference_start) if aln.next_reference_start >= 0 else None,
                              tlen=int(aln.template_length) if aln.template_length is not None else None,
                              cigartuples=list(aln.cigartuples or []),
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

    # ---- VAR0186 custom-deep features (added by adjudicator) ----
    # 1) fragment identity: distinct query names among alt reads (mate overlap check)
    alt_qnames = [r["qname"] for r in alt_r if r["qname"]]
    from collections import Counter
    qn_counts = Counter(alt_qnames)
    feats["deep_distinct_alt_qnames"] = len(qn_counts)
    feats["deep_alt_qnames_with_both_mates"] = sum(1 for v in qn_counts.values() if v >= 2)
    feats["deep_alt_reads_by_read1_read2"] = dict(
        r1=sum(1 for r in alt_r if r["is_read1"]), r2=sum(1 for r in alt_r if not r["is_read1"]))
    # 2) NM baseline on ref reads (same pileup column)
    feats["deep_ref_nm"] = _agg([r["nm"] for r in ref_r])
    feats["deep_ref_nm_hist"] = dict(Counter(r["nm"] for r in ref_r))
    feats["deep_alt_nm_hist"] = dict(Counter(r["nm"] for r in alt_r))
    # 3) per-alt-read extended table
    feats["deep_alt_read_detail"] = [
        dict(qname=r["qname"], strand=("-" if r["is_rev"] else "+"), bq=r["bq"],
             mapq=r["mapq"], qlen=r["qlen"], qpos_index=r["qpos"], end_dist=r["end_dist"],
             nm=r["nm"], ref_start=r["ref_start"], mate_start=r["mate_start"], tlen=r["tlen"],
             cigar="".join(f"{l}{'MIDNSHP=X'[op]}" for op, l in r["cigartuples"]))
        for r in alt_r[:200]]
    # 4) local-consensus mismatch scan +-50bp: count per-read deviations vs column majority
    w0, w1 = pos0 - 50, pos0 + 51
    col_mism = {}  # qname -> deviations in window
    col_seen = {}  # qname -> columns observed in window
    for col in bam.pileup(chrom, w0, w1, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        bases = [pr.alignment.query_sequence[pr.query_position].upper()
                 for pr in col.pileups
                 if pr.query_position is not None and pr.alignment.query_sequence is not None]
        if len(bases) < 10:
            continue
        cb, cn = Counter(bases).most_common(1)[0]
        if cn < 0.7 * len(bases):
            continue  # skip ambiguous columns (possible real variant / indel)
        for pr in col.pileups:
            if pr.query_position is None or pr.alignment.query_sequence is None:
                continue
            b = pr.alignment.query_sequence[pr.query_position].upper()
            qn = pr.alignment.query_name
            col_seen.setdefault(qn, set()).add(p)
            if b != cb:
                col_mism.setdefault(qn, set()).add(p)
    def _dev(rlist):
        ds, ns = [], []
        for r in rlist:
            qn = r["qname"]
            n = len(col_seen.get(qn) or ())
            ns.append(n)
            ds.append(len(col_mism.get(qn) or ()))
        return _agg(ds), _agg(ns)
    alt_dev, alt_cover = _dev(alt_r)
    ref_dev, ref_cover = _dev(ref_r)
    feats["deep_alt_local_mismatch_in_50bp_win"] = alt_dev
    feats["deep_alt_local_coverage_in_win"] = alt_cover
    feats["deep_ref_local_mismatch_in_50bp_win"] = ref_dev
    feats["deep_ref_local_coverage_in_win"] = ref_cover
    # 5) alt start position spread
    feats["deep_alt_start_spread_minmax"] = [
        min(r["ref_start"] for r in alt_r), max(r["ref_start"] for r in alt_r)] if alt_r else []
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
