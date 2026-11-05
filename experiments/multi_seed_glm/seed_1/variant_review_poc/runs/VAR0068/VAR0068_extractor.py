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
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))          # my copy: local scratch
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
    locus_pos0 = pos0
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            qlen = aln.query_length or (len(aln.query_sequence) if aln.query_sequence else None)
            qlen_val = qlen if (qpos is not None and qlen is not None) else None
            pos_frac = (qpos / (qlen - 1)) if (qpos is not None and qlen and qlen > 1) else None
            base = bq = end_dist = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    bq = int(aln.query_qualities[qpos])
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
                              qpos=qpos, qlen=qlen_val, pos_frac=pos_frac,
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

    # --- derived extras (VAR0068 copy) -------------------------------------
    ref_end_dists = [r["end_dist"] for r in ref_r if r["end_dist"] is not None]
    ref_near5 = sum(1 for d in ref_end_dists if d <= END_NEAR)
    ref_near30 = sum(1 for d in ref_end_dists if d <= END_NEAR_SOP)
    alt_names = {r["name"] for r in alt_r}
    alt_pos_frac = _agg([r["pos_frac"] for r in alt_r])
    ref_pos_frac = _agg([r["pos_frac"] for r in ref_r])

    # window mismatch scan: +/-10bp around the locus, count non-locus mismatches
    # against the per-column consensus on reads that carry the ALT at the locus
    w = 10
    win_start, win_end = max(0, pos0 - w), pos0 + w + 1
    cols = {}   # win_pos0 -> {query_name: (base, bq)}
    for col in bam.pileup(chrom, win_start, win_end, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=True):
        wp = col.reference_pos
        d = cols.setdefault(wp, {})
        for pr in col.pileups:
            aln = pr.alignment
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            bq = int(aln.query_qualities[qp]) if aln.query_qualities is not None else 0
            d[aln.query_name] = (aln.query_sequence[qp].upper(), bq)
    extra_mm = []
    locus_col = cols.get(locus_pos0, {})
    for wp in sorted(cols):
        if wp == locus_pos0:
            continue
        d = cols[wp]
        # consensus = majority base among decent-quality observations at this column
        votes = {}
        for b, bq in d.values():
            if bq >= 20:
                votes[b] = votes.get(b, 0) + 1
        if not votes:
            continue
        cons, n_cons = max(votes.items(), key=lambda kv: kv[1])
        if n_cons < 3:
            continue
        for nm_ in alt_names:
            t = d.get(nm_)
            if t is None or t[1] < 20:
                continue
            if t[0] != cons:
                extra_mm.append((nm_, wp, t[0], cons))
    per_read_mm = {}
    for nm_, wp, b, cons in extra_mm:
        per_read_mm[nm_] = per_read_mm.get(nm_, 0) + 1
    extra_mm_vals = [per_read_mm.get(nm_, 0) for nm_ in alt_names]

    # local context: consensus sequence pos-5..pos+5 keyed on actual reference
    # positions (pysam pileup starts at the first overlapped read, so slicing by
    # win_start offset is wrong). NOTE: because pileup spans the full read extent,
    # the extra-mismatch scan above actually covered the ENTIRE span of the
    # overlapping reads, not just +/-10bp -- a stricter scan than intended.
    def _consensus(col_dict):
        votes = {}
        for b, bq in col_dict.values():
            if bq >= 20:
                votes[b] = votes.get(b, 0) + 1
        return max(votes.items(), key=lambda kv: kv[1])[0] if votes else "N"
    ctx = ""
    cidx = {}
    for i, wp in enumerate(sorted(cols)):
        ctx += _consensus(cols[wp])
        cidx[wp] = i
    li = cidx.get(locus_pos0)
    ctx_seq = ctx[li - 5: li + 6] if li is not None else None
    wp_offset = None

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
        derived=dict(
            ref_within_5bp_of_end=ref_near5, ref_within_30bp_of_end=ref_near30,
            ref_frac_near_end_30=round(ref_near30 / len(ref_r), 3) if ref_r else None,
            alt_pos_frac=alt_pos_frac, ref_pos_frac=ref_pos_frac,
            alt_extra_mismatches_reads_span=dict(  # full span of overlapping reads (not just +/-10bp)
                per_read=_agg(extra_mm_vals),
                total=len(extra_mm),
                alt_reads_with_ge1=sum(1 for v in extra_mm_vals if v >= 1),
                alt_reads_with_ge2=sum(1 for v in extra_mm_vals if v >= 2)),
            locus_context_pm5bp=ctx_seq, locus_context_offset=wp_offset,
        ),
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
