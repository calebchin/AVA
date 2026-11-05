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
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")  # MOD: helper lives in shared scripts dir (read-only use)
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


# ----------------------------- MOD: custom diagnostics -----------------------------
def _mismatch_list(aln):
    """List mismatches {refpos, qpos, ref? unknown, base, bq} relative to read;
    reference base is left out (caller supplies context separately)."""
    out = []
    if aln.query_sequence is None:
        return out
    try:
        pairs = aln.get_aligned_pairs(matches_only=True)
    except Exception:
        return out
    for qp, rp in pairs:
        if qp is None or rp is None:
            continue
        b = aln.query_sequence[qp]
        out.append(dict(refpos=rp + 1, qpos=qp, base=b.upper(),
                        bq=(int(aln.query_qualities[qp]) if aln.query_qualities is not None else None)))
    return out


def custom_probe(bam, chrom, pos1, ref, alt, flank=30):
    """MOD: deeper look at the alt reads and the local systematic-error landscape."""
    pos0 = pos1 - 1
    lo, hi = pos0 - flank, pos0 + flank + 1
    # site-level reads
    site_reads = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            site_reads.append(pr.alignment)
    site_reads = [a for a in site_reads if not (a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail)]

    aln_seqs = {}
    def refbase_at(rp, default=None):
        return aln_seqs.get(rp, default)

    alt_rows = []
    ref_nm = []
    ref_bq_by_strand = {"fwd": [], "rev": []}
    for a in site_reads:
        qpos = None
        # find query position for this site (handles ins/del simply)
        for qp, rp in a.get_aligned_pairs(matches_only=True):
            if rp == pos0:
                qpos = qp
                break
        if qpos is None:
            for qp, rp in a.get_aligned_pairs(matches_only=False):
                if rp == pos0:
                    qpos = qp
                    break
        base = bq = None
        if qpos is not None and a.query_sequence is not None:
            base = a.query_sequence[qpos].upper()
            if a.query_qualities is not None:
                bq = int(a.query_qualities[qpos])
        qlen = a.query_length or len(a.query_sequence) if a.query_sequence is not None else None
        try:
            nm = int(a.get_tag("NM"))
        except KeyError:
            nm = None
        fwd = not a.is_reverse
        d5 = qpos if qpos is not None else None
        d3 = (qlen - 1 - qpos) if (qpos is not None and qlen) else None
        is_alt = base == alt.upper()
        if not is_alt and base is not None:
            if nm is not None:
                ref_nm.append(nm)
            if bq is not None:
                ref_bq_by_strand["fwd" if fwd else "rev"].append(bq)
        if is_alt:
            mm = [m for m in _mismatch_list(a) if m["bq"] is None or m["bq"] < 30]
            mm_lt30 = sorted(mm, key=lambda m: m["bq"] if m["bq"] is not None else 99)[:12]
            alt_rows.append(dict(
                qname=a.query_name, fwd=fwd, read1=bool(a.is_read1), bq=bq, mapq=int(a.mapping_quality),
                nm=nm, ref_len=qlen, dist5=d5, dist3=d3,
                start=int(a.reference_start), end=int(a.reference_end), mate_start=int(a.next_reference_start),
                cycle=(round(qpos / (qlen - 1), 3) if (qpos is not None and qlen and qlen > 1) else None),
                mism_bq_lt30=[dict(p=m["refpos"] - pos1, base=m["base"], bq=m["bq"]) for m in mm_lt30],
            ))

    # window scan: local error landscape, ±flank
    win = []
    for col in bam.pileup(chrom, lo, hi, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        rp = col.reference_pos
        cnt = {}
        lowq_mis_fwd = lowq_mis_rev = 0
        fwd_dep = rev_dep = 0
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or a.query_sequence is None:
                continue
            b = a.query_sequence[qp].upper()
            bqq = int(a.query_qualities[qp]) if a.query_qualities is not None else None
            cnt[b] = cnt.get(b, 0) + 1
            if not a.is_reverse:
                fwd_dep += 1
            else:
                rev_dep += 1
            if bqq is None:
                continue
        # consensus = dominant base
        if not cnt:
            continue
        dom = max(cnt, key=cnt.get)
        if cnt.get(dom, 0) < 0.3 * sum(cnt.values()):
            dom = None
        if dom is None:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or a.query_sequence is None:
                continue
            b = a.query_sequence[qp].upper()
            bqq = int(a.query_qualities[qp]) if a.query_qualities is not None else None
            if b != dom and bqq is not None and bqq < 20:
                if not a.is_reverse:
                    lowq_mis_fwd += 1
                else:
                    lowq_mis_rev += 1
        win.append(dict(pos=rp + 1 - pos1, dom=dom, depth=len(col.pileups), fwd=fwd_dep, rev=rev_dep,
                        lowq_err_f=lowq_mis_fwd, lowq_err_r=lowq_mis_rev,
                        nT_f=sum(1 for pr in col.pileups if pr.query_position is not None
                                 and pr.alignment.query_sequence is not None
                                 and pr.alignment.query_sequence[pr.query_position].upper() == "T"
                                 and not pr.alignment.is_reverse),
                        ))

    return dict(
        alt_read_detail=alt_rows,
        ref_baseline=dict(
            n_ref_calls=len(ref_nm),
            ref_nm_median=(st.median(ref_nm) if ref_nm else None),
            ref_nm_mean=(round(st.mean(ref_nm), 2) if ref_nm else None),
            ref_nm_ge3=sum(1 for v in ref_nm if v >= 3),
            ref_bq_fwd_median=(st.median(ref_bq_by_strand["fwd"]) if ref_bq_by_strand["fwd"] else None),
            ref_bq_rev_median=(st.median(ref_bq_by_strand["rev"]) if ref_bq_by_strand["rev"] else None),
            ref_bq_lt20_by_strand=dict(fwd=sum(1 for v in ref_bq_by_strand["fwd"] if v < 20),
                                       rev=sum(1 for v in ref_bq_by_strand["rev"] if v < 20)),
        ),
        window_lowq_err=dict(
            flank=flank,
            total_lowq_err_fwd=sum(w["lowq_err_f"] for w in win),
            total_lowq_err_rev=sum(w["lowq_err_r"] for w in win),
            per_pos=[w for w in win],
        ),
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
    report["tumor"] = profile_sample(bt, a.chrom, a.pos, a.ref, a.alt); bt.close()
    bn = bam_access.open_normal()
    report["normal"] = profile_sample(bn, a.chrom, a.pos, a.ref, a.alt); bn.close()
    bt2 = bam_access.open_tumor()   # MOD: custom diagnostics on the tumor
    report["custom_tumor"] = custom_probe(bt2, a.chrom, a.pos, a.ref, a.alt); bt2.close()
    bn2 = bam_access.open_normal()
    report["custom_normal"] = custom_probe(bn2, a.chrom, a.pos, a.ref, a.alt); bn2.close()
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
