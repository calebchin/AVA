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


def extra_analysis(bam, chrom, pos1, ref, alt):
    """Custom additions for VAR0252:
    - baseline NM / end_dist / mapq distributions for REF reads (vs alt reads)
    - alt-read detail: qpos position within read, read length, MD mismatch profile,
      fragment starts and mate positions
    - window mismatch share: for reads carrying the ALT, how many of their mismatches
      (from MD) fall within +/-100bp of the locus vs the whole read, to see if the alt
      sits inside a locally misaligned stretch shared by many reads.
    """
    pos0 = pos1 - 1
    out = {}
    # --- site-level read records with qpos ---
    recs = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            md = None
            try:
                md = aln.get_tag("MD")
            except KeyError:
                pass
            recs.append(dict(qname=aln.query_name, base=aln.query_sequence[qpos].upper(),
                             is_rev=aln.is_reverse, qpos=qpos, qlen=aln.query_length,
                             mapq=aln.mapping_quality, ref_start=int(aln.reference_start),
                             ref_end=int(aln.reference_end), nm=aln.get_tag("NM"),
                             md=md, cig=aln.cigarstring))
    # --- MD mismatch positions for window analysis ---
    win0, win1 = max(0, pos0 - 100), pos0 + 101
    def md_mismatch_positions(aln):
        try:
            md = aln.get_tag("MD")
        except KeyError:
            return None
        cig = aln.cigartuples
        if not cig:
            return None
        rpos = aln.reference_start
        qpos = 0
        mm = []
        for op, ln in cig:
            if op == 0 or op == 7 or op == 8:  # M/=/X advance both
                rpos += ln; qpos += ln
            elif op == 1:  # I
                qpos += ln
            elif op == 4:  # S
                qpos += ln
            elif op == 2:  # D
                mm.append(rpos); rpos += ln
            elif op == 3:
                rpos += ln
        # parse MD string for mismatch positions
        import re
        rp = aln.reference_start
        for tok in re.findall(r"(\d+)|([ACGTacgt])|(\^[A-Za-z]+)", md):
            if tok[0]:
                rp += int(tok[0])
            elif tok[1]:
                mm.append(rp); rp += 1
            elif tok[2]:
                rp += len(tok[2])
        return mm

    ref_recs = [r for r in recs if r["base"] == ref.upper()]
    alt_recs = [r for r in recs if r["base"] == alt.upper()]
    out["ref_nm"] = _agg([r["nm"] for r in ref_recs])
    out["ref_end_dist"] = _agg([min(r["qpos"], r["qlen"] - 1 - r["qpos"]) for r in ref_recs])
    out["ref_qpos"] = _agg([r["qpos"] for r in ref_recs])
    out["alt_qpos"] = _agg([r["qpos"] for r in alt_recs])
    out["ref_readlen"] = _agg([r["qlen"] for r in ref_recs])
    out["site"] = dict(
        ref_reads=[dict(qname=r["qname"], rev=r["is_rev"], qpos=r["qpos"], qlen=r["qlen"],
                        mapq=r["mapq"], start=r["ref_start"], nm=r["nm"]) for r in ref_recs],
        alt_reads=[dict(qname=r["qname"], rev=r["is_rev"], qpos=r["qpos"], qlen=r["qlen"],
                        mapq=r["mapq"], start=r["ref_start"], nm=r["nm"], md=r["md"],
                        cig=r["cig"]) for r in alt_recs])
    # mate info for alt reads
    mates = []
    for r in recs:
        pass
    for r in alt_recs:
        mates.append(dict(qname=r["qname"], start=r["ref_start"], end=r["ref_end"]))
    out["alt_frag"] = mates
    # window mismatch share
    all_reads = list(bam.fetch(chrom, win0, win1))
    mm_by_read = {}
    for aln in all_reads:
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
            continue
        ms = md_mismatch_positions(aln)
        if ms is None:
            continue
        mm_by_read[aln.query_name] = ms
    def shared_mismatch_analysis(recset):
        rows = []
        for r in recset:
            ms = mm_by_read.get(r["qname"])
            if ms is None:
                rows.append(dict(qname=r["qname"], nm=r["nm"], n_mm=None,
                                 mm_in_win=None, starts_near=None))
                continue
            inwin = [p for p in ms if win0 <= p < win1]
            rows.append(dict(qname=r["qname"], nm=r["nm"], n_mm=len(ms),
                             mm_in_win=len(inwin), starts_near=None,
                             mm_positions=inwin[:20]))
        return rows
    out["mm_alt"] = shared_mismatch_analysis(alt_recs)
    out["mm_ref_sample"] = shared_mismatch_analysis(ref_recs[:30])
    # count of reads (any base) with a mismatch within +/-3bp of locus (context noise)
    nmm_ctx = sum(1 for qn, ms in mm_by_read.items()
                  if any(pos0 - 3 <= p <= pos0 + 3 for p in ms))
    out["reads_with_mm_within3bp"] = nmm_ctx
    out["n_reads_with_md"] = len(mm_by_read)
    return out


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
    report["tumor_extras"] = extra_analysis(bt, a.chrom, a.pos, a.ref, a.alt)
    bt.close()
    bn = bam_access.open_normal()
    report["normal"] = profile_sample(bn, a.chrom, a.pos, a.ref, a.alt)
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
    print(f"# per-read alt table ({len(report['tumor']['alt_read_table'])} tumor rows) is in the --out JSON if you need it.")


if __name__ == "__main__":
    main()
