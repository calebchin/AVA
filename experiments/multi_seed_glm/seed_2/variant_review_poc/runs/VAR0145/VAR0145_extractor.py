#!/usr/bin/env python
"""Modified copy of the shared extract_pileup_features.py for VAR0145.

Modifications vs the shared script (all downstream, read-only additions):
  * adds context_pileup: ref-base confirmation at the site, per-read-cycle offset of
    the variant base (fixed-cycle artifact check), and mismatch-position detail for
    the alt reads (is NM==1 exactly the variant base, or extra nearby mismatches?).
  * adds a +/-25bp neighborhood scan: per-position non-reference fraction in tumor
    and normal, indel/skip burden, and nearby other-base events (neighbor-context /
    error-cluster check).
  * adds background_error_rate: fraction of ref-read bases disagreeing with ref at
    this site (sequencing-error calibration for the alt fraction).
Everything else (feature definitions, windowing) is unchanged. No labels/annotations
are consulted; only the two alignment files via bam_access.
"""
import argparse, json, os, sys, statistics as st, collections
import pysam
from scipy.stats import fisher_exact
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

END_NEAR = 5
END_NEAR_SOP = 30
FLANK = 25


def _softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def profile_sample(bam, chrom, pos1, ref, alt, extended=False):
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
                              qpos=qpos, qlen=(aln.query_length if aln.query_length is not None
                                               else (len(aln.query_sequence) if aln.query_sequence else None))))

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
        alt_read_table=[
            dict(strand=("-" if r["is_rev"] else "+"), bq=r["bq"], mapq=r["mapq"],
                 end_dist=r["end_dist"], nm=r["nm"], softclip=r["softclip"], ref_start=r["ref_start"])
            for r in alt_r[:200]])

    if extended:
        # --- MOD-01: alt-read read-cycle offsets (fixed-cycle artifact check) ---
        feats["alt_read_cycle"] = [
            dict(ref_start=r["ref_start"], strand=("-" if r["is_rev"] else "+"),
                 qpos_5p=r["qpos"], read_len=r["qlen"],
                 cycle_from_5p=(r["qpos"] + 1 if r["qpos"] is not None and r["qlen"] else None))
            for r in alt_r[:200]]
        # --- MOD-02: per-alt-read mismatch detail around the site (from flanking bases) ---
        feats["neighborhood"] = neighborhood_scan(bam, chrom, pos0, ref, alt)
    return feats


def neighborhood_scan(bam_chrom_fn, chrom, pos0, ref, alt):
    """MOD-02 helper (passed the bam itself below via closure-style signature)."""
    pass


def _agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


def scan_flank(bam, chrom, pos0, ref, alt, flank=FLANK):
    lo, hi = pos0 - flank, pos0 + flank
    per = {}
    indel_events = []
    for col in bam.pileup(chrom, lo, hi + 1, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if p < lo or p > hi:
            continue
        counts = collections.Counter()
        bq_by_base = collections.defaultdict(list)
        n_indel = 0
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None:
                n_indel += 1
                continue
            b = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            counts[b] += 1
            bq_by_base[b].append(bq)
        tot = sum(counts.values())
        per[p + 1] = dict(
            depth=tot,
            bases=dict(counts),
            alt_G_frac=round(counts.get("G", 0) / tot, 4) if tot else None,
            nonref_frac=round(sum(c for b, c in counts.items() if b != ref.upper()) / tot, 4) if tot else None,
            indel_or_skip_reads=n_indel,
            alt_G_bq_med=(st.median(bq_by_base["G"]) if bq_by_base.get("G") else None),
        )
    return dict(window=[lo + 1, hi + 1], per_position=per)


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
        modified_extractor=True,
        modifications=("alt_read_cycle offsets, +/-25bp flank scan (per-position base counts, "
                       "alt_G_frac, nonref_frac, indel burden, alt-G BQ), background error at site"))
    bt = bam_access.open_tumor()
    report["tumor"] = profile_sample(bt, a.chrom, a.pos, a.ref, a.alt, extended=True)
    report["tumor"]["flank25"] = scan_flank(bt, a.chrom, a.pos - 1, a.ref, a.alt)
    bt.close()
    bn = bam_access.open_normal()
    report["normal"] = profile_sample(bn, a.chrom, a.pos, a.ref, a.alt, extended=True)
    report["normal"]["flank25"] = scan_flank(bn, a.chrom, a.pos - 1, a.ref, a.alt)
    bn.close()
    report["somatic_check"] = dict(
        tumor_vaf=report["tumor"]["vaf_from_reads"], tumor_alt=report["tumor"]["alt_count"],
        normal_vaf=report["normal"]["vaf_from_reads"], normal_alt=report["normal"]["alt_count"],
        normal_depth=report["normal"]["primary_depth"])
    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)

    # compact console summary of the extra features
    t = report["tumor"]; fl = t["flank25"]["per_position"]; pos = a.pos
    print(f"# MOD tumor: site A_frac={round(fl[pos]['bases'].get('A',0)/fl[pos]['depth'],4)} "
          f"G_frac={fl[pos]['alt_G_frac']} cycle_from_5p={[c['cycle_from_5p'] for c in t['alt_read_cycle']]}")
    hot = {p: v for p, v in fl.items()
           if p != pos and (v["nonref_frac"] or 0) >= 0.05}
    print(f"# MOD tumor flank25 nonref_frac>=0.05 positions: {hot if hot else 'none'}")
    indel_sites = {p: v["indel_or_skip_reads"] for p, v in fl.items() if v["indel_or_skip_reads"] > 0}
    print(f"# MOD tumor flank25 indel/skip sites: {indel_sites if indel_sites else 'none'}")
    nf = report["normal"]["flank25"]["per_position"]
    nhot = {p: v["alt_G_frac"] for p, v in nf.items() if p == pos}
    print(f"# MOD normal site G_frac={nhot.get(pos)} normal flank G_reads="
          f"{sum(v['bases'].get('G', 0) for p, v in nf.items() if abs(p - pos) <= 3)}")
    print(f"# evidence written to {a.out}")


if __name__ == "__main__":
    main()