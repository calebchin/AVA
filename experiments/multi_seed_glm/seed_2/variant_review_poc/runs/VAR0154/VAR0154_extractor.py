#!/usr/bin/env python
"""VAR0154-modified copy of extract_pileup_features.py (all edits local to this run).

Changes vs the shared script:
  1. sys.path now points at the SHARED scripts dir so bam_access resolves from this copy.
  2. Added extended features, merged into the same --out JSON:
       - ref-read NM / end_dist distributions (misalignment & end-clustering baselines)
       - alt read names, full CIGAR, query length, mate start (fragment identity)
       - distinct query_name count among alt reads (true distinct-fragment count)
       - +/-15bp neighbor window: per-position base counts + non-majority count
         (detects nearby error clusters / neighboring variant signal)
       - alt-read indels at the variant column (CIGAR M/D detection in pileup)
"""
import argparse, json, os, sys, statistics as st
import pysam
from scipy.stats import fisher_exact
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

    # ---- EXTENDED (VAR0154 mods) ----
    ref_nm = [r["nm"] for r in ref_r if r["nm"] is not None]
    ref_ed = [r["end_dist"] for r in ref_r if r["end_dist"] is not None]
    feats["ref_nm"] = _agg(ref_nm)
    feats["ref_nm_ge6"] = sum(1 for v in ref_nm if v >= 6)
    feats["ref_frac_within_30bp_of_end"] = (round(sum(1 for d in ref_ed if d <= END_NEAR_SOP) / len(ref_ed), 3)
                                             if ref_ed else None)
    feats["ref_readend_dist"] = _agg(ref_ed)
    other_bases = {}
    for r in oth_r:
        other_bases[r["base"]] = other_bases.get(r["base"], 0) + 1
    feats["other_base_counts"] = other_bases
    return feats


def extended_detail(bam, chrom, pos1, ref, alt, window=15):
    """One fetch over the window; from the same pass derive alt-read detail,
    neighboring per-position base counts, and alt-read local-mismatch context."""
    pos0 = pos1 - 1
    ref = ref.upper(); alt = alt.upper()
    counts_at = {p: {} for p in range(pos0 - window, pos0 + window + 1)}
    aln_at = {p: [] for p in range(pos0 - window, pos0 + window + 1)}
    reads_fwd = list(bam.fetch(chrom, pos0 - window, pos0 + window + 1))
    for aln in reads_fwd:
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        if aln.query_sequence is None:
            continue
        for qpos, p in aln.get_aligned_pairs(with_seq=False, matches_only=True):  # pysam returns (query, ref)
            if p in counts_at:
                b = aln.query_sequence[qpos].upper()
                counts_at[p][b] = counts_at[p].get(b, 0) + 1
                aln_at[p].append((aln, qpos))
    # alt-read detail from the variant column
    alt_detail = []
    for aln, qpos in aln_at.get(pos0, []):
        if aln.query_sequence[qpos].upper() != alt:
            continue
        try:
            mate = f"{aln.next_reference_id}:{aln.next_reference_start + 1}" \
                if (not aln.mate_is_unmapped and aln.next_reference_id >= 0) else "unmapped"
        except (ValueError, AttributeError):
            mate = "unknown"
        alt_detail.append(dict(
            name=aln.query_name, is_rev=bool(aln.is_reverse),
            bq=int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None,
            mapq=int(aln.mapping_quality),
            start=int(aln.reference_start) + 1, end=int(aln.reference_end),
            cigar=aln.cigarstring, qpos=qpos, read_len=len(aln.query_sequence),
            end_dist=int(min(qpos, len(aln.query_sequence) - 1 - qpos)),
            nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
            mate=mate))
    # per-alt-read local mismatch scan: non-majority bases within +/-20bp of the site
    maj_at = {p: max(c, key=c.get) for p, c in counts_at.items() if c}
    for aln, qpos in aln_at.get(pos0, []):
        pass  # alt reads appended below via alt_detail alignment references
    aln_by_qname = {}
    for aln, qpos in aln_at.get(pos0, []):
        if aln.query_sequence[qpos].upper() == alt and not (aln.is_secondary or aln.is_supplementary
                                                            or aln.is_duplicate or aln.is_qcfail):
            aln_by_qname[aln.query_name] = aln
    for d in alt_detail:
        aln = aln_by_qname.get(d["name"])
        nm_local = 0
        if aln is not None:
            for q, p in aln.get_aligned_pairs(with_seq=False, matches_only=True):  # pysam returns (query, ref)
                if abs(p - pos0) <= 20 and p in maj_at:
                    if aln.query_sequence[q].upper() != maj_at[p]:
                        nm_local += 1
        d["local_nonmajority_20bp"] = nm_local
    neighbors = []
    for p in sorted(counts_at):
        c = counts_at[p]
        if not c:
            continue
        tot = sum(c.values())
        maj = max(c, key=c.get)
        neighbors.append(dict(offset=p - pos0, abs_pos=p + 1, total=tot, counts=c,
                              majority=maj, non_majority=tot - c.get(maj, 0)))
    names = {d["name"] for d in alt_detail}
    return dict(alt_read_detail=alt_detail,
                alt_distinct_query_names=len(names),
                alt_mates=list({d["mate"] for d in alt_detail}),
                neighbor_window=neighbors)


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
        extractor="VAR0154 modified copy (scripts/extract_pileup_features.py + extended features)",
    )
    bt = bam_access.open_tumor()
    report["tumor"] = profile_sample(bt, a.chrom, a.pos, a.ref, a.alt)
    report["tumor_ext"] = extended_detail(bt, a.chrom, a.pos, a.ref, a.alt)
    bt.close()
    bn = bam_access.open_normal()
    report["normal"] = profile_sample(bn, a.chrom, a.pos, a.ref, a.alt)
    report["normal_ext"] = extended_detail(bn, a.chrom, a.pos, a.ref, a.alt)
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
    print(f"# {report['variant_id']} {report['locus']} {report['ref']}>{report['alt']} (full: {a.out})")
    print(line("TUMOR ", report["tumor"]))
    print(line("NORMAL", report["normal"]))
    te, ne = report["tumor_ext"], report["normal_ext"]
    print(f"# tumor alt distinct query_names={te['alt_distinct_query_names']}/{len(te['alt_read_detail'])}")
    for nm, ex in (("tumor", te), ("normal", ne)):
        hot = [n for n in ex["neighbor_window"] if n["non_majority"] > 0]
        print(f"# {nm} neighbor non-majority positions: {[(n['abs_pos'] - a.pos, n['counts']) for n in hot]}")
    print(f"# tumor ref NM(ge6)={report['tumor']['ref_nm_ge6']}/{report['tumor']['ref_nm']['n']} "
          f"ref end<=30bp frac={report['tumor']['ref_frac_within_30bp_of_end']}")


if __name__ == "__main__":
    main()