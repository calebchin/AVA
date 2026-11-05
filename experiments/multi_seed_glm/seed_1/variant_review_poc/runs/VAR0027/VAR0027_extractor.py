#!/usr/bin/env python
"""VAR0027 modified extractor: shared pileup features PLUS a deep read-level pass.

Modifications vs scripts/extract_pileup_features.py (all additions only; the
shared feature computations are unchanged):
  1. ref-read end-distance baseline + read-length baseline at the locus
     (to judge whether alt end-clustering is actually unusual here);
  2. per-alt-read detail: qname, mate start, mate reverse flag, CIGAR;
  3. mate-collapse check: are any two alt reads mates of the SAME fragment
     (same query name), i.e. one DNA fragment counted as 2 'independent' reads;
  4. +/-100bp window scan: positions nearby (besides the locus) where the ALT
     base is seen, and the max local alt fraction -- detects a local
     misalignment hot-spot or strand/damage neighborhood;
  5. normal sample gets the same deep pass.
Reads only the two alignment files via bam_access. No labels/annotations.
"""
import argparse, json, os, sys, statistics as st
import pysam
from scipy.stats import fisher_exact
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

END_NEAR = 5
END_NEAR_SOP = 30


def _softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def _agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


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
    return feats


def deep_features(bam, chrom, pos1, ref, alt):
    pos0 = pos1 - 1
    alt = alt.upper()

    # ---- window scan +/-100bp: local alt signal near the locus
    win = {}
    for col in bam.pileup(chrom, max(0, pos0 - 100), pos0 + 101, truncate=False,
                          stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        alt_here = tot = 0
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            tot += 1
            if aln.query_sequence[qpos].upper() == alt:
                alt_here += 1
        if tot:
            win[p + 1] = dict(depth=tot, alt=alt_here)
    win_alt_positions = [p1 for p1, d in win.items() if d["alt"] > 0 and p1 != pos1]
    win_max_alt_frac = max((d["alt"] / d["depth"] for d in win.values() if d["depth"] >= 10),
                           default=None)

    # ---- per-read detail at the locus (alt + ref baselines)
    alts = []
    ref_ed, ref_len, ref_bq, alt_ed = [], [], [], []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            qlen = aln.query_length or len(aln.query_sequence)
            d = min(qpos, qlen - 1 - qpos)
            if aln.query_sequence[qpos].upper() == alt:
                alts.append((aln, qpos))
                alt_ed.append(d)
            else:
                ref_ed.append(d)
                ref_len.append(qlen)
                if aln.query_qualities is not None:
                    ref_bq.append(int(aln.query_qualities[qpos]))

    qnames = [a.query_name for a, _ in alts]
    same_qname_pair = len(qnames) != len(set(qnames))
    same_fragment_pair = any(
        b.query_name == a.query_name for i, (a, _) in enumerate(alts)
        for j, (b, _) in enumerate(alts) if i < j)

    alt_read_table = [dict(
        qname=a.query_name, strand=("-" if a.is_reverse else "+"),
        bq=int(a.query_qualities[qpos]) if a.query_qualities is not None else None,
        mapq=int(a.mapping_quality), cigar=a.cigarstring,
        ref_start=int(a.reference_start),
        ref_end=int(a.reference_end) if a.reference_end is not None else None,
        mate_start=(int(a.next_reference_start) if a.next_reference_start >= 0 else None),
        mate_rev=bool(a.mate_is_reverse),
        read_len=a.query_length,
        end_dist=min(qpos, a.query_length - 1 - qpos),
        nm=(int(a.get_tag("NM")) if a.has_tag("NM") else None),
    ) for a, qpos in alts]

    return dict(
        ref_end_dist=_agg(ref_ed),
        ref_read_len=_agg(ref_len),
        ref_baseq=_agg(ref_bq),
        ref_frac_end_le30=round(sum(1 for d in ref_ed if d <= 30) / len(ref_ed), 3) if ref_ed else None,
        ref_frac_end_le5=round(sum(1 for d in ref_ed if d <= 5) / len(ref_ed), 3) if ref_ed else None,
        window_alt_positions=win_alt_positions,
        window_max_alt_frac=(round(win_max_alt_frac, 3) if win_max_alt_frac is not None else None),
        alt_qnames=qnames,
        alt_same_qname_pair=same_qname_pair,
        alt_same_fragment_pair=same_fragment_pair,
        alt_readend_deep=alt_ed,
        alt_read_table=alt_read_table,
    )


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
        extractor="VAR0027 modified copy (deep features added)",
        mods=("added: ref end-dist/read-len baseline, per-alt-read qname/mate/CIGAR, "
              "same-fragment check, +/-100bp window alt scan; for both samples"),
    )
    bt = bam_access.open_tumor()
    report["tumor"] = profile_sample(bt, a.chrom, a.pos, a.ref, a.alt)
    report["tumor_deep"] = deep_features(bt, a.chrom, a.pos, a.ref, a.alt)
    bt.close()
    bn = bam_access.open_normal()
    report["normal"] = profile_sample(bn, a.chrom, a.pos, a.ref, a.alt)
    report["normal_deep"] = deep_features(bn, a.chrom, a.pos, a.ref, a.alt)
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
    print(f"# {report['variant_id']} {report['locus']} {report['ref']}>{report['alt']} (deep copy)")
    print(line("TUMOR ", report["tumor"]))
    print(line("NORMAL", report["normal"]))
    td = report["tumor_deep"]
    print(f"TUMOR deep: refEndDist(med/max)={td['ref_end_dist']['median']}/{td['ref_end_dist']['max']} "
          f"refLen(med)={td['ref_read_len']['median']} refEndLe30={td['ref_frac_end_le30']} "
          f"refEndLe5={td['ref_frac_end_le5']} winAltPositions={td['window_alt_positions']} "
          f"winMaxAltFrac={td['window_max_alt_frac']} sameFragPair={td['alt_same_fragment_pair']}")
    print(f"TUMOR alt table: {json.dumps(td['alt_read_table'])}")


if __name__ == "__main__":
    main()