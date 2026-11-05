#!/usr/bin/env python
"""Modified copy of extract_pileup_features.py for VAR0154 adjudication.

Changes vs the shared script (everything else identical):
 1. Reference-read baseline NM distribution (tumor + normal) so alt-read NM
    can be judged against what clean ref reads at the same locus carry.
 2. Reference-read end-distance distribution: fraction of ref reads within
    5/30 bp of a read end, as a baseline for the alt end-clustering signal.
 3. Per-read local context for every read at the site (±10 bp window):
    count of other mismatched bases (vs expected ref consensus is not
    available without reference FASTA, so instead we report each alt read's
    raw query slice around the variant and the number of bases in the window
    whose CIGAR was an insertion, plus indels at the read level).
 4. Reports the position of the variant base within the read as both
    distance-to-end and fraction-of-read (0..1) for alt reads.
 5. Alt reads' read lengths and full 2bp flanking base context.
"""
import argparse, json, os, sys, statistics as st
import pysam
from scipy.stats import fisher_exact
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

END_NEAR = 5
END_NEAR_SOP = 30
WINDOW = 10  # local context window bp on each side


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
            ctx = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                qlen = aln.query_length or len(aln.query_sequence)
                if aln.query_qualities is not None:
                    bq = int(aln.query_qualities[qpos])
                end_dist = min(qpos, qlen - 1 - qpos)
                lo = max(0, qpos - WINDOW); hi = min(qlen, qpos + WINDOW + 1)
                seq = aln.query_sequence
                qual = aln.query_qualities
                # local window: sequence, per-base quals, and how many indel ops fall in window
                indel_in_window = 0
                if aln.cigartuples:
                    rpos = aln.reference_start
                    qpos_ = 0
                    for op, l in aln.cigartuples:
                        if op in (1, 2):  # I or D
                            # approximate: count if any of the indel's reference span in window
                            if rpos >= pos0 - WINDOW and rpos <= pos0 + WINDOW:
                                indel_in_window += l
                        if op in (0, 7, 8, 4):
                            qpos_ += l
                            rpos += l
                        elif op == 1:
                            qpos_ += l
                        elif op == 2:
                            rpos += l
                ctx = dict(
                    win_seq=seq[lo:hi],
                    win_lq=(min(qual[lo:hi]) if (qual is not None and hi > lo) else None),
                    win_lows=int(sum(1 for q in (qual[lo:hi] if qual is not None else []) if q < 20)),
                    indel_near=indel_in_window,
                    frac_pos=round(qpos / max(1, qlen - 1), 3),
                    read_len=qlen,
                    left5=seq[max(0, qpos-2):qpos],
                    right5=seq[qpos+1:qpos+3],
                )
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
                              ctx=ctx))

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

    # NEW: ref-read baseline NM + end-dist; read-length baseline
    ref_end_dists = [r["end_dist"] for r in ref_r if r["end_dist"] is not None]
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
        alt_duplicate_reads=sum(1 for r in reads if r["base"] == alt and r["is_dup"]),
        alt_secondary_or_supp_reads=sum(1 for r in reads if r["base"] == alt and (r["is_secondary"] or r["is_supp"])),
        # NEW fields
        ref_nm=_agg([r["nm"] for r in ref_r]),
        ref_nm_ge5=sum(1 for r in ref_r if r["nm"] is not None and r["nm"] >= 5),
        ref_enddist=_agg(ref_end_dists),
        ref_near30_frac=round(sum(1 for d in ref_end_dists if d <= 30) / len(ref_end_dists), 3) if ref_end_dists else None,
        ref_near15_frac=round(sum(1 for d in ref_end_dists if d <= 15) / len(ref_end_dists), 3) if ref_end_dists else None,
        read_len=_agg([r["ctx"]["read_len"] for r in prim if r["ctx"]]),
        other_base_reads=[dict(bq=r["bq"], mapq=r["mapq"], nm=r["nm"], end_dist=r["end_dist"],
                               is_rev=r["is_rev"], ref_start=r["ref_start"]) for r in oth_r],
    )
    feats["alt_read_table"] = [
        dict(strand=("-" if r["is_rev"] else "+"), bq=r["bq"], mapq=r["mapq"],
             end_dist=r["end_dist"], nm=r["nm"], softclip=r["softclip"], ref_start=r["ref_start"],
             frac_pos=(r["ctx"]["frac_pos"] if r["ctx"] else None),
             read_len=(r["ctx"]["read_len"] if r["ctx"] else None),
             window10=(r["ctx"]["win_seq"] if r["ctx"] else None),
             left2=(r["ctx"]["left5"] if r["ctx"] else None),
             right2=(r["ctx"]["right5"] if r["ctx"] else None),
             win_lowq20=(r["ctx"]["win_lows"] if r["ctx"] else None),
             indel_near=(r["ctx"]["indel_near"] if r["ctx"] else None))
        for r in alt_r[:200]]
    return feats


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
        extractor="VAR0154 modified copy (adds ref-NM baseline, ref end-dist baseline, per-read local context)",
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

    for tag in ("tumor", "normal"):
        s = report[tag]
        print(f"{tag.upper():6} depth={s['primary_depth']} alt={s['alt_count']} "
              f"NM_ref(mean/ge5)={s['ref_nm']['mean']}/{s['ref_nm_ge5']}/{s['ref_nm']['n']} "
              f"NM_alt(mean)={s['alt_nm']['mean']} refNear30frac={s['ref_near30_frac']} "
              f"refNear15frac={s['ref_near15_frac']} altNear30={s['alt_within_30bp_of_end']}/{s['alt_count']}")
    print("--- tumor alt read rows (window centered on variant, +-10bp) ---")
    for row in report["tumor"]["alt_read_table"]:
        print(json.dumps(row))
    print("--- tumor other-base rows ---")
    for row in report["tumor"]["other_base_reads"]:
        print(json.dumps(row))


if __name__ == "__main__":
    main()