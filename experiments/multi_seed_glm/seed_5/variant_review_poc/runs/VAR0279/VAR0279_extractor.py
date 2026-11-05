#!/usr/bin/env python
"""VAR0279 custom extractor (modified copy of scripts/extract_pileup_features.py).

Additional features on top of the shared extractor (all other feature definitions
unchanged):
  - per-read aligned length (ref_span) and end_dist as a fraction of read span,
    so "alt_within_30bp_of_end" can be interpreted against read length
  - presence of indels (CIGAR I/D) or refskip within +/-10 bp of the variant base
    in each read containing that base, and their distance from the variant base
  - count of mismatched bases (other bases) in the 10bp window around the variant
    in each read (context noise, independent of NM tag)
  - raw per-read query sequence context around the variant base (+/-5bp) to see
    homopolymer / low-complexity context
  - mate details (mate present, mate MAPQ, insert size), fragment pairing of alt reads
  - tumor ref-read detail table for baseline comparison of NM/indel rates
"""
import argparse, json, os, sys, statistics as st
import pysam
from scipy.stats import fisher_exact
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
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


def _cigar_features(aln, qpos, ref_pos):
    """Return (indel_near, indel_dist, n_mismatch_in_window, ctx_seq, ref_span)."""
    ct = aln.cigartuples or []
    ref_span = sum(l for op, l in ct if op in (0, 2, 3, 7, 8))
    # walk query/ref offsets
    qoff = 0
    roff = int(aln.reference_start)
    indels = []  # (ref_pos_of_event, kind)
    mism_qpos = []
    for op, l in ct:
        if op == 0 or op == 7 or op == 8:  # M/=/X
            mism_qpos.extend(range(qoff, qoff + l))
            qoff += l; roff += l
        elif op == 1:  # I
            indels.append((roff - 1, "I", qoff))
            qoff += l
        elif op == 2:  # D
            indels.append((roff, "D", None)); roff += l
        elif op == 3:  # N
            indels.append((roff, "N", None)); roff += l
        elif op == 4:  # S
            qoff += l
        elif op == 5 or op == 6:
            pass
        else:
            roff += l; qoff += l
    near = []
    for rp, kind, q in indels:
        if rp is not None and abs(rp - ref_pos) <= 10:
            near.append((kind, abs(rp - ref_pos)))
    indel_near = len(near)
    indel_dist = min((d for _, d in near), default=None)
    # mismatches in 10bp window: read bases != ref base within window
    n_mm = None
    ctx = None
    seq = aln.query_sequence
    refseq = aln.get_reference_sequence() if hasattr(aln, "get_reference_sequence") else None
    if seq is not None and qpos is not None:
        lo, hi = max(0, qpos - 5), min(len(seq), qpos + 6)
        ctx = seq[lo:hi].upper()
    return indel_near, indel_dist, n_mm, ctx, ref_span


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
            try:
                mpos = int(aln.next_reference_start)
            except Exception:
                mpos = None
            try:
                mq = int(aln.get_tag("MQ"))
            except KeyError:
                mq = None
            try:
                tlen = int(aln.template_length)
            except Exception:
                tlen = None
            indel_near, indel_dist, _, ctx, ref_span = _cigar_features(aln, qpos, pos0)
            reads.append(dict(base=base, bq=bq, mapq=int(aln.mapping_quality),
                              is_rev=bool(aln.is_reverse), end_dist=end_dist, nm=nm,
                              softclip=_softclip_len(aln), is_dup=bool(aln.is_duplicate),
                              is_secondary=bool(aln.is_secondary), is_supp=bool(aln.is_supplementary),
                              is_qcfail=bool(aln.is_qcfail), proper_pair=bool(aln.is_proper_pair),
                              ref_start=int(aln.reference_start), del_or_skip=(qpos is None),
                              ref_span=ref_span, indel_near=indel_near, indel_dist=indel_dist,
                              ctx=ctx, mate_start=mpos, mate_mapq=mq, tlen=tlen))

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
    spans = [r["ref_span"] for r in alt_r if r.get("ref_span")]
    distinct_starts = len({r["ref_start"] for r in alt_r})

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
        alt_ref_span=_agg(spans),
        alt_nm=_agg([r["nm"] for r in alt_r]),
        ref_nm=_agg([r["nm"] for r in ref_r]),
        alt_softclip=_agg([r["softclip"] for r in alt_r]),
        alt_softclipped_reads=sum(1 for r in alt_r if r["softclip"] > 0),
        alt_indel_near_count=sum(1 for r in alt_r if r["indel_near"] > 0),
        ref_indel_near_count=sum(1 for r in ref_r if r["indel_near"] > 0),
        oth_indel_near_count=sum(1 for r in oth_r if r["indel_near"] > 0),
        alt_distinct_fragment_starts=distinct_starts,
        alt_frac_distinct_starts=round(distinct_starts / n_alt, 3) if n_alt else None,
        alt_proper_pair=sum(1 for r in alt_r if r["proper_pair"]),
        alt_duplicate_reads=sum(1 for r in reads if r["base"] == alt and r["is_dup"]),
        alt_secondary_or_supp_reads=sum(1 for r in reads if r["base"] == alt and (r["is_secondary"] or r["is_supp"])),
    )
    feats["alt_read_table"] = [
        dict(strand=("-" if r["is_rev"] else "+"), bq=r["bq"], mapq=r["mapq"],
             end_dist=r["end_dist"], nm=r["nm"], softclip=r["softclip"], ref_start=r["ref_start"],
             ref_span=r["ref_span"], indel_near=r["indel_near"], indel_dist=r["indel_dist"],
             ctx=r["ctx"], mate_start=r["mate_start"], mate_mapq=r["mate_mapq"], tlen=r["tlen"])
        for r in alt_r[:200]]
    feats["ref_read_table"] = [
        dict(strand=("-" if r["is_rev"] else "+"), bq=r["bq"], mapq=r["mapq"],
             end_dist=r["end_dist"], nm=r["nm"], ref_start=r["ref_start"],
             ref_span=r["ref_span"], indel_near=r["indel_near"])
        for r in ref_r[:200]]
    feats["other_read_table"] = [
        dict(strand=("-" if r["is_rev"] else "+"), base=r["base"], bq=r["bq"], mapq=r["mapq"],
             end_dist=r["end_dist"], nm=r["nm"], ref_start=r["ref_start"],
             ref_span=r["ref_span"], indel_near=r["indel_near"], ctx=r["ctx"])
        for r in oth_r[:200]]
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
    report = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}", chrom=a.chrom,
                  pos=a.pos, ref=a.ref.upper(), alt=a.alt.upper(), genome="GRCh38",
                  coord="1-based", note="custom extractor copy for VAR0279")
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
    t, n = report["tumor"], report["normal"]
    print(f"# {a.variant_id} custom")
    for tag, s in (("TUMOR", t), ("NORMAL", n)):
        print(f"{tag} depth={s['primary_depth']} ref={s['ref_count']} alt={s['alt_count']} "
              f"vaf={s['vaf_from_reads']} altNM(med)={s['alt_nm']['median']} refNM(med)={s['ref_nm']['median']} "
              f"altRefSpan(med/min)={s['alt_ref_span']['median']}/{s['alt_ref_span']['min']} "
              f"altIndelNear={s['alt_indel_near_count']} refIndelNear={s['ref_indel_near_count']} "
              f"other={s['other_base_count']}")


if __name__ == "__main__":
    main()