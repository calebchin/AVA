#!/usr/bin/env python
"""VAR0159 custom extractor: read-level deep context at chr3:188956628 G>T.

Modified copy of scripts/extract_pileup_features.py. Changes vs. the shared version:
  * keeps the full base report (same feature definitions)
  * adds ref-read NM baseline (is alt-read NM elevated?)
  * adds per-read LOCAL mismatch map (offsets of mismatches vs reference within
    +/-15 bp of the site, from the reference recovered from ref reads) to see the
    haplotype context of alt reads
  * adds read name / mate / fragment identity for alt reads (are the two reads
    sharing ref_start one fragment pair?)
  * adds per-read full CIGAR + softclip for alt reads and read-length / position-in-read
  * reports alt read bases' neighbors (context base at pos, +/-1 bp consensus from ref reads)
"""
import argparse, json, os, sys, statistics as st
import pysam
from scipy.stats import fisher_exact
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

END_NEAR = 5
END_NEAR_SOP = 30
WIN = 15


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
                              ref_start=int(aln.reference_start),
                              qpos=qpos, aln=aln,
                              del_or_skip=(qpos is None)))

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

    # ---- NEW: ref-read NM baseline -------------------------------------
    ref_nms = [r["nm"] for r in ref_r if r["nm"] is not None]
    nm_ge2_ref = sum(1 for v in ref_nms if v >= 2)

    # ---- NEW: consensus +-1bp context from ref reads -------------------
    # build reference-consensus sequence around pos from ref-read alignments
    ctx = {}
    for off in range(-1, 2):
        p = pos0 + off
        bases = []
        for r in ref_r:
            aln = r["aln"]
            qp = aln.get_reference_positions().index(p) if p in (aln.get_reference_positions() or []) else None
            if qp is None and aln.get_reference_positions():
                pass
            try:
                idx = aln.get_reference_positions(full_length=False).index(p)
                bases.append(aln.query_sequence[idx].upper())
            except ValueError:
                pass
            except Exception:
                pass
        c = st.mode(bases) if bases else None
        ctx[off] = dict(consensus=c, n_obs=len(bases))

    # ---- NEW: mismatch maps for ref and alt reads ----------------------
    # use each read's own NM + enumerate mismatches within window via MD tag or comparison
    # reference seq: derive from ref-read consensus at every window position
    def read_ref_seq(aln):
        rp = aln.get_reference_positions()
        return dict((p, aln.query_sequence[i].upper()) for i, p in enumerate(rp))

    # global reference around the window, from ref reads
    allpos = range(max(0, pos0 - WIN), pos0 + WIN + 1)
    glob = {}
    for p in allpos:
        bs = []
        for r in ref_r[:60]:
            aln = r["aln"]
            rp = aln.get_reference_positions()
            try:
                i = rp.index(p)
                bs.append(aln.query_sequence[i].upper())
            except ValueError:
                pass
        if bs:
            glob[p] = st.mode(bs)

    def mismatch_map(r):
        aln = r["aln"]
        rp = aln.get_reference_positions()
        out = []
        for i, p in enumerate(rp):
            if abs(p - pos0) <= WIN:
                refb = glob.get(p)
                if refb:
                    qb = aln.query_sequence[i].upper()
                    bq = int(aln.query_qualities[i]) if aln.query_qualities else None
                    if qb != refb:
                        out.append(dict(ref_refpos=p, offset=p - pos0, read_base=qb,
                                        consensus_ref=refb, bq=bq))
        return out

    ref_mismatch_lists = [mismatch_map(r) for r in ref_r]
    ref_mismatch_total = sum(len(m) for m in ref_mismatch_lists)
    ref_reads_with_local_mismatch = sum(1 for m in ref_mismatch_lists if m)

    alt_per_read = []
    for r in alt_r:
        aln = r["aln"]
        mm = mismatch_map(r)
        mm = [m for m in mm if m["ref_refpos"] != pos0]  # exclude the candidate site itself
        cig = aln.cigartuples
        alt_per_read.append(dict(
            qname=aln.query_name, strand=("-" if aln.is_reverse else "+"),
            bq=r["bq"], mapq=r["mapq"], end_dist=r["end_dist"],
            nm=r["nm"], softclip=r["softclip"],
            ref_start=int(aln.reference_start), ref_end=int(aln.reference_end or 0),
            read_len=aln.query_length or len(aln.query_sequence or ""),
            qpos_at_site=r["qpos"],
            cigar=(aln.cigarstring or None),
            cigartuples=cig,
            mate_start=(aln.next_reference_start if aln.next_reference_start >= 0 else None),
            mate_unmapped=bool(aln.mate_is_unmapped),
            insert_size=aln.template_length,
            local_mismatches=mm,
        ))

    # fragment identity: are any two alt reads same qname (pair overlap)?
    qnames = [r["qname"] for r in alt_per_read]
    dup_qnames = sorted({q for q in qnames if qnames.count(q) > 1})

    # ---- NEW: normal/pileup neighborhood counts ------------------------
    # neighbors: any variant-like base at site among 'other' reads
    alt_bases = {}
    for r in alt_r:
        alt_bases[r["base"]] = alt_bases.get(r["base"], 0) + 1
    oth_detail = [{"base": r["base"], "bq": r["bq"], "mapq": r["mapq"],
                   "strand": "-" if r["is_rev"] else "+", "nm": r["nm"]} for r in oth_r]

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

    # ---- NEW features appended ----------------------------------------
    feats["ref_nm_baseline"] = _agg(ref_nms)
    feats["ref_reads_with_nm_ge2"] = nm_ge2_ref
    feats["ref_nm_ge2_frac"] = round(nm_ge2_ref / len(ref_nms), 4) if ref_nms else None
    feats["context_1bp"] = ctx
    feats["reference_window_consensus"] = {str(p): glob[p] for p in sorted(glob)}
    feats["alt_per_read"] = alt_per_read
    feats["alt_dup_qnames"] = dup_qnames
    feats["alt_local_mismatch_counts"] = [len(r["local_mismatches"]) for r in alt_per_read]
    feats["ref_local_mismatch_per_read"] = _agg([len(m) for m in ref_mismatch_lists])
    feats["ref_reads_with_local_mismatch"] = ref_reads_with_local_mismatch
    feats["other_base_detail"] = oth_detail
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
        note=("Feature extractor output only; no verdict. Custom VAR0159 copy: adds "
              "ref-read NM baseline, local mismatch maps (context/haplotype), per-alt-read "
              "name/mate/cigar detail, 1bp context consensus, and other-base detail."),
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
                f"softclip={s['alt_softclipped_reads']} distinctStarts={s['alt_distinct_starts'] if 'alt_distinct_starts' in s else s['alt_distinct_fragment_starts']}/{s['alt_count']} "
                f"dup={s['alt_duplicate_reads']} sec/supp={s['alt_secondary_or_supp_reads']}\n"
                f"      [custom] refNM(mean/nm>=2 frac)={s['ref_nm_baseline']['mean']}/{s['ref_nm_ge2_frac']} "
                f"localMismatch/read alt={s['alt_local_mismatch_counts']} ref(mean)={s['ref_local_mismatch_per_read']['mean']} "
                f"dupQnames={s['alt_dup_qnames']}")
    print(f"# {report['variant_id']} {report['locus']} {report['ref']}>{report['alt']} (full record: {a.out})")
    print(line("TUMOR ", report["tumor"]))
    print(line("NORMAL", report["normal"]))


if __name__ == "__main__":
    main()