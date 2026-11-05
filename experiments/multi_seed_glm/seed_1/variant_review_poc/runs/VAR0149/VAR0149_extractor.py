#!/usr/bin/env python
"""VAR0149 custom extractor -- copy of extract_pileup_features.py with additions.

Changes vs the shared script (all ADDITIONS, base features identical):
  1. Local consensus (from ref reads) over a +/-4bp window; for each alt read,
     the exact set of query positions mismatching that consensus (so we can
     verify NM==1 means "only the variant site" and there are no nearby
     bundled mismatches / misalignment clusters).
  2. Ref-read NM distribution (background mismatch burden in the region).
  3. Context motif pos-2..pos+2 from the consensus (e.g. to spot classic
     FFPE deamination / oxoG-prone motifs).
  4. Alt-read mate/overlap bookkeeping: read names, read1/read2 flag, mate
     ref_start, and whether any two alt reads share a fragment/QNAME
     (overlapping-mate double counting would inflate alt support).
  5. Alt-read query-length and query-position of the alt base (read geometry).
  6. Binomial P(normal 0/N reads | tumor VAF) as a numeric aid for "absent in
     normal" (this is derived from extracted counts, no external data).
"""
import argparse, json, os, sys, statistics as st
import pysam
from scipy.stats import fisher_exact, binomtest
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

W = 4  # consensus half-window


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

    # ---- ADDITIONS ----
    # 1) local consensus from ref reads over +/-W window
    w0, w1 = pos0 - W, pos0 + W + 1
    cols = {}
    for col in bam.pileup(chrom, w0, w1, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        bases = []
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            bases.append((aln.query_sequence[qpos].upper(), int(aln.mapping_quality),
                          int(aln.query_qualities[qpos]) if aln.query_qualities is not None else 0,
                          pr.query_position))
        cols[col.reference_pos] = bases
    consensus = {}
    for p in range(w0, w1):
        bases = cols.get(p, [])
        if p == pos0:
            # consensus must be the REF allele at the variant site; take ref-allele reads
            cs = [b[0] for b in bases if b[0] == ref]
        else:
            if len(bases) < 5:
                cs = [b[0] for b in bases]
            else:
                cs = [b[0] for b in bases if b[1] >= 20 and b[2] >= 20]
        if cs:
            consensus[p] = max(set(cs), key=cs.count)
    # consensus string around site
    lo = min(consensus) if consensus else None
    hi = max(consensus) if consensus else None
    feats["consensus_window"] = "".join(consensus.get(p, "?") for p in range(w0, w1)) if lo is not None else None
    feats["consensus_offset_m4_to_m1"] = "".join(consensus.get(p, "?") for p in range(w0, pos0))
    feats["context_motif_m2_to_p2"] = "".join(consensus.get(p, "?") for p in range(pos0 - 2, pos0 + 3))

    # 2) alt-read mismatch positions relative to consensus
    alt_detail = []
    names_by_read = [None] * len(reads)
    alt_reads_meta = []
    idx_alt = 0
    for pr_list_pos, aln_info in enumerate(reads):
        pass
    # simpler: reopen with names -- collect full alignment objects in one pass
    detail = []
    for col in bam.pileup(chrom, w0, w1, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            if col.reference_pos != pos0:
                continue
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            rec = dict(
                qname=aln.query_name, read1=bool(aln.is_read1), read2=bool(aln.is_read2),
                strand=("-" if aln.is_reverse else "+"), base=base, nm=nm,
                mate_start=(int(aln.next_reference_start) if aln.next_reference_start >= 0 else None),
                tlen=int(aln.template_length),
                ref_start=int(aln.reference_start),
                cigar=[(op, l) for op, l in (aln.cigartuples or [])],
            )
            if base == alt:
                # mismatches vs consensus across the window
                mm = []
                for p, cb in consensus.items():
                    qp = qpos + (p - pos0)
                    if 0 <= qp < (aln.query_length or len(aln.query_sequence)):
                        rb = aln.query_sequence[qp].upper()
                        if rb != cb:
                            mm.append(dict(offset=p - pos0, read_base=rb, consensus=cb,
                                           bq=(int(aln.query_qualities[qp]) if aln.query_qualities is not None else None)))
                rec["mismatches_vs_consensus"] = mm
                rec["alt_qpos"] = qpos
                rec["qlen"] = aln.query_length or len(aln.query_sequence)
                rec["adjacent_bases"] = {
                    "-1": (aln.query_sequence[qpos - 1].upper() if qpos >= 1 else None),
                    "+1": (aln.query_sequence[qpos + 1].upper() if qpos + 1 < (aln.query_length or len(aln.query_sequence)) else None),
                }
                detail.append(rec)
            elif base == ref:
                detail.append(dict(qname=aln.query_name, read1=bool(aln.is_read1), read2=bool(aln.is_read2),
                                   strand=("-" if aln.is_reverse else "+"), base=base, nm=nm,
                                   ref_start=int(aln.reference_start)))
    alt_det = [d for d in detail if d["base"] == alt]
    ref_det = [d for d in detail if d["base"] == ref]
    feats["alt_read_names_detail"] = alt_det
    feats["ref_read_nm_distribution"] = _agg([d["nm"] for d in ref_det])
    qnames = [d["qname"] for d in alt_det]
    feats["alt_qnames"] = qnames
    feats["alt_qnames_distinct"] = len(set(qnames))
    feats["alt_shared_qname_pairs"] = sorted({q for q in qnames if qnames.count(q) > 1})
    mate_overlap = []
    for i in range(len(alt_det)):
        for j in range(i + 1, len(alt_det)):
            a, b = alt_det[i], alt_det[j]
            if a["qname"] == b["qname"]:
                mate_overlap.append([a["read1"], b["read2"]])
    feats["alt_mate_overlaps"] = mate_overlap
    return feats


END_NEAR = 5
END_NEAR_SOP = 30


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
                  coord="1-based", samples=["tumor", "normal"],
                  note="VAR0149 custom extractor: base features + consensus mismatch map, NM background, motif, mate bookkeeping")
    bt = bam_access.open_tumor()
    report["tumor"] = profile_sample(bt, a.chrom, a.pos, a.ref, a.alt); bt.close()
    bn = bam_access.open_normal()
    report["normal"] = profile_sample(bn, a.chrom, a.pos, a.ref, a.alt); bn.close()

    # binomial: P(0 alt reads in normal | tumor read-level VAF)
    tv = report["tumor"]["vaf_from_reads"]; nd = report["normal"]["primary_depth"]
    if tv is not None and nd:
        report["somatic_check"] = dict(
            tumor_vaf=tv, tumor_alt=report["tumor"]["alt_count"],
            normal_vaf=report["normal"]["vaf_from_reads"], normal_alt=report["normal"]["alt_count"],
            normal_depth=nd,
            p_normal_zero_alt_given_tumor_vaf=round(float(binomtest(0, nd, tv).pvalue), 5))
    else:
        report["somatic_check"] = dict(tumor_vaf=tv, normal_depth=nd)
    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)
    print("custom extractor done ->", a.out)
    print(json.dumps({k: v for k, v in report["tumor"].items()
                      if k in ("alt_baseq", "alt_nm", "ref_read_nm_distribution",
                               "consensus_window", "context_motif_m2_to_p2",
                               "alt_qnames_distinct", "alt_shared_qname_pairs",
                               "alt_mate_overlaps")}, indent=1))
    print("somatic_check:", json.dumps(report["somatic_check"]))
    for d in report["tumor"]["alt_read_names_detail"]:
        print("ALTREAD:", json.dumps(d))


if __name__ == "__main__":
    main()