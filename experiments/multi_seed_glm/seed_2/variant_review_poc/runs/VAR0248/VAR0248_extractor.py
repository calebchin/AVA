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
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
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


def _md_mismatch_offsets(aln, pos0, flank):
    """Offsets (query-relative to the locus, in REF coordinates) of mismatches in
    [pos0-flank, pos0+flank], derived from the MD tag; excludes the locus itself."""
    try:
        md = aln.get_tag("MD")
    except KeyError:
        return None
    if not isinstance(md, str):
        return None
    import re
    offs, refpos, i = [], int(aln.reference_start), 0
    for num, op, base in re.findall(r"(\d+)|(\^[A-Za-z]+)|([A-Za-z])", md):
        if num:
            refpos += int(num)
        elif op:
            ins_len = len(op) - 1  # deletion '^NNN'
            offs.append(("del", refpos - pos0, ins_len))
            refpos += ins_len
        elif base:
            if refpos != pos0 and abs(refpos - pos0) <= flank:
                offs.append(("mm", refpos - pos0, base))
            refpos += 1
    # also CIGAR insertions in the window
    if aln.cigartuples:
        rp = int(aln.reference_start)
        for oplen, oplenlen in aln.cigartuples:
            if rp > pos0 + flank:
                break
            if oplen == 1 and pos0 - flank <= rp <= pos0 + flank:
                offs.append(("ins", rp - pos0, oplenlen))
            rp += oplenlen if oplen in (0, 2, 3, 7, 8) else 0
    return offs


def extra_view(bam, chrom, pos1, ref, alt, flank=50):
    """Custom window analysis: where do alt-read mismatches land relative to the
    locus, what is the local reference context, and how are alt reads arranged
    as fragments/pairs vs the local background?"""
    import re
    pos0 = pos1 - 1
    lo, hi = pos0 - flank, pos0 + flank
    per_read = {}          # (ref_start, is_rev) -> dict(query base at locus, mm offsets)
    col_counts = []        # per-column ref-consensus info
    win_indel_alt, win_indel_ref = 0, 0
    for col in bam.pileup(chrom, lo, hi + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        rp = col.reference_pos
        base_votes = {}
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            key = (int(aln.reference_start), bool(aln.is_reverse))
            qpos = pr.query_position
            base = aln.query_sequence[qpos].upper() if qpos is not None and aln.query_sequence else None
            rec = per_read.setdefault(key, dict(bases={}, cig_indel=0, nm=None))
            if base is not None:
                rec["bases"][rp] = base
            # count CIGAR indels inside the window for fragment identity
            try:
                nm = int(aln.get_tag("NM"))
                rec["nm"] = nm
            except KeyError:
                pass
            if rp == pos0 - flank and rp not in rec["bases"]:
                rec.setdefault("_seen", True)
            if aln.cigartuples and rp in (lo, pos0, hi):
                cig_indels = sum(l for op, l in aln.cigartuples if op in (1, 2))
                rec["cig_indel"] = max(rec["cig_indel"], cig_indels)
            base_votes[base] = base_votes.get(base, 0) + 1
        cons = max(base_votes, key=lambda b: (base_votes[b], b is not None)) if base_votes else None
        col_counts.append((rp, cons, sum(1 for b, c in base_votes.items() if b not in (None, cons) and c)))

    locus_alt = {k: v for k, v in per_read.items()
                 if v["bases"].get(pos0) == alt}
    locus_ref = {k: v for k, v in per_read.items()
                 if v["bases"].get(pos0) == ref}
    # reference context around the locus from the consensus
    ctx_cons = {rp: cons for rp, cons, _ in col_counts}
    ctx = "".join(ctx_cons.get(rp, "?") for rp in range(pos0 - 10, pos0 + 11))

    # mismatch offsets via MD per read (second pass over the locus fetch)
    alt_mm_offsets, ref_mm_offsets = [], []
    for r in bam.fetch(chrom, pos0, pos0 + 1):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail:
            continue
        seq = r.query_sequence
        if seq is None:
            continue
        # query position of the locus via aligned pairs
        qp = None
        for qp_, rp_ in r.get_aligned_pairs(matches_only=False):
            if rp_ == pos0:
                qp = qp_
                break
        if qp is None:
            continue
        base = seq[qp].upper()
        b = base == alt
        if base not in (ref, alt):
            continue
        offs = _md_mismatch_offsets(r, pos0, flank)
        if offs is None:
            continue
        # exclude the locus mismatch itself and any overlap-driven repeats
        offs = [o for o in offs if o[0] != "mm" or o[1] != 0]
        sig = (int(r.reference_start), bool(r.is_reverse))
        # dedupe against the pileup-based key set by start+strand
        (alt_mm_offsets if b else ref_mm_offsets).append(
            dict(start=sig[0], strand=("-" if sig[1] else "+"), offs=[(o[1], o[2]) for o in offs if o[0] in ("mm", "ins", "del")]))
    from collections import Counter
    def summarise(mm_list):
        cnt = Counter()
        for rd in mm_list:
            for off, _b in rd["offs"]:
                cnt[off] += 1
        n_reads = len(mm_list)
        n_with_extra = sum(1 for rd in mm_list if rd["offs"])
        return dict(alt_reads_observed=n_reads,
                    reads_with_other_errors=n_with_extra,
                    frac_reads_with_other_errors=round(n_with_extra / n_reads, 3) if n_reads else None,
                    offset_counts=dict(sorted(cnt.items(), key=lambda x: abs(x[0]))))
    return dict(
        flank=flank,
        local_context_10bp=ctx,
        base_at_ref_pos_consensus=ctx_cons.get(pos0),
        alt_mm_profile=summarise(alt_mm_offsets),
        ref_mm_profile=summarise(ref_mm_offsets),
        alt_fragments=dict(
            n_reads=len(locus_alt),
            n_distinct_starts=len({k[0] for k in locus_alt}),
            n_start_plus_strand=len({(k[0], k[1]) for k in locus_alt}),
            start_to_n=dict(sorted((str(s), n) for s, n in
                          __import__("collections").Counter(k[0] for k in locus_alt).items())),
        ),
        window_indel_reads=dict(
            alt_reads_with_cig_indel=sum(1 for v in locus_alt.values() if v["cig_indel"]),
            ref_reads_with_cig_indel=sum(1 for v in locus_ref.values() if v["cig_indel"]),
        ),
    )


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
    report["tumor_extra"] = extra_view(bt, a.chrom, a.pos, a.ref, a.alt)
    bt.close()
    bn = bam_access.open_normal()
    report["normal"] = profile_sample(bn, a.chrom, a.pos, a.ref, a.alt)
    report["normal_extra"] = extra_view(bn, a.chrom, a.pos, a.ref, a.alt)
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
