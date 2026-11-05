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
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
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

    # ---- CUSTOM ADDED FEATURES (VAR0020 copy) ----
    # (a) ref-read NM baseline, so alt-read NM is judged against the local norm
    feats["ref_nm"] = _agg([r["nm"] for r in ref_r]) if ref_r else dict(n=0, mean=None, median=None, min=None, max=None)
    # (b) which read END the alt base sits at: cycle from 5' end (0-based index)
    #     and whether that qpos falls in the first/last 10 cycles
    alt_cycle = []
    alt_qpos = []
    for col2 in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                           max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col2.reference_pos != pos0:
            continue
        for pr in col2.pileups:
            aln = pr.alignment
            if pr.query_position is None or aln.query_sequence is None or aln.query_qualities is None:
                continue
            base = aln.query_sequence[pr.query_position].upper()
            if base != alt or aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            qlen = aln.query_length or len(aln.query_sequence)
            qpos5 = pr.query_position if not aln.is_reverse else qlen - 1 - pr.query_position
            alt_qpos.append(dict(rev=aln.is_reverse, qpos5=qpos5, qlen=qlen,
                                 bq=int(aln.query_qualities[pr.query_position])))
    feats["alt_cycle_5prime"] = [dict(qpos5=d["qpos5"], qlen=d["qlen"], bq=d["bq"]) for d in alt_qpos]
    feats["alt_in_first10_cycles"] = sum(1 for d in alt_qpos if d["qpos5"] < 10)
    feats["alt_in_last10_cycles"] = sum(1 for d in alt_qpos if d["qlen"] - d["qpos5"] <= 10)
    # (c) local consensus context (25bp each side) from ref reads -> reveals homopolymer/repeat
    win = 25
    consensus = {}
    altcounts = {}
    for loc in range(pos0 - win, pos0 + win + 1):
        cnts = {}
        for col2 in bam.pileup(chrom, loc, loc + 1, truncate=True, stepper="nofilter",
                               max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col2.reference_pos != loc:
                continue
            for pr in col2.pileups:
                aln = pr.alignment
                if pr.query_position is None or aln.query_sequence is None:
                    continue
                if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                    continue
                b = aln.query_sequence[pr.query_position].upper()
                cnts[b] = cnts.get(b, 0) + 1
        if cnts:
            consensus[loc] = max(cnts, key=cnts.get)
            altcounts[loc] = sum(v for k, v in cnts.items() if k not in ("C", "A", "G", "T") or (loc == pos0 and k == alt))
    ctx = "".join(consensus.get(l, "?") for l in range(pos0 - win, pos0 + win + 1))
    feats["local_context_consensus"] = ctx
    feats["context_window"] = f"{pos0 - win}-{pos0 + win}"
    # non-major non-ref allele counts within +-10bp of the site (nearby miscall/misalignment cluster)
    near_nonref = {}
    for loc in range(pos0 - 10, pos0 + 11):
        if loc == pos0 or loc not in altcounts:
            continue
        # recount properly excluding true SNA
        cnts2 = {}
        for col2 in bam.pileup(chrom, loc, loc + 1, truncate=True, stepper="nofilter",
                               max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col2.reference_pos != loc:
                continue
            for pr in col2.pileups:
                aln = pr.alignment
                if pr.query_position is None or aln.query_sequence is None:
                    continue
                if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                    continue
                cnts2[aln.query_sequence[pr.query_position].upper()] = cnts2.get(
                    aln.query_sequence[pr.query_position].upper(), 0) + 1
        major = max(cnts2, key=cnts2.get) if cnts2 else None
        non = sum(v for k, v in cnts2.items() if k != major) if cnts2 else 0
        if non > 0:
            near_nonref[loc + 1] = dict(bases=cnts2, non_major=non)
    feats["nearby_nonmajor_positions_tumor"] = near_nonref
    # (d) fragment-start spacing of alt reads: how many come from the SAME start (duplicate stack check)
    from collections import Counter
    start_counts = Counter(r["ref_start"] for r in alt_r)
    feats["alt_start_counts"] = dict(start_counts)
    # (e) read lengths of primary reads (fragment/read-length heterogeneity check)
    read_lens = []
    for col2 in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                           max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col2.reference_pos != pos0:
            continue
        for pr in col2.pileups:
            aln = pr.alignment
            L = aln.query_length or (len(aln.query_sequence) if aln.query_sequence else None)
            if L:
                read_lens.append(L)
    feats["read_len_at_site"] = _agg(read_lens)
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
