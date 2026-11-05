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
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access  # open_tumor() / open_normal(); source locations encapsulated

# --- VAR0020-local additions (my own copy; not in the shared script) -------------
# 1) ref-read baselines for end_dist and NM (is the alt read profile unusual?)
# 2) local mismatch context: per-read consensus-mismatch counts in a +/-150bp window
#    and columns where a subpopulation disagrees with the column majority, to tell
#    whether alt NM 1-3 is just nearby heterozygous context or a shared
#    misalignment signature on the alt reads.
WINDOW = 150


def extended_window_analysis(bam, chrom, pos1, ref, alt, tag):
    pos0 = pos1 - 1
    w0, w1 = max(0, pos0 - WINDOW), pos0 + WINDOW + 1
    reads = []
    for aln in bam.fetch(chrom, w0, w1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        if aln.query_sequence is None:
            continue
        pairs = [p for p in aln.get_aligned_pairs(matches_only=True) if p[1] is not None]
        reads.append((aln, dict((rpos, aln.query_sequence[qpos].upper()) for qpos, rpos in pairs
                                if w0 <= rpos < w1)))
    # column majority (consensus) across all passing reads
    cols = {}
    for _, seqcols in reads:
        for rpos in seqcols:
            if rpos not in cols:
                cols[rpos] = {}
        for rpos, b in seqcols.items():
            counts = cols[rpos]
            counts[b] = counts.get(b, 0) + 1
    consensus = {}
    discordant_cols = {}  # rpos -> count of reads disagreeing with majority
    for rpos, counts in cols.items():
        tot = sum(counts.values())
        if tot < 10:
            continue
        mb, mcnt = max(counts.items(), key=lambda kv: kv[1])
        consensus[rpos] = mb
        d = tot - mcnt
        if d >= 3 and d / tot >= 0.05:
            discordant_cols[rpos] = dict(total=tot, majority=mb, majority_count=mcnt,
                                         disagree=d, counts=dict(sorted(counts.items(),
                                         key=lambda kv: -kv[1])))
    # per-read consensus-mismatch counts
    def read_mism(aln, seqcols):
        nm = []
        for rpos, b in seqcols.items():
            if rpos in consensus and b != consensus[rpos]:
                nm.append((rpos, b, consensus[rpos]))
        return nm
    # classify reads by base at the variant
    out = {}
    groups = {"ref": [], "alt": [], "other": []}
    for aln, seqcols in reads:
        base = seqcols.get(pos0)
        key = "alt" if base == alt.upper() else ("ref" if base == ref.upper()
                                                 else ("other" if base else "other"))
        groups.setdefault(key, []).append((aln, read_mism(aln, seqcols)))
    def gagg(key):
        g = groups.get(key, [])
        mcounts = [len(m) for _, m in g]
        near_end = 0
        eds = []
        for aln, _ in g:
            qpos_end = None
            for p in aln.get_aligned_pairs(matches_only=True):
                if p[1] == pos0:
                    qpos_end = p[0]
                    break
            if qpos_end is not None:
                qlen = aln.query_length or len(aln.query_sequence)
                eds.append(min(qpos_end, qlen - 1 - qpos_end))
        near_end = sum(1 for d in eds if d <= 5)
        return dict(n=len(g), consensus_mismatch=_agg(mcounts),
                    end_dist=_agg(eds), near_end5=near_end)
    out["group_stats"] = {k: gagg(k) for k in ("ref", "alt", "other")}
    # do alt reads share mismatch columns with each other (misalignment signature)?
    altcols = {}
    for _, m in groups.get("alt", []):
        for rpos, b, c in m:
            altcols[rpos] = altcols.get(rpos, 0) + 1
    shared_alt_cols = {str(k - pos0): v for k, v in sorted(altcols.items())
                       if v >= 2 and k != pos0}
    # mismatch columns of ref reads, for the same comparison
    refcols = {}
    for _, m in groups.get("ref", []):
        for rpos, b, c in m:
            refcols[rpos] = refcols.get(rpos, 0) + 1
    out["shared_alt_mismatch_cols_offset_count"] = shared_alt_cols
    out["top_ref_mismatch_cols_offset_count"] = {str(k - pos0): v for k, v in
        sorted(refcols.items(), key=lambda kv: -kv[1])[:10]}
    out["discordant_columns"] = {str(k - pos0): v for k, v in sorted(discordant_cols.items())}
    out["at_variant_discordant"] = discordant_cols.get(pos0)
    print(f"# [{tag}] extended: alt n={out['group_stats']['alt']['n']} "
          f"consensusMM med={out['group_stats']['alt']['consensus_mismatch']['median']} "
          f"max={out['group_stats']['alt']['consensus_mismatch']['max']} | "
          f"ref n={out['group_stats']['ref']['n']} "
          f"consensusMM med={out['group_stats']['ref']['consensus_mismatch']['median']} "
          f"max={out['group_stats']['ref']['consensus_mismatch']['max']} | "
          f"discordant cols={len(out['discordant_columns'])} "
          f"shared_alt_mm_cols={len(shared_alt_cols)}")
    return out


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
    report["tumor"]["extended_window"] = extended_window_analysis(
        bt, a.chrom, a.pos, a.ref, a.alt, "TUMOR")
    bt.close()
    bn = bam_access.open_normal()
    report["normal"] = profile_sample(bn, a.chrom, a.pos, a.ref, a.alt)
    report["normal"]["extended_window"] = extended_window_analysis(
        bn, a.chrom, a.pos, a.ref, a.alt, "NORMAL")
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
