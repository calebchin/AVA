#!/usr/bin/env python
"""VAR0084 modified extractor (private copy).

Base: scripts/extract_pileup_features.py (shared, unmodified).
My changes, on top of the standard report:
  1. qname/fragment analysis at the site: distinct read names among alt reads,
     count of fragments with BOTH mates carrying the alt (overlap double-count risk).
  2. Local clustered-error check: build the per-position consensus from the REF
     primary reads in a +/-50 bp window (tumor), then for every read carrying the
     alt count positions in +/-30 bp of the site where its base deviates from that
     consensus. Compare vs the same metric on ref reads (background error rate).
     A true SNV reads should match consensus everywhere but the site; a damaged
     molecule / mapping-error read deviates at several nearby positions too.
  3. Window scan of the tumor pileup (+/-50 bp): any OTHER position where the same
     alt reads (by qname set) show a non-consensus base -> co-occurring damage.
  4. Cycle distribution: fractional position of the alt base along each alt read
     (0=start, 1=end) to test clustering by cycle.
  5. Normal window check: max non-ref count observed anywhere in +/-50 bp in the
     normal at min_base_quality=0 (is 0 alt at the site an isolated clean window?).
  6. Per-read end_dist, cycle, and window deviation table for the 13 alt reads.
No labels, no external annotations used.
"""
import argparse, json, os, sys, statistics as st
from collections import defaultdict
import pysam
from scipy.stats import fisher_exact
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

END_NEAR = 5
END_NEAR_SOP = 30
WIN = 50        # consensus build window (bp each side)
DEVWIN = 30     # deviation-scoring window (bp each side)

BASES = set("ACGTN")


def _agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


def softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def site_reads(bam, chrom, pos1):
    """Primary-ish read records at the site (min_base_quality=0, nofilter)."""
    pos0 = pos1 - 1
    out = []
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
            out.append(dict(
                qname=aln.query_name, is_read1=aln.is_read1,
                base=base, bq=bq, mapq=int(aln.mapping_quality),
                is_rev=bool(aln.is_reverse), end_dist=end_dist, nm=nm,
                softclip=softclip_len(aln), is_dup=bool(aln.is_duplicate),
                is_secondary=bool(aln.is_secondary), is_supp=bool(aln.is_supplementary),
                is_qcfail=bool(aln.is_qcfail), proper_pair=bool(aln.is_proper_pair),
                ref_start=int(aln.reference_start), del_or_skip=(qpos is None),
                aln=aln, qpos=qpos))
    return out


def is_clean_primary(r):
    return not (r["is_secondary"] or r["is_supp"] or r["is_dup"] or r["is_qcfail"]
                or r["del_or_skip"])


def standard_features(reads, ref, alt):
    prim = [r for r in reads if is_clean_primary(r)]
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
        alt_duplicate_reads=sum(1 for r in alt_r if r["is_dup"]),
        alt_secondary_or_supp_reads=sum(1 for r in reads if r["base"] == alt and (r["is_secondary"] or r["is_supp"])),
        qc_fail_at_site=sum(1 for r in reads if r["is_qcfail"]),
    )
    return feats, ref_r, alt_r, prim


def consensus_by_pos(bam, chrom, pos1, ref_reads, win=WIN):
    """Per-position majority base among the REF primary reads' aligned query bases,
    within +/- win bp of pos1 (0-based keyed). Only positions covered by these reads."""
    pos0 = pos1 - 1
    counts = defaultdict(lambda: defaultdict(int))
    for r in ref_reads:
        aln = r["aln"]
        if aln.query_sequence is None:
            continue
        for qp, rp in aln.get_aligned_pairs(matches_only=True):
            if rp is None or qp is None:
                continue
            if abs(rp - pos0) > win:
                continue
            b = aln.query_sequence[qp].upper()
            if b in BASES:
                counts[rp][b] += 1
    cons = {}
    ref_depths = {}
    for rp, c in counts.items():
        ref_depths[rp] = sum(c.values())
        cons[rp] = max(c.items(), key=lambda kv: kv[1])[0]
    return cons, ref_depths


def window_deviation(bam, chrom, pos1, target_reads, cons, devwin=DEVWIN):
    """For each target read: number of positions in +/- devwin of the site (excluding
    the site itself and indel-adjacent complexity is kept simple: aligned pairs only)
    where its query base differs from the ref-read consensus."""
    pos0 = pos1 - 1
    rows = []
    for r in target_reads:
        aln = r["aln"]
        dev_pos = []
        if aln.query_sequence is not None:
            for qp, rp in aln.get_aligned_pairs(matches_only=True):
                if rp is None or qp is None or rp == pos0:
                    continue
                if abs(rp - pos0) > devwin:
                    continue
                cb = cons.get(rp)
                if cb is None:
                    continue
                b = aln.query_sequence[qp].upper()
                if b not in BASES or b == "N":
                    continue
                if b != cb:
                    dev_pos.append(rp)
        rows.append(dict(qname=r["qname"], read1=r["is_read1"], n_dev=len(dev_pos),
                         dev_positions=[p + 1 for p in dev_pos][:20]))
    return rows


def window_scan(bam, chrom, pos1, ref, alt_qnames, cons, win=WIN):
    """Scan the +/- win tumor pileup for positions where reads whose qname is in the
    alt set carry a non-consensus base while ref-consensus support is >=5 reads
    (co-occurring deviation on the same molecules)."""
    pos0 = pos1 - 1
    per_pos = defaultdict(lambda: defaultdict(int))   # rp -> base -> count over alt-set reads
    for col in bam.pileup(chrom, max(0, pos0 - win), pos0 + win + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        rp = col.reference_pos
        if abs(rp - pos0) > win or rp == pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.query_name not in alt_qnames:
                continue
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[pr.query_position].upper()
            if b in BASES and b != "N":
                per_pos[rp][b] += 1
    hits = []
    for rp, c in sorted(per_pos.items()):
        cons_b = cons.get(rp)
        if cons_b is None:
            continue
        for b, n in c.items():
            if b != cons_b and n >= 2:
                hits.append(dict(pos=rp + 1, base=b, n_alt_reads=n, consensus=cons_b))
    return hits


def normal_window_max(bam, chrom, pos1, ref, win=WIN):
    pos0 = pos1 - 1
    worst = dict(pos=None, consensus=None, n_minority=0, depth=None)
    for col in bam.pileup(chrom, max(0, pos0 - win), pos0 + win + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        rp = col.reference_pos
        counts = defaultdict(int)
        depth = 0
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is None or aln.query_sequence is None:
                continue
            depth += 1
            b = aln.query_sequence[pr.query_position].upper()
            if b in BASES:
                counts[b] += 1
        cons_b = max(counts.items(), key=lambda kv: kv[1])[0] if counts else None
        if cons_b and depth >= 10 and depth - counts[cons_b] <= 3 and depth - counts[cons_b] > worst["n_minority"]:
            worst = dict(pos=rp + 1, consensus=cons_b, n_minority=depth - counts[cons_b], depth=depth)
    return worst


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()
    ref = a.ref.upper(); alt = a.alt.upper()

    report = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}",
                  modified_extractor=True, changes="qname fragment analysis; ref-consensus "
                  "window deviation check; window co-deviation scan; cycle distribution; "
                  "normal window error scan")

    bt = bam_access.open_tumor()
    tn = site_reads(bt, a.chrom, a.pos)
    t_feats, t_ref_r, t_alt_r, t_prim = standard_features(tn, ref, alt)
    cons, rdepths = consensus_by_pos(bt, a.chrom, a.pos, t_ref_r)
    dev_alt = window_deviation(bt, a.chrom, a.pos, t_alt_r, cons)
    dev_ref_sample = window_deviation(bt, a.chrom, a.pos, t_ref_r[:100], cons)
    alt_qnames = {r["qname"] for r in t_alt_r}
    co_dev = window_scan(bt, a.chrom, a.pos, ref, alt_qnames, cons)
    qn_counts = defaultdict(int)
    for r in t_alt_r:
        qn_counts[r["qname"]] += 1
    aln_by_qname = {}
    for r in tn:
        if is_clean_primary(r):
            aln_by_qname.setdefault(r["qname"], []).append(r)
    both_mates_alt = sum(1 for q, rs in aln_by_qname.items() if len(rs) > 1
                         and all(x["base"] == alt for x in rs))
    cycles = []
    for r in t_alt_r:
        aln = r["aln"]
        qlen = aln.query_length or len(aln.query_sequence)
        if r["qpos"] is not None and qlen:
            cycles.append(round(r["qpos"] / (qlen - 1), 3) if qlen > 1 else 0.0)
    report["tumor"] = dict(t_feats, win="extra features below",
        alt_distinct_qnames=len({r["qname"] for r in t_alt_r}),
        alt_fragments_with_both_mates_alt=both_mates_alt,
        alt_qname_multi_count={q: n for q, n in qn_counts.items() if n > 1},
        alt_cycle_dist=_agg(cycles),
        alt_cycle_frac=dict(sorted(((("q<0.2" if c < 0.2 else "q<0.4" if c < 0.4 else
            "q<0.6" if c < 0.6 else "q<0.8" if c < 0.8 else "q>=0.8")), )
            for c in cycles)) if False else None,
        alt_window_deviation_vs_ref_consensus=_agg([d["n_dev"] for d in dev_alt]),
        alt_reads_with_zero_window_deviation=sum(1 for d in dev_alt if d["n_dev"] == 0),
        ref_window_deviation_background=_agg([d["n_dev"] for d in dev_ref_sample]),
        ref_reads_with_zero_window_deviation_sample=sum(1 for d in dev_ref_sample if d["n_dev"] == 0),
        ref_ref_sample_n=len(dev_ref_sample),
        co_deviation_positions_in_window=co_dev,
        alt_read_detail=sorted(
            [dict(qname=r["qname"], read1=r["is_read1"],
                  strand=("-" if r["is_rev"] else "+"), bq=r["bq"], mapq=r["mapq"],
                  end_dist=r["end_dist"], cycle=round(r["qpos"] / ((r["aln"].query_length or len(r["aln"].query_sequence) - 1)), 3) if r["qpos"] is not None and (r["aln"].query_length or len(r["aln"].query_sequence)) > 1 else None,
                  nm=r["nm"], window_dev=next(d["n_dev"] for d in dev_alt if d["qname"] == r["qname"] and d["read1"] == r["is_read1"]))
             for r in t_alt_r], key=lambda x: (x["window_dev"], x["end_dist"])),
    )
    # normal
    bn = bam_access.open_normal()
    nn = site_reads(bn, a.chrom, a.pos)
    n_feats, n_ref_r, n_alt_r, n_prim = standard_features(nn, ref, alt)
    n_dev = window_deviation(bn, a.chrom, a.pos, n_ref_r[:60], cons)
    n_other = normal_window_max(bn, a.chrom, a.pos, ref)
    bn.close()
    report["normal"] = dict(n_feats,
        ref_window_deviation_background=_agg([d["n_dev"] for d in n_dev]),
        normal_window_max_nonref=n_other)
    report["consensus_ref_depth_at_site"] = rdepths.get(a.pos - 1)
    bt.close()

    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)

    print(f"# VAR0084 {a.chrom}:{a.pos} {ref}>{alt} modified extractor")
    print("TUMOR  depth=%s ref=%s alt=%s vaf=%s alt_distinct_qnames=%s both_mates_alt=%s"
          % (report["tumor"]["primary_depth"], report["tumor"]["ref_count"],
             report["tumor"]["alt_count"], report["tumor"]["vaf_from_reads"],
             report["tumor"]["alt_distinct_qnames"], report["tumor"]["alt_fragments_with_both_mates_alt"]))
    print("  alt_window_dev median=%s max=%s zero_dev=%s/%s | ref background median=%s zero=%s/%s"
          % (report["tumor"]["alt_window_deviation_vs_ref_consensus"]["median"],
             report["tumor"]["alt_window_deviation_vs_ref_consensus"]["max"],
             report["tumor"]["alt_reads_with_zero_window_deviation"], report["tumor"]["alt_count"],
             report["tumor"]["ref_window_deviation_background"]["median"],
             report["tumor"]["ref_reads_with_zero_window_deviation_sample"],
             report["tumor"]["ref_ref_sample_n"]))
    print("  cycle_dist=%s co_dev_hits=%s" % (report["tumor"]["alt_cycle_dist"],
                                              report["tumor"]["co_deviation_positions_in_window"]))
    print("NORMAL depth=%s ref=%s alt=%s window_max_nonref=%s ref_dev median=%s"
          % (report["normal"]["primary_depth"], report["normal"]["ref_count"],
             report["normal"]["alt_count"], report["normal"]["normal_window_max_nonref"],
             report["normal"]["ref_window_deviation_background"]["median"]))


if __name__ == "__main__":
    main()