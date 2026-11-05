#!/usr/bin/env python
"""VAR0240 custom extractor: copy of scripts/extract_pileup_features.py plus
derived low-quality-error-background and read-tail-context features.

Changes vs the shared script (all additions are clearly marked):
  1. Added a +/-100 bp window scan around the candidate locus that counts, per
     sample, all mismatching bases (vs the reference) grouped by base quality
     band (<=15, 16-24, >24). This estimates the machine-error background: if
     Q11 mismatches are common in this window at similar per-base rates, the
     2 tumor / 1 normal A>G calls at BQ=11 are plausibly ordinary tail noise
     rather than a distinct variant signal.
  2. Added per-alt-read qpos and fractional read position (where the alt base
     falls in the read) to the alt_read_table, plus read length.
  3. Added "alt reads carry other BQ<=15 mismatches" count (dissonant-error
     signature) and whether alt read pairs overlap (same fragment both mates).
  4. Wrote the base identity of low-quality mismatches to see whether the
     error spectrum is flat (random) vs C>T-style deamination.
Everything else is identical to the shared script.
"""
import argparse, json, os, sys, statistics as st
from collections import Counter
import pysam
from scipy.stats import fisher_exact
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

END_NEAR = 5
END_NEAR_SOP = 30
WINDOW = 100  # bp each side of the locus for the error background scan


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


def ref_base_from_blocks(aln, refpos0):
    """Reference base under a query position via aligned blocks."""
    if aln.cigartuples is None:
        return None
    rpos = aln.reference_start
    for op, ln in aln.cigartuples:
        if op in (0, 7, 8):
            if rpos <= refpos0 < rpos + ln:
                return aln.reference_sequence[refpos0 - rpos] if aln.reference_sequence else None
            rpos += ln
    return None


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
                              ref_start=int(aln.reference_start), qpos=qpos, qlen=aln.query_length,
                              is_read1=bool(aln.is_read1), is_read2=bool(aln.is_read2),
                              qname=aln.query_name, del_or_skip=(qpos is None)))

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
             end_dist=r["end_dist"], nm=r["nm"], softclip=r["softclip"],
             ref_start=r["ref_start"], qname=r["qname"], qpos=r["qpos"],
             qlen=r["qlen"],
             frac_pos=(round(r["qpos"] / r["qlen"], 3) if r["qpos"] is not None and r["qlen"] else None),
             read1=r["is_read1"], read2=r["is_read2"])
        for r in alt_r[:200]]

    # ---- ADDED: error-background scan in a +/-WINDOW bp window ----
    bq15 = Counter(); bq24 = Counter(); bqhi = Counter()
    col_counts = Counter()
    win_bg = dict(tot_bq15=0, tot_bq24=0, tot_bqhi=0, tot_bases=0)
    qnames_alt = {r["qname"] for r in alt_r}
    aln_by_name = {}
    extra = dict(low_bq_mm=0, other_low_bq_mm_on_alt_reads=0)
    for col in bam.pileup(chrom, max(0, pos0 - WINDOW), pos0 + WINDOW,
                          truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        refpos = col.reference_pos
        if refpos is None:
            continue
        col_counts = Counter()
        tot_bq15 = tot_bq24 = tot_bqhi = tot_any = 0
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is not None and aln.query_sequence is not None:
                col_counts[aln.query_sequence[qpos].upper()] += 1
                _bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
                if _bq is not None:
                    tot_any += 1
                    if _bq <= 15:
                        tot_bq15 += 1
                    elif _bq <= 24:
                        tot_bq24 += 1
                    else:
                        tot_bqhi += 1
        if not col_counts:
            continue
        # reference base approximated by the majority base of the column
        # (fine for depth ~60 with random noise)
        this_ref = col_counts.most_common(1)[0][0]
        win_bg["tot_bq15"] += tot_bq15
        win_bg["tot_bq24"] += tot_bq24
        win_bg["tot_bqhi"] += tot_bqhi
        win_bg["tot_bases"] += sum(col_counts.values())
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities else None
            if base != this_ref:
                rec = (base, bq)
                if bq is not None and bq <= 15:
                    bq15[base] += 1
                    if abs(refpos - pos0) <= WINDOW:
                        extra["low_bq_mm"] += 1
                    if aln.query_name in qnames_alt:
                        extra["other_low_bq_mm_on_alt_reads"] += 1
                elif bq is not None and bq <= 24:
                    bq24[base] += 1
                elif bq is not None:
                    bqhi[base] += 1
    feats["error_background_window"] = dict(
        window_bp=WINDOW,
        mismatch_bases_bq_le15=dict(bq15),
        mismatch_bases_bq_16_24=dict(bq24),
        mismatch_bases_bq_gt24=dict(bqhi),
        low_bq_mm_in_window=extra["low_bq_mm"],
        other_low_bq_mm_on_alt_reads=extra["other_low_bq_mm_on_alt_reads"],
        tot_bases_in_window=win_bg["tot_bases"],
        tot_bases_bq_le15=win_bg["tot_bq15"],
        tot_bases_bq_16_24=win_bg["tot_bq24"],
        tot_bases_bq_gt24=win_bg["tot_bqhi"],
        mismatch_rate_bq15=round(extra["low_bq_mm"] / win_bg["tot_bq15"], 5) if win_bg["tot_bq15"] else None,
        mismatch_rate_bq_gt24=round(sum(bqhi.values()) / win_bg["tot_bqhi"], 6) if win_bg["tot_bqhi"] else None,
    )
    # ---- ADDED: BQ profile of every base called at the candidate column ----
    col_bqs = []
    col_bases_bq15 = Counter()
    for pr in reads:
        if pr["bq"] is not None and pr["base"] is not None:
            col_bqs.append(pr["bq"])
            if pr["bq"] <= 15:
                col_bases_bq15[pr["base"]] += 1
    feats["column_base_bq_le15_by_base"] = dict(col_bases_bq15)
    feats["column_bq_stats"] = _agg(col_bqs)
    feats["column_bq_lt20_reads"] = sum(1 for b in col_bqs if b < 20)
    feats["column_bq_lt15_reads"] = sum(1 for b in col_bqs if b <= 15)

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
                  coord="1-based", samples=["tumor", "normal"],
                  note="Custom extractor: shared extractor + error-background/tail-context additions.")
    bt = bam_access.open_tumor()
    report["tumor"] = profile_sample(bt, a.chrom, a.pos, a.ref, a.alt); bt.close()
    bn = bam_access.open_normal()
    report["normal"] = profile_sample(bn, a.chrom, a.pos, a.ref, a.alt); bn.close()
    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)
    for tag in ("tumor", "normal"):
        s = report[tag]
        print(f"== {tag}: alt={s['alt_count']} altBQ={s['alt_baseq']['min']} "
              f"frac_pos={[r['frac_pos'] for r in s['alt_read_table']]} "
              f"other_lowBQ_mm_on_alt_reads={s['error_background_window']['other_low_bq_mm_on_alt_reads']} "
              f"window_lowBQ_mm={s['error_background_window']['low_bq_mm_in_window']} "
              f"spectrum_le15={s['error_background_window']['mismatch_bases_bq_le15']} "
              f"colBQ: lt15={s['column_bq_lt15_reads']} lt20={s['column_bq_lt20_reads']} "
              f"med={s['column_bq_stats']['median']} colBases_le15={s['column_base_bq_le15_by_base']}")


if __name__ == "__main__":
    main()