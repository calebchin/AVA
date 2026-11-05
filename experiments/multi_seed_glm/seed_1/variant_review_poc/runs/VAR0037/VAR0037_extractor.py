#!/usr/bin/env python
"""Modified copy of the shared extractor for VAR0037 (chr5:40356704 T>C).

Adds, on top of the stock report:
  1. neighbour-window scan: per-position non-consensus base counts across a
     +/-50 bp window around the locus (a mapping/paralog artifact usually shows a
     cluster of low-frequency mismatches around the candidate).
  2. per-alt-read: query position (cycle), mate reference start, insert size
     (TLEN), full CIGAR, and the read's own sequence context +/-3 bp around the site.
  3. aggregate TLEN stats for alt vs ref reads.
Everything else is identical to the shared script (same feature definitions).
"""
import argparse, json, sys, statistics as st
import pysam
from scipy.stats import fisher_exact
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

END_NEAR = 5
END_NEAR_SOP = 30
WINDOW = 50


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


def _has_indel(aln):
    for op, l in (aln.cigartuples or []):
        if op in (1, 2):  # I / D
            return True
    return False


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
            qlen = None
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
            seq_ctx = None
            if qpos is not None and aln.query_sequence is not None and 3 <= qpos < len(aln.query_sequence) - 3:
                seq_ctx = aln.query_sequence[qpos - 3:qpos + 4].upper()
            reads.append(dict(base=base, bq=bq, mapq=int(aln.mapping_quality),
                              is_rev=bool(aln.is_reverse), end_dist=end_dist, nm=nm,
                              qlen=qlen, qpos=qpos, seq_ctx=seq_ctx,
                              softclip=_softclip_len(aln), is_dup=bool(aln.is_duplicate),
                              is_secondary=bool(aln.is_secondary), is_supp=bool(aln.is_supplementary),
                              is_qcfail=bool(aln.is_qcfail), proper_pair=bool(aln.is_proper_pair),
                              ref_start=int(aln.reference_start),
                              mate_start=aln.next_reference_start,
                              tlen=aln.template_length,
                              cigar=aln.cigarstring,
                              indel=_has_indel(aln),
                              del_or_skip=(qpos is None)))

    prim = [r for r in reads if not (r["is_secondary"] or r["is_supp"] or r["is_dup"] or r["is_qcfail"])
            and not r["del_or_skip"]]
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
        alt_within_30bp_of_end=sum(1 for d in end_dists if d <= END_NEAR_SOP),
        alt_nm=_agg([r["nm"] for r in alt_r]), alt_softclip=_agg([r["softclip"] for r in alt_r]),
        alt_softclipped_reads=sum(1 for r in alt_r if r["softclip"] > 0),
        alt_distinct_fragment_starts=distinct_starts,
        alt_proper_pair=sum(1 for r in alt_r if r["proper_pair"]),
        alt_duplicate_reads=sum(1 for r in reads if r["base"] == alt and r["is_dup"]),
        alt_secondary_or_supp_reads=sum(1 for r in reads if r["base"] == alt and (r["is_secondary"] or r["is_supp"])),
        alt_reads_with_indel=sum(1 for r in alt_r if r["indel"]),
        ref_reads_with_indel=sum(1 for r in ref_r if r["indel"]),
    )

    # --- 1: neighbour-window scan, +/- WINDOW bp ---
    other_positions = []
    lo = max(0, pos0 - WINDOW)
    hi = pos0 + WINDOW  # pysam region is 0-based half-open
    for col in bam.pileup(chrom, lo, hi, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if p == pos0:
            continue
        counts = {}
        depth = 0
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is None or aln.query_sequence is None:
                continue
            depth += 1
            b = aln.query_sequence[pr.query_position].upper()
            counts[b] = counts.get(b, 0) + 1
        if depth == 0:
            continue
        major = max(counts, key=lambda k: counts[k])
        tot_major = counts.get(major, 0)
        tot_rest = depth - tot_major
        if 0 < tot_rest:
            other_positions.append(dict(
                pos1=p + 1, depth=depth, consensus=major,
                non_consensus_count=tot_rest,
                non_consensus_frac=round(tot_rest / depth, 3),
                counts=dict(sorted(counts.items(), key=lambda kv: -kv[1]))))
    feats["neighbour_non_consensus_positions"] = other_positions
    feats["neighbour_window_bp"] = WINDOW
    feats["n_neighbour_positions_with_nonconsensus"] = len(other_positions)
    feats["max_neighbour_nonconsensus_count"] = max(
        (o["non_consensus_count"] for o in other_positions if o["pos1"] != pos1), default=0)

    # --- 2: per-alt-read detail ---
    feats["alt_read_table"] = [
        dict(strand=("-" if r["is_rev"] else "+"), bq=r["bq"], mapq=r["mapq"],
             end_dist=r["end_dist"], nm=r["nm"], softclip=r["softclip"],
             ref_start=r["ref_start"], qpos=r["qpos"],
             cycle_frac=(round(r["qpos"] / r["qlen"], 3) if r["qpos"] is not None and r["qlen"] else None),
             mate_start=r["mate_start"], tlen=r["tlen"], cigar=r["cigar"],
             indel=r["indel"], seq_ctx=r["seq_ctx"], is_dup=r["is_dup"],
             proper_pair=r["proper_pair"])
        for r in alt_r[:200]]

    # --- 3: aggregates ---
    feats["mate_start_set"] = sorted({r["mate_start"] for r in alt_r if r["mate_start"] is not None})
    feats["tlen_abs_agg"] = _agg([abs(r["tlen"]) for r in alt_r if r["tlen"] is not None and r["tlen"] != 0])
    feats["ref_tlen_abs_agg"] = _agg([abs(r["tlen"]) for r in ref_r if r["tlen"] is not None and r["tlen"] != 0])
    feats["other_reads_detail"] = [dict(base=r["base"]) for r in oth_r[:50]]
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
                  coord="1-based", modified_copy=True,
                  mods=["neighbour_window_scan_pm50bp", "cycle_mate_tlen_cigar_per_alt_read",
                        "seq_context_pm3bp", "cigar_string_per_alt_read", "tlen_aggregates"])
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
    print("modified-copy output ->", a.out)
    for s in ("tumor", "normal"):
        d = report[s]
        print(f"{s.upper()} depth={d['primary_depth']} alt={d['alt_count']} "
              f"neighbour_nonconsensus_positions={d['n_neighbour_positions_with_nonconsensus']} "
              f"max_neighbour_nonconsensus={d['max_neighbour_nonconsensus_count']} "
              f"tlen_abs(med)={d['tlen_abs_agg']['median']} "
              f"alt_indel_reads={d['alt_reads_with_indel']} "
              f"mate_starts_n={len(d['mate_start_set'])}")


if __name__ == "__main__":
    main()