#!/usr/bin/env python
"""VAR0002 modified extractor: base extractor + extra read-level features.

Extra features added on top of the shared extractor (all read-derived, no annotations):
  - fraction of the read where the alt base falls (read-internal position)
  - per-read other-mismatch profile in a +/-30bp window (nearest other mismatch on
    each alt read; count of alt reads with another mismatch within 15bp/30bp)
  - window-wide mismatch counts per read (alt vs ref reads) to detect an error cluster
  - local sequence context (majority base) +/-5bp and homopolymer run length at locus
  - insert size and mate-reverse orientation of alt reads
Nothing else changed; all features come only from the two alignment files.
"""
import argparse, json, os, sys, statistics as st
import pysam
from scipy.stats import fisher_exact
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

END_NEAR = 5
END_NEAR_SOP = 30
WINDOW = 30  # bp on each side for mismatch neighborhood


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
    # ---- pass 1: site pileup (identical to base extractor) ----
    per_read_id = {}  # id(aln) -> index into reads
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
            rec = dict(base=base, bq=bq, mapq=int(aln.mapping_quality),
                       is_rev=bool(aln.is_reverse), end_dist=end_dist, nm=nm,
                       softclip=_softclip_len(aln), is_dup=bool(aln.is_duplicate),
                       is_secondary=bool(aln.is_secondary), is_supp=bool(aln.is_supplementary),
                       is_qcfail=bool(aln.is_qcfail), proper_pair=bool(aln.is_proper_pair),
                       ref_start=int(aln.reference_start), del_or_skip=(qpos is None),
                       qpos=qpos, qlen=(aln.query_length or None),
                       insert_size=int(aln.template_length),
                       mate_rev=bool(aln.mate_is_reverse))
            reads.append(rec)
            per_read_id[id(aln)] = len(reads) - 1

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

    # ---- pass 2 (tumor extra views): per-read mismatch neighborhood & read position ----
    qpos_frac = []
    for r in alt_r:
        if r["qpos"] is not None and r["qlen"]:
            qpos_frac.append(round(r["qpos"] / (r["qlen"] - 1), 3))
    feats["alt_read_pos_frac"] = _agg(qpos_frac)

    # window mismatch profile: compare each read's bases to the per-column majority base
    w_lo, w_hi = pos0 - WINDOW, pos0 + WINDOW + 1
    col_major = {}   # refpos -> majority base (among primary reads)
    col_alt_frac = {}  # refpos -> fraction of primary reads differing from majority
    read_id_key = {}
    win = dict(other_mm_w15=0, other_mm_w30=0, nearest_other_mm=[], has_other_mm=[])
    alt_reads_win_mm = []   # per-alt-read: list of (refpos, base) mismatches in window
    ref_reads_win_mm_n = []
    alt_names = set()
    prim_bases = []
    for col in bam.pileup(chrom, w_lo, w_hi, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        rp = col.reference_pos
        entries = []
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            entries.append((aln, qp, aln.query_sequence[qp].upper()))
        if not entries:
            continue
        bases = [b for _, _, b in entries]
        maj = max(set(bases), key=bases.count)
        col_major[rp] = maj
        nmm = sum(1 for b in bases if b != maj)
        col_alt_frac[rp] = round(nmm / len(bases), 3)
        prim_bases.append(maj)
        base_extractor_idx = None
    # identify alt reads by qname + strand + start (stable across pileups)
    alt_keys = {(r["ref_start"], r["is_rev"]) for r in alt_r}
    # per-read window mismatches
    win_by_read = {}
    for col in bam.pileup(chrom, w_lo, w_hi, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        rp = col.reference_pos
        if rp == pos0:
            continue  # skip the variant column itself
        maj = col_major.get(rp)
        if maj is None:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qp].upper()
            if b != maj:
                key = (int(aln.reference_start), bool(aln.is_reverse))
                d = abs(rp - pos0)
                win_by_read.setdefault(key, []).append((rp, d, b, int(aln.query_qualities[qp]) if aln.query_qualities else None))
    # map alt reads to window mismatch lists
    alt_win_mms = []
    for r in alt_r:
        key = (r["ref_start"], r["is_rev"])
        mms = win_by_read.get(key, [])
        alt_win_mms.append(mms)
        others = sorted(d for _, d, _, _ in mms)
        win["nearest_other_mm"].append(min(others) if others else None)
        win["has_other_mm"].append(bool(others))
        win["other_mm_w15"] += sum(1 for d, _, _, _ in [(x[1], 0, 0, 0) for x in mms] if d <= 15)
        for rp, d, b, bq in mms:
            if d <= 15:
                win["other_mm_w15"] += 0  # counted above; keep simple loop instead
    # simpler recount
    win = dict(other_mm_w15=0, other_mm_w30=0, nearest_other_mm=[], has_other_mm=[])
    alt_win_detail = []
    for r, mms in zip(alt_r, alt_win_mms):
        others = sorted(m[1] for m in mms)
        win["nearest_other_mm"].append(min(others) if others else None)
        win["has_other_mm"].append(bool(others))
        win["other_mm_w15"] += sum(1 for m in mms if m[1] <= 15)
        win["other_mm_w30"] += len(mms)
        alt_win_detail.append([dict(rp=m[0] - pos0, d=m[1], base=m[2], bq=m[3]) for m in mms])
    nmm_ref = []
    ref_keys_seen = set()
    for r in ref_r:
        key = (r["ref_start"], r["is_rev"])
        nmm_ref.append(len(win_by_read.get(key, [])))
    feats["alt_window_mismatch"] = win
    feats["alt_window_mismatch_detail"] = alt_win_detail
    feats["ref_reads_window_mm_n"] = _agg(nmm_ref)
    feats["ref_reads_with_window_mm"] = sum(1 for x in nmm_ref if x > 0)

    # local context from majority bases +/-5bp
    ctx = "".join(col_major.get(pos0 + i, "?") for i in range(-5, 6))
    feats["context_pm5"] = ctx
    # homopolymer run length at locus (majority bases)
    base = col_major.get(pos0, ref)
    fwd_run = 0
    i = 1
    while col_major.get(pos0 + i) == base:
        fwd_run += 1; i += 1
    bwd_run = 0
    i = 1
    while col_major.get(pos0 - i) == base:
        bwd_run += 1; i += 1
    feats["ref_base_homopolymer_run_1based"] = fwd_run + bwd_run + 1

    # alt fragment orientation
    feats["alt_insert_size"] = _agg([r["insert_size"] if r["insert_size"] else None for r in alt_r])
    feats["alt_mate_rev"] = sum(1 for r in alt_r if r["mate_rev"])

    feats["alt_read_table"] = [
        dict(strand=("-" if r["is_rev"] else "+"), bq=r["bq"], mapq=r["mapq"],
             end_dist=r["end_dist"], nm=r["nm"], softclip=r["softclip"], ref_start=r["ref_start"],
             qpos_frac=(round(r["qpos"] / (r["qlen"] - 1), 3) if r["qpos"] is not None and r["qlen"] else None),
             insert_size=r["insert_size"], window_mms=[
                 dict(off=m[0] - pos0, d=m[1], base=m[2], bq=m[3]) for m in
                 win_by_read.get((r["ref_start"], r["is_rev"]), [])])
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
        note=("Modified extractor (VAR0002 copy): base features + alt read-internal "
              "position, +/-30bp other-mismatch neighborhood, context, insert size."),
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

    print(f"# {report['variant_id']} {report['locus']} {report['ref']}>{report['alt']} (full record: {a.out})")
    t, n = report["tumor"], report["normal"]
    print("TUMOR alt pos_frac:", t["alt_read_pos_frac"])
    print("TUMOR window other-mm (w15):", t["alt_window_mismatch"])
    print("TUMOR ref-reads window mm n:", t["ref_reads_window_mm_n"], "reads_with_mm:", t["ref_reads_with_window_mm"])
    print("TUMOR context_pm5:", t["context_pm5"], "hp_run:", t["ref_base_homopolymer_run_1based"])
    print("TUMOR alt insert:", t["alt_insert_size"], "mate_rev:", t["alt_mate_rev"], "/", t["alt_count"])
    print("tumor alt:", t["alt_count"], "ref:", t["ref_count"], "depth:", t["primary_depth"],
          "vaf:", t["vaf_from_reads"], "normal alt:", n["alt_count"], "depth:", n["primary_depth"])


if __name__ == "__main__":
    main()