#!/usr/bin/env python
"""VAR0235 modified extractor copy (base: shared extract_pileup_features.py).

Single-pileup-pass design (one window pileup per sample; the remote HTTPS BAM
stream failed on repeated seek-heavy pileup calls). Computes the same core
locus features as the shared script, plus these ADDED features:
  1. ref-read NM background (median/mean/max, count NM>=3) for tumor + normal.
  2. local mismatch-noise profile over +/-80bp: per-column fraction of reads
     disagreeing with the column consensus; columns >3% noisy are listed.
  3. per-alt-read: offsets (relative to the locus) of the read's other
     consensus mismatches -- how far away the extra NM mismatches fall.
"""
import argparse, json, sys, statistics as st
import pysam
from scipy.stats import fisher_exact
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

END_NEAR = 5
END_NEAR_SOP = 30
WINDOW = 80
MIN_COL_DEPTH = 20


def _agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


def profile_sample(bam, chrom, pos1, ref, alt):
    pos0 = pos1 - 1
    ref = ref.upper(); alt = alt.upper()
    w0, w1 = pos0 - WINDOW, pos0 + WINDOW + 1

    locus_reads = []       # records for reads overlapping the locus column
    col_counts = {}        # pos1 -> base -> count (primary reads, window)
    read_mm = {}           # query_name -> {"strand":..,"other_mm_offsets":[..]}
    read_locus = {}        # query_name -> record at locus column

    for col in bam.pileup(chrom, w0, w1, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        p1 = p + 1
        for pr in col.pileups:
            al = pr.alignment
            if al.is_secondary or al.is_supplementary or al.is_duplicate or al.is_qcfail:
                continue
            q = pr.query_position
            if col.reference_pos == pos0:
                qlen = al.query_length or len(al.query_sequence)
                rec = dict(name=al.query_name,
                           base=None if q is None else al.query_sequence[q].upper(),
                           bq=None if q is None or al.query_qualities is None else int(al.query_qualities[q]),
                           mapq=int(al.mapping_quality),
                           is_rev=bool(al.is_reverse),
                           end_dist=None if q is None else min(q, qlen - 1 - q),
                           softclip=sum(l for op, l in (al.cigartuples or []) if op == 4),
                           proper_pair=bool(al.is_proper_pair),
                           del_or_skip=(q is None),
                           ref_start=int(al.reference_start))
                try:
                    rec["nm"] = int(al.get_tag("NM"))
                except KeyError:
                    rec["nm"] = None
                locus_reads.append(rec)
                if q is not None and rec["base"] is not None:
                    read_locus[al.query_name] = rec
            if q is not None and al.query_sequence is not None:
                b = al.query_sequence[q].upper()
                col_counts.setdefault(p1, {}).setdefault(b, 0)
                col_counts[p1][b] += 1

    # consensus + noise profile
    consensus = {}
    noise = []
    for p1, cc in sorted(col_counts.items()):
        tot = sum(cc.values())
        if tot < MIN_COL_DEPTH:
            continue
        b, n = max(cc.items(), key=lambda kv: kv[1])
        if b == "*":
            frac = n / tot
            if frac > 0.03:
                noise.append(dict(pos=p1, kind="indel_frac", frac=round(frac, 4)))
            continue
        consensus[p1] = b
        frac = (tot - n) / tot
        if frac > 0.03 and p1 != pos1:
            bases = {bb: round(nn / tot, 4) for bb, nn in cc.items()
                     if bb != b and nn / tot > 0.005}
            noise.append(dict(pos=p1, cons=b, non_cons_frac=round(frac, 4), bases=bases))

    # per-read other-mismatch offsets (vs consensus), excluding the locus itself
    for col in bam.pileup(chrom, w0, w1, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p1 = col.reference_pos + 1
        cons = consensus.get(p1)
        if cons is None or p1 == pos1:
            continue
        for pr in col.pileups:
            al = pr.alignment
            if al.is_secondary or al.is_supplementary or al.is_duplicate or al.is_qcfail:
                continue
            q = pr.query_position
            if q is None:
                continue
            if al.query_sequence[q].upper() != cons:
                ent = read_mm.setdefault(al.query_name, {"strand": "-" if al.is_reverse else "+", "other_mm_offsets": []})
                ent["other_mm_offsets"].append(p1 - pos1)

    # classify locus reads
    def is_ok(r):
        return not r["del_or_skip"] and r["base"] is not None
    prim = [r for r in locus_reads if is_ok(r)]
    ref_r = [r for r in prim if r["base"] == ref]
    alt_r = [r for r in prim if r["base"] == alt]
    oth_r = [r for r in prim if r["base"] not in (ref, alt)]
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
        total_reads_at_site=len(locus_reads), primary_depth=n_ref + n_alt + n_oth,
        ref_count=n_ref, alt_count=n_alt, other_base_count=n_oth,
        del_or_skip_count=sum(1 for r in locus_reads if r["del_or_skip"]),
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
        alt_proper_pair=sum(1 for r in alt_r if r["proper_pair"]), alt_duplicate_reads=0,
        alt_secondary_or_supp_reads=0)
    feats["alt_read_table"] = [
        dict(strand=("-" if r["is_rev"] else "+"), bq=r["bq"], mapq=r["mapq"],
             end_dist=r["end_dist"], nm=r["nm"], softclip=r["softclip"], ref_start=r["ref_start"])
        for r in alt_r[:200]]

    # ADDED FEATURES
    feats["ref_nm"] = _agg([r["nm"] for r in ref_r])
    feats["ref_reads_nm_ge3"] = sum(1 for r in ref_r if r["nm"] is not None and r["nm"] >= 3)
    feats["local_noise_cols_gt3pct"] = noise[:15]
    feats["n_window_cols_scanned"] = len([1 for cc in col_counts.values() if sum(cc.values()) >= MIN_COL_DEPTH])
    detail = []
    for r in alt_r:
        info = read_mm.get(r["name"], {})
        offs = sorted(info.get("other_mm_offsets", []), key=lambda o: abs(o))
        detail.append(dict(name=r["name"], strand="-" if r["is_rev"] else "+",
                           bq=r["bq"], mapq=r["mapq"], end_dist=r["end_dist"], nm=r["nm"],
                           n_other_mm=len(offs),
                           other_mm_offsets=offs,
                           other_mm_within_30bp=sum(1 for o in offs if abs(o) <= 30)))
    feats["alt_read_detail"] = detail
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
                  coord="1-based", end_near_bp=END_NEAR, end_near_sop_bp=END_NEAR_SOP,
                  window_bp=WINDOW, samples=["tumor", "normal"],
                  notes=("modified extractor copy: single-pass window pileup; adds "
                         "ref NM background, local +/-80bp mismatch-noise profile, "
                         "and per-alt-read other-mismatch offsets"))
    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        report[tag] = profile_sample(bam, a.chrom, a.pos, a.ref, a.alt)
        bam.close()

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
                f"altNM(med/min/max)={s['alt_nm']['median']}/{s['alt_nm']['min']}/{s['alt_nm']['max']} "
                f"refNM(med/mean/max)={s['ref_nm']['median']}/{s['ref_nm']['mean']}/{s['ref_nm']['max']} "
                f"refNMge3={s['ref_reads_nm_ge3']} altNearEnd5={s['alt_within_5bp_of_end']} "
                f"altNearEnd30={s['alt_within_30bp_of_end']} Starts={s['alt_distinct_fragment_starts']}/{s['alt_count']} "
                f"noiseCols={len(s['local_noise_cols_gt3pct'])}")
    print(f"# {report['variant_id']} {report['locus']} {report['ref']}>{report['alt']} (full: {a.out})")
    print(line("TUMOR ", report["tumor"]))
    print(line("NORMAL", report["normal"]))
    for d in report["tumor"]["alt_read_detail"]:
        print("ALT-READ", d["name"][:12], d["strand"], "bq", d["bq"], "enddist", d["end_dist"],
              "nm", d["nm"], "n_other_mm", d["n_other_mm"], "within30", d["other_mm_within_30bp"],
              "offsets", d["other_mm_offsets"][:10])
    print("TUMOR NOISE>3%:", json.dumps(report["tumor"]["local_noise_cols_gt3pct"]))
    print("NORMAL NOISE>3%:", json.dumps(report["normal"]["local_noise_cols_gt3pct"]))


if __name__ == "__main__":
    main()