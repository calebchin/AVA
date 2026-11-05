#!/usr/bin/env python
"""Modified COPY of the shared extract_pileup_features.py, for VAR0074 only.

Same core feature definitions as the shared extractor (same names), PLUS the
extra read-level features I judged relevant:
  - read1/read2 split of alt and ref reads (pair symmetry)
  - for each alt read: does its MATE also cover the locus, and with what base
    (overlapping-pair concordance: both mates alt = real, lone-mate alt = error)
  - ref-read NM (tumor) to gauge locus-wide mismatch burden
  - neighbor-position consensus (locus context), from ref reads at pos-1/+1
  - per-alt-read table with reference_end, qpos, read name
"""
import argparse, json, os, sys, statistics as st
import pysam
from scipy.stats import fisher_exact
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

END_NEAR = 5
END_NEAR_SOP = 30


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


def pileup_column(bam, chrom, pos0):
    """All pileup entries at a single column, no filters."""
    out = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            out.append(pr)
    return out


def profile_sample(bam, chrom, pos1, ref, alt):
    pos0 = pos1 - 1
    ref = ref.upper(); alt = alt.upper()
    reads, alns = [], []
    for pr in pileup_column(bam, chrom, pos0):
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
                          qpos=qpos, softclip=_softclip_len(aln),
                          is_dup=bool(aln.is_duplicate),
                          is_secondary=bool(aln.is_secondary),
                          is_supp=bool(aln.is_supplementary),
                          is_qcfail=bool(aln.is_qcfail),
                          proper_pair=bool(aln.is_proper_pair),
                          read1=bool(aln.is_read1), read2=bool(aln.is_read2),
                          ref_start=int(aln.reference_start),
                          ref_end=int(aln.reference_end) if aln.reference_end else None,
                          query_name=aln.query_name,
                          del_or_skip=(qpos is None)))
        alns.append(aln)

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

    # ---- extra features (my additions) ----
    # mate concordance: for each alt read, find its mate and read its base at the locus
    mate_rows, n_ov, n_ov_alt = [], 0, 0
    prim_aln = [aln for aln, r in zip(alns, reads)
                if is_primary(r) and not r["del_or_skip"]]
    prim_alts = [aln for aln, r in zip(prim_aln, prim) if r["base"] == alt]
    for aln in prim_alts:
        try:
            mate = bam.mate(aln)
        except Exception:
            mate_rows.append(dict(name=aln.query_name, mate_base=None,
                                  note="mate_not_in_file"))
            continue
        mb = None
        for pr in pileup_column(bam, chrom, pos0):
            a2 = pr.alignment
            if a2.query_name == aln.query_name and a2.is_read1 != aln.is_read1 \
               and not (a2.is_secondary or a2.is_supplementary or a2.is_duplicate
                        or a2.is_qcfail):
                if pr.query_position is not None:
                    mb = dict(base=a2.query_sequence[pr.query_position].upper(),
                              strand=("-" if a2.is_reverse else "+"),
                              is_dup=a2.is_duplicate)
        if mb is None:
            mate_rows.append(dict(name=aln.query_name, mate_base=None,
                                  note="mate_does_not_cover_locus"))
        else:
            n_ov += 1
            if mb["base"] == alt:
                n_ov_alt += 1
            mate_rows.append(dict(name=aln.query_name, mate_base=mb["base"],
                                  mate_strand=mb["strand"], mate_is_dup=mb["is_dup"]))
    # neighbor consensus from ref-call reads at pos-1 and pos+1 (locus context)
    ctx = dict(before=None, after=None)
    for off, key in ((-1, "before"), (1, "after")):
        counts = {}
        for pr in pileup_column(bam, chrom, pos0 + off):
            a2 = pr.alignment
            if pr.query_position is None or a2.query_sequence is None:
                continue
            if a2.is_secondary or a2.is_supplementary or a2.is_duplicate:
                continue
            b = a2.query_sequence[pr.query_position].upper()
            counts[b] = counts.get(b, 0) + 1
        ctx[key] = dict(sorted(counts.items(), key=lambda kv: -kv[1]))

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
        alt_duplicate_reads=sum(1 for r in reads if r["base"] == alt and r["is_dup"]),
        alt_secondary_or_supp_reads=sum(1 for r in reads if r["base"] == alt
                                        and (r["is_secondary"] or r["is_supp"])),
        # extras
        alt_read1=sum(1 for r in alt_r if r["read1"]),
        alt_read2=sum(1 for r in alt_r if r["read2"]),
        ref_read1=sum(1 for r in ref_r if r["read1"]),
        ref_read2=sum(1 for r in ref_r if r["read2"]),
        ref_nm=_agg([r["nm"] for r in ref_r]),
        all_primary_fwd=sum(1 for r in prim if not r["is_rev"]),
        all_primary_rev=sum(1 for r in prim if r["is_rev"]),
        alt_qlen=_agg([r["ref_end"] - r["ref_start"] if r["ref_end"] else None
                       for r in alt_r]),
        ref_qlen=_agg([r["ref_end"] - r["ref_start"] if r["ref_end"] else None
                       for r in ref_r]),
        alt_qpos_frac=_agg([round(r["qpos"] / (r["ref_end"] - r["ref_start"]) / 2, 2)
                            if r["ref_end"] else None for r in alt_r]),
        neighbor_context=ctx,
        mate_concordance=dict(n_mates_cover=n_ov, n_mates_alt=n_ov_alt,
                              per_pair=mate_rows),
    )
    feats["alt_read_table"] = [
        dict(name=r["query_name"], strand=("-" if r["is_rev"] else "+"), bq=r["bq"],
             mapq=r["mapq"], end_dist=r["end_dist"], nm=r["nm"], softclip=r["softclip"],
             ref_start=r["ref_start"], ref_end=r["ref_end"], read1=r["read1"],
             read2=r["read2"]) for r in alt_r[:200]]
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

    report = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}",
                  chrom=a.chrom, pos=a.pos, ref=a.ref.upper(), alt=a.alt.upper(),
                  genome="GRCh38", coord="1-based",
                  end_near_bp=END_NEAR, end_near_sop_bp=END_NEAR_SOP,
                  samples=["tumor", "normal"],
                  note="modified-copy extractor for VAR0074 (extra features, core defs identical)")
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

    for tag in ("tumor", "normal"):
        s = report[tag]
        print(f"{tag:6} depth={s['primary_depth']} ref={s['ref_count']} alt={s['alt_count']} "
              f"vaf={s['vaf_from_reads']} strand(f/r)={s['alt_strand_fwd']}/{s['alt_strand_rev']} "
              f"altR1/R2={s['alt_read1']}/{s['alt_read2']} refF/R={s['ref_strand_fwd']}/{s['ref_strand_rev']} "
              f"refNM(med/max)={s['ref_nm']['median']}/{s['ref_nm']['max']} "
              f"altNM(med/max)={s['alt_nm']['median']}/{s['alt_nm']['max']}")
    t = report["tumor"]
    print("neighbor context:", t["neighbor_context"])
    print("mate concordance: covered=%d alt_concordant=%d" %
          (t["mate_concordance"]["n_mates_cover"], t["mate_concordance"]["n_mates_alt"]))
    for m in t["mate_concordance"]["per_pair"]:
        print("  ", m)


if __name__ == "__main__":
    main()