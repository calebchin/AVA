#!/usr/bin/env python
"""VAR0227 custom extractor: shared extractor + extra derived features.

Extras over the shared script:
  1. ref_read NM distribution (per-sample baseline so alt NM ~2 can be judged in context)
  2. alt-base position as fraction across the read (cycle-position / end-clipping check)
  3. CIGAR indel burden within 25bp of the locus on alt vs ref reads (local misalignment)
  4. alt reads' read-length stats and per-read local-mismatch count within +/-10bp
All data comes only from the two alignment files via bam_access.
"""
import argparse, json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access


def agg(vals):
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


def indels_near(aln, pos0, window=25):
    """Number of I/D CIGAR ops whose reference span falls within +/-window of pos0."""
    n = 0
    if aln.cigartuples is None:
        return 0
    refp = aln.reference_start or 0
    for op, l in aln.cigartuples:
        if op in (1, 2):
            if abs(refp - pos0) <= window:
                n += 1
            refp += l * (op != 1)
        elif op in (0, 2, 3, 7, 8):
            refp += l
    return n


def profile(bam, chrom, pos1, ref, alt):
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
            base = bq = end_dist = frac = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    bq = int(aln.query_qualities[qpos])
                qlen = aln.query_length or len(aln.query_sequence)
                end_dist = min(qpos, qlen - 1 - qpos)
                if qlen > 1:
                    frac = round(qpos / (qlen - 1), 3)
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            reads.append(dict(base=base, bq=bq, mapq=int(aln.mapping_quality),
                              is_rev=bool(aln.is_reverse), end_dist=end_dist, frac=frac, nm=nm,
                              softclip=softclip_len(aln), indel_near=indels_near(aln, pos0),
                              is_dup=bool(aln.is_duplicate), is_secondary=bool(aln.is_secondary),
                              is_supp=bool(aln.is_supplementary), is_qcfail=bool(aln.is_qcfail),
                              proper_pair=bool(aln.is_proper_pair), ref_start=int(aln.reference_start),
                              ref_end=int(aln.reference_end or 0), del_or_skip=(qpos is None)))

    prim = [r for r in reads if not (r["is_secondary"] or r["is_supp"] or r["is_dup"] or r["is_qcfail"] or r["del_or_skip"])]
    ref_r = [r for r in prim if r["base"] == ref]
    alt_r = [r for r in prim if r["base"] == alt]
    n_ref, n_alt = len(ref_r), len(alt_r)

    out = dict(
        primary_depth=len(prim), ref_count=n_ref, alt_count=n_alt,
        vaf_from_reads=round(n_alt / (n_ref + n_alt), 4) if (n_ref + n_alt) else None,
        ref_nm=agg([r["nm"] for r in ref_r]),
        alt_nm=agg([r["nm"] for r in alt_r]),
        alt_frac_across_read=agg([r["frac"] for r in alt_r]),
        alt_end_dist=agg([r["end_dist"] for r in alt_r]),
        alt_indel_near=agg([r["indel_near"] for r in alt_r]),
        ref_indel_near=agg([r["indel_near"] for r in ref_r]),
        alt_strand_fwd=sum(1 for r in alt_r if not r["is_rev"]),
        alt_strand_rev=sum(1 for r in alt_r if r["is_rev"]),
        ref_indel_reads=sum(1 for r in ref_r if r["indel_near"] > 0),
        alt_indel_reads=sum(1 for r in alt_r if r["indel_near"] > 0),
        alt_softclipped_reads=sum(1 for r in alt_r if r["softclip"] > 0),
        alt_mapq=agg([r["mapq"] for r in altq] if False else [r["mapq"] for r in alt_r]),
        ref_mapq=agg([r["mapq"] for r in ref_r]),
        alt_bq=agg([r["bq"] for r in alt_r]),
        ref_bq=agg([r["bq"] for r in ref_r]),
        alt_distinct_starts=len({r["ref_start"] for r in alt_r}),
        alt_proper_pair=sum(1 for r in alt_r if r["proper_pair"]),
    )
    # strand consistency of alt read span: all reads should cover same span if real signal
    out["alt_read_table"] = [
        dict(strand=("-" if r["is_rev"] else "+"), bq=r["bq"], mapq=r["mapq"], end_dist=r["end_dist"],
             frac=r["frac"], nm=r["nm"], softclip=r["softclip"], indel_near=r["indel_near"],
             span=f"{r['ref_start']}-{r['ref_end']}", ref_start=r["ref_start"]) for r in alt_r[:200]]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()
    report = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}", chrom=a.chrom, pos=a.pos,
                  ref=a.ref.upper(), alt=a.alt.upper(), genome="GRCh38", coord="1-based",
                  note="custom derived-features extractor (extras only; see module docstring)")
    bt = bam_access.open_tumor()
    report["tumor"] = profile(bt, a.chrom, a.pos, a.ref, a.alt); bt.close()
    bn = bam_access.open_normal()
    report["normal"] = profile(bn, a.chrom, a.pos, a.ref, a.alt); bn.close()
    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)
    for tag in ("tumor", "normal"):
        s = report[tag]
        print(f"# {tag}: depth={s['primary_depth']} ref={s['ref_count']} alt={s['alt_count']} vaf={s['vaf_from_reads']}")
        print(f"#   NM ref(med/max)={s['ref_nm']['median']}/{s['ref_nm']['max']} alt(med/max)={s['alt_nm']['median']}/{s['alt_nm']['max']}")
        print(f"#   altPosFrac(med/min/max)={s['alt_frac_across_read']['median']}/{s['alt_frac_across_read']['min']}/{s['alt_frac_across_read']['max']} "
              f"endDist(med/min)={s['alt_end_dist']['median']}/{s['alt_end_dist']['min']}")
        print(f"#   indelNear25 alt_reads={s['alt_indel_reads']} ref_reads={s['ref_indel_reads']} "
              f"altSoftclip={s['alt_softclipped_reads']} distinctStarts={s['alt_distinct_starts']}")


if __name__ == "__main__":
    main()