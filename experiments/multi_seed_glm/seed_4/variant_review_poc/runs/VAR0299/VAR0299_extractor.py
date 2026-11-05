#!/usr/bin/env python
"""Modified copy of extract_pileup_features.py for VAR0299.

Changes vs the shared script (both additions only, no behavior of the base
features altered):
  1. ref_readend_dist: the same end_dist (distance from the variant base to the
     nearest read end, in bp) computed for REF reads, so the alt reads' 6-12bp
     near-end placement can be compared to what is locus-typical.
  2. read_lengths: query length distribution of primary reads (to interpret
     what 6-12bp from an end means for typical read lengths).
  3. ref_nm (mismatch burden of ref reads), for comparison against alt NM.
  4. ref_read_table (first 200 ref reads: strand/bq/mapq/end_dist/nm/ref_start).
  5. Other-base reads table (bq/mapq/end_dist) to make sure nothing was hidden.
"""
import argparse, json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access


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
            reads.append(dict(base=base, bq=bq, mapq=int(aln.mapping_quality),
                              is_rev=bool(aln.is_reverse), end_dist=end_dist, nm=nm,
                              softclip=_softclip_len(aln), is_dup=bool(aln.is_duplicate),
                              is_secondary=bool(aln.is_secondary), is_supp=bool(aln.is_supplementary),
                              is_qcfail=bool(aln.is_qcfail), proper_pair=bool(aln.is_proper_pair),
                              ref_start=int(aln.reference_start), del_or_skip=(qpos is None),
                              qlen=qlen, offset=qpos))

    def is_primary(r):
        return not (r["is_secondary"] or r["is_supp"] or r["is_dup"] or r["is_qcfail"])
    prim = [r for r in reads if is_primary(r) and not r["del_or_skip"]]
    ref_r = [r for r in prim if r["base"] == ref]
    alt_r = [r for r in prim if r["base"] == alt]
    oth_r = [r for r in prim if r["base"] not in (ref, alt) and r["base"] is not None]
    n_ref, n_alt, n_oth = len(ref_r), len(alt_r), len(oth_r)
    vaf = round(n_alt / (n_ref + n_alt), 4) if n_ref + n_alt else None

    feats = dict(
        total_reads_at_site=len(reads), primary_depth=n_ref + n_alt + n_oth,
        ref_count=n_ref, alt_count=n_alt, other_base_count=n_oth, vaf_from_reads=vaf,
        ref_readend_dist=_agg([r["end_dist"] for r in ref_r]),
        ref_frac_within_30bp_of_end=round(
            sum(1 for r in ref_r if r["end_dist"] is not None and r["end_dist"] <= 30) / n_ref, 3) if n_ref else None,
        ref_frac_within_15bp_of_end=round(
            sum(1 for r in ref_r if r["end_dist"] is not None and r["end_dist"] <= 15) / n_ref, 3) if n_ref else None,
        read_lengths=_agg([r["qlen"] for r in prim]),
        alt_qpos_offsets=[r["offset"] for r in alt_r],
        ref_nm=_agg([r["nm"] for r in ref_r]),
        ref_frac_softclipped=round(
            sum(1 for r in ref_r if r["softclip"] > 0) / n_ref, 3) if n_ref else None,
        ref_read_table=[
            dict(strand=("-" if r["is_rev"] else "+"), bq=r["bq"], mapq=r["mapq"],
                 end_dist=r["end_dist"], nm=r["nm"], ref_start=r["ref_start"])
            for r in ref_r[:200]],
        other_read_table=[
            dict(strand=("-" if r["is_rev"] else "+"), bq=r["bq"], mapq=r["mapq"],
                 end_dist=r["end_dist"], nm=r["nm"], ref_start=r["ref_start"])
            for r in oth_r[:50]],
    )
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
                  note="modified extractor: adds ref end_dist/qlen/NM context")
    bt = bam_access.open_tumor()
    report["tumor"] = profile_sample(bt, a.chrom, a.pos, a.ref, a.alt); bt.close()
    bn = bam_access.open_normal()
    report["normal"] = profile_sample(bn, a.chrom, a.pos, a.ref, a.alt); bn.close()
    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)

    for tag in ("tumor", "normal"):
        s = report[tag]
        print(f"{tag.upper()}: refEndDist(med/min/max)={s['ref_readend_dist'].get('median')}/{s['ref_readend_dist'].get('min')}/{s['ref_readend_dist'].get('max')} "
              f"ref<=15bpEnd%={s['ref_frac_within_15bp_of_end']} ref<=30bpEnd%={s['ref_frac_within_30bp_of_end']} "
              f"readLen(med)={s['read_lengths'].get('median')} altOffsets={s['alt_qpos_offsets']} "
              f"refNM(med/max)={s['ref_nm'].get('median')}/{s['ref_nm'].get('max')} "
              f"refSoftclip%={s['ref_frac_softclipped']} other={s['other_base_count']}")


if __name__ == "__main__":
    main()