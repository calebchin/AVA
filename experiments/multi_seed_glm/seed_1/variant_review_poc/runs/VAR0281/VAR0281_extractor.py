#!/usr/bin/env python
"""VAR0281 custom extractor -- extended read-level evidence at chr10:37507930 C>T.

Based on the shared extract_pileup_features.py but adds:
  - ref-read baseline NM distribution
  - per-alt-read cycle position of the variant base (relative read coords)
  - mate information / template ids / insert size for alt reads (duplicate-fragment check)
  - mismatch coordinate clustering on alt reads vs ref reads (misalignment signature)
  - indel presence in a +/-10bp window around the locus (indel-induced artifact context)
  - local sequence context around the locus
  - alt allele counts at low-BQ thresholds; strand binomial p for alt reads
  - reads-pair overlap check: do alt reads share fragments (same QNAME pairs)?
"""
import json, os, sys, statistics as st
import pysam
from scipy.stats import fisher_exact, binomtest

SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access

OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0281/custom_extra.json"
CHROM, POS1, REF, ALT = "chr10", 37507930, "C", "T"
POS0 = POS1 - 1


def collect(bam):
    """All primary+flagged reads at the site with local detail."""
    reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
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
                              rev=bool(aln.is_reverse), end_dist=end_dist, nm=nm,
                              qpos=qpos, qlen=aln.query_length,
                              qname=aln.query_name, ref_start=int(aln.reference_start),
                              mate_start=int(aln.next_reference_start) if aln.next_reference_start >= 0 else None,
                              tlen=int(aln.template_length),
                              dup=aln.is_duplicate, sec=aln.is_secondary, supp=aln.is_supplementary))
    return reads


def mismatch_positions(aln):
    """Return list of reference positions where the read differs from ref in the aligned
    portion, plus whether mismatches cluster near this locus."""
    diffs = []
    try:
        pairs = aln.get_aligned_pairs(with_seq=True)
    except Exception:
        return diffs
    for rp, qi, rbase in pairs:
        if rp is None or qi is None or aln.query_sequence is None or qi >= len(aln.query_sequence):
            continue
        qbase = aln.query_sequence[qi].upper()
        rbase = rbase.upper()
        if rbase == "N" or qbase.upper() == "N":
            continue
        if qbase.upper() != rbase:
            diffs.append(rp)
    return diffs


def window(bam, center0=POS0, flank=15):
    """Fetch reference sequence around locus and indel events near it."""
    seq = bam.fetch(CHROM, center0 - flank, center0 + flank + 1)
    indels = []
    for aln in seq:
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
            continue
        if aln.cigartuples:
            for op, l in aln.cigartuples:
                if op in (1, 2):  # I or D
                    span = aln.get_aligned_pairs()
                    for rp, _ in span:
                        if rp is not None and abs(rp - POS0) <= 15:
                            indels.append(dict(name=aln.query_name, op=int(op), length=l,
                                               start=int(aln.reference_start)))
                            break
    indel_n = len(indels)
    return indel_n, indels[:20]


def analyze(name, reads):
    prim = [r for r in reads if not (r["sec"] or r["supp"])]
    ref_r = [r for r in prim if r["base"] == REF]
    alt_r = [r for r in prim if r["base"] == ALT]
    oth = [r for r in prim if r["base"] not in (REF, ALT) and r["base"] is not None]

    # alt read cycle position
    cycles = []
    for r in alt_r:
        if r["qpos"] is not None and r["qlen"]:
            # qpos is in read coordinates of the stored sequence; for reverse reads the
            # stored seq is already the read's own orientation, so qpos works
            cycles.append({"qpos": r["qpos"], "qlen": r["qlen"],
                           "frac": round(r["qpos"] / max(r["qlen"], 1), 3)})
    # fragment-level clustering
    frag_starts = sorted(set(r["ref_start"] for r in alt_r))
    qnames = [r["qname"] for r in alt_r]
    # mate overlap: same qname pairs both carrying alt
    qn_counts = {}
    for r in qnames:
        qn_counts[r] = qn_counts.get(r, 0) + 1

    rep = dict(
        sample=name,
        primary_depth=len(ref_r) + len(alt_r) + len(oth),
        ref=len(ref_r), alt=len(alt_r), other=len(oth),
        alt_bq=[r["bq"] for r in alt_r],
        ref_bq_med=st.median([r["bq"] for r in ref_r]) if ref_r else None,
        alt_mapq=sorted(r["mapq"] for r in alt_r),
        ref_mapq_med=st.median([r["mapq"] for r in ref_r]) if ref_r else None,
        alt_strand_fwd=sum(1 for r in alt_r if not r["rev"]),
        alt_strand_rev=sum(1 for r in alt_r if r["rev"]),
        ref_strand_fwd=sum(1 for r in ref_r if not r["rev"]),
        ref_strand_rev=sum(1 for r in ref_r if r["rev"]),
        alt_nm=sorted(r["nm"] for r in alt_r),
        ref_nm_median=st.median([r["nm"] for r in ref_r]) if ref_r else None,
        ref_nm_max=max(r["nm"] for r in ref_r) if ref_r else None,
        alt_qpos=cycles,
        alt_fragment_starts=frag_starts,
        alt_qname_dup=qn_counts,
        alt_template_sizes=sorted(set(r["tlen"] for r in alt_r)),
        alt_mate_starts=sorted(set(r["mate_start"] for r in alt_r)),
        bases_other=dict((b, sum(1 for r in oth if r["base"] == b)) for b in {r["base"] for r in oth}),
    )
    if len(ref_r) and len(alt_r):
        p_alt_fwd = (rep["ref_strand_fwd"]) / max(len(ref_r), 1)
        rep["alt_strand_binom_p"] = round(float(
            binomtest(rep["alt_strand_fwd"], len(alt_r), p_alt_fwd).pvalue), 4)
    return rep


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    t_reads = collect(bt)
    n_reads = collect(bn)
    # ref baseline on a wide window: mismatches around alt locus (misaligned alt reads?)
    alt_aligns = [a for a in bt.fetch(CHROM, POS0 - 3, POS0 + 3)
                  if not a.is_secondary and not a.is_supplementary]
    alt_diffs = {}
    for a in alt_aligns:
        try:
            qpos = dict(zip(a.get_reference_positions(full_length=False),
                            range(len(a.query_sequence or ""))))
        except Exception:
            continue
        if POS0 in qpos:
            d = mismatch_positions(a)
            if a.query_sequence and a.query_qualities:
                # base at locus
                qi = qpos[POS0]
                base = a.query_sequence[qi].upper()
                if base in (REF, ALT):
                    alt_diffs[a.query_name] = dict(
                        base=base, diffs=d, n_diff=len(d),
                        diffs_within_20=sum(1 for x in d if abs(x - POS0) <= 20),
                        indel_nearby=any(abs(x - POS0) < 3 for x in d))
    indel_n, indels = window(bt)
    indel_n_n, _ = window(bn)

    report = dict(
        variant_id="VAR0281", locus=f"{CHROM}:{POS1}", ref=REF, alt=ALT,
        tumor=analyze("tumor", t_reads),
        normal=analyze("normal", n_reads),
        tumor_alt_read_diff_detail=list(alt_diffs.values()),
        tumor_indels_within_15bp=indel_n,
        tumor_indels_detail=indels,
        normal_indels_within_15bp=indel_n_n,
        tumor_alt_bq_weighted=dict(
            alt_bq_ge30=sum(1 for b in [r["bq"] for r in t_reads if r["base"] == ALT] if b >= 30),
            alt_bq_20_30=sum(1 for b in [r["bq"] for r in t_reads if r["base"] == ALT] if 20 <= b < 30),
            alt_bq_lt20=sum(1 for b in [r["bq"] for r in t_reads if r["base"] == ALT] if b < 20)),
    )
    bt.close(); bn.close()
    with open(OUT, "w") as fh:
        json.dump(report, fh, indent=2)
    # console summary
    t = report["tumor"]; n = report["normal"]
    print(json.dumps(dict(
        tumor=dict(alt=t["alt"], ref=t["ref"], depth=t["primary_depth"],
                   alt_bq=t["alt_bq"], alt_mapq=t["alt_mapq"], alt_nm=t["alt_nm"],
                   ref_nm_median=t["ref_nm_median"], ref_nm_max=t["ref_nm_max"],
                   alt_strand=(t["alt_strand_fwd"], t["alt_strand_rev"]),
                   alt_binom_p=t.get("alt_strand_binom_p"),
                   alt_qpos=t["alt_qpos"], frag_starts=t["alt_fragment_starts"],
                   tlen=t["alt_template_sizes"], mates=t["alt_mate_starts"],
                   other=t["bases_other"]),
        normal=dict(alt=n["alt"], depth=n["primary_depth"], other=n["bases_other"]),
        indels_t=indel_n, indels_n=indel_n_n,
        diff_detail=report["tumor_alt_read_diff_detail"][:8]), indent=1))


if __name__ == "__main__":
    main()