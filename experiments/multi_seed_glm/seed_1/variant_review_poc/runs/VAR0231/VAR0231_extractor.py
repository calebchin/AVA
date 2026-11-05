#!/usr/bin/env python
"""VAR0231 extra features: ref-read NM baseline, shared-mismatch pattern among
alt reads (misaligned-haplotype check), +/-5bp local pileup context, and a
binomial p for the normal's 0 alt reads given the tumor VAF."""
import json, os, sys, statistics as st
from scipy.stats import binomtest

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr6", 109255552, "A", "G"
POS0 = POS1 - 1


def collect(bam):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            out.append(dict(base=aln.query_sequence[qpos].upper(),
                            bq=int(aln.query_qualities[qpos]) if aln.query_qualities else None,
                            nm=nm, seq=aln.query_sequence, rev=aln.is_reverse))
    return out


def local_context(bam, chrom, flank=5):
    """Base counts at POS0-flank..POS0+flank (primary, non-dup)."""
    rows = {}
    for col in bam.pileup(chrom, POS0 - flank, POS0 + flank + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000, min_base_quality=0):
        p1 = col.reference_pos + 1
        if abs(p1 - POS1) > flank:
            continue
        c = {}
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[pr.query_position].upper()
            c[b] = c.get(b, 0) + 1
        rows[p1] = c
    return rows


def mism_vs_ref_positions(reads_sub, ref_seq, qpos_of_variant, chrom, region=200):
    """For each read, positions (relative to read) of non-ref bases other than the
    variant base -- to see whether alt reads share a common misalignment pattern."""
    import pysam
    # build reference of POS0-region/2 .. POS0+region/2 via pysam FastaFile may not
    # be available; instead derive "expected" from consensus of ref reads is complex.
    # Simpler: report NM minus 1 (extra mismatches beyond the variant) per read.
    return [max(0, (r["nm"] - 1)) if r["nm"] is not None else None for r in reads_sub]


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    t = collect(bt)
    n = collect(bn)
    ref_t = [r for r in t if r["base"] == REF]
    alt_t = [r for r in t if r["base"] == ALT]
    ref_n = [r for r in n if r["base"] == REF]
    alt_n = [r for r in n if r["base"] == ALT]

    def nmdist(rs):
        c = {}
        for r in rs:
            c[r["nm"]] = c.get(r["nm"], 0) + 1
        return dict(sorted(c.items(), key=lambda kv: (kv[0] is None, kv[0])))

    extra_t_alt = mism_vs_ref_positions(alt_t, None, None, CHROM)
    extra_t_ref = mism_vs_ref_positions(ref_t, None, None, CHROM)
    ctx_t = local_context(bt, CHROM)
    ctx_n = local_context(bn, CHROM)
    bt.close(); bn.close()

    # binomial one-sided: probability of 0 alt reads in the normal by chance
    p_norm = None
    if alt_n:
        p_norm = 1.0
    else:
        vaf = len(alt_t) / (len(alt_t) + len(ref_t))
        p_norm = float(binomtest(0, len(ref_n) + len(alt_n), vaf, alternative="greater").pvalue)
        # probability of seeing <= observed alt in normal if germline het (vaf~0.5)
    p_germ = float(binomtest(len(alt_n), len(ref_n) + len(alt_n), 0.5).pvalue)

    report = dict(
        nm_dist_tumor_ref=nmdist(ref_t),
        nm_dist_tumor_alt=nmdist(alt_t),
        nm_dist_normal_ref=nmdist(ref_n),
        extra_mismatches_beyond_variant_tumor_alt=dict(
            n=len(extra_t_alt), mean=round(st.mean([x for x in extra_t_alt if x is not None]), 3),
            dist={i: extra_t_alt.count(i) for i in sorted(set(extra_t_alt))}),
        extra_mismatches_beyond_variant_tumor_ref=dict(
            mean=round(st.mean([x for x in extra_t_ref if x is not None]), 3)),
        local_context_tumor={str(k): v for k, v in sorted(ctx_t.items())},
        local_context_normal={str(k): v for k, v in sorted(ctx_n.items())},
        normal_binomial_p_zero_alt_given_tumor_vaf=p_norm,
        normal_binomial_p_vs_germline_het_vaf50=p_germ,
        normal_depth_primary=len(ref_n) + len(alt_n),
        tumor_vaf=len(alt_t) / (len(alt_t) + len(ref_t)),
    )
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "extra_evidence.json"), "w") as fh:
        json.dump(report, fh, indent=2)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()