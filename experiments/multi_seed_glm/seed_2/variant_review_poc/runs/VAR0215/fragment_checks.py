#!/usr/bin/env python
"""VAR0215 fragment-layout check: are R1-forward and R2-reverse read populations at
the locus disjoint molecules (mates not overlapping the locus)? And fragment-level
alt concordance. Plus a joint likelihood comparison: real (common molecule VAF) vs
R2-strand-artifact model."""
import os, sys, json
import math
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr16", 35201211, "T", "C"
pos0 = POS1 - 1


def main():
    bt = bam_access.open_tumor()
    recs = []
    for col in bt.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                         max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is None or aln.query_sequence is None:
                continue
            recs.append(dict(qn=aln.query_name, base=aln.query_sequence[pr.query_position].upper(),
                             rev=aln.is_reverse, start=int(aln.reference_start),
                             mate_start=(int(aln.next_reference_start)
                                         if aln.next_reference_start is not None else None),
                             read_end=int(aln.reference_end) if aln.reference_end is not None else None))
    bt.close()
    # fragment grouping
    frags = {}
    for r in recs:
        frags.setdefault(r["qn"], []).append(r)
    n_frags = len(frags)
    both_cover = sum(1 for v in frags.values() if len(v) >= 2)
    # forward reads: does their mate (downstream) cover the locus?
    fwd_mate_covers = 0
    fwd_mate_starts = []
    for r in recs:
        if not r["rev"] and r["mate_start"] is not None:
            fwd_mate_starts.append(r["mate_start"])
    rev_mate_starts = [r["mate_start"] for r in recs if r["rev"] and r["mate_start"] is not None]
    out = dict(
        n_frags=n_frags, frags_with_both_reads_at_locus=both_cover,
        alt_frags=[{k: [x["base"] for x in v]} for k, v in frags.items()
                   if any(x["base"] == ALT for x in v)],
        # read-end coverage of R1 group: R1 read spans locus, its R2 spans (locus..R2_end)
        fwd_mate_start_min=min(fwd_mate_starts) if fwd_mate_starts else None,
        fwd_mate_start_max=max(fwd_mate_starts) if fwd_mate_starts else None,
        rev_mate_start_max=max(rev_mate_starts) if rev_mate_starts else None,
        n_fwd=len(fwd_mate_starts), n_rev=len(rev_mate_starts),
    )
    # joint likelihood under (a) real: single molecule VAF v; obs = 7 alt among R2-covered
    # molecules, 0 alt among 38 R1-covered molecules. (b) artifact: alt only on R2 reads.
    m_r1, alt_r1 = 38, 0          # forward reads at locus (ref)
    m_r2_ref, alt_r2 = 30, 7      # reverse reads at locus
    def ll_real(v):
        # each molecule contributes one read; v applies per molecule
        return (math.log(v) * alt_r2 + math.log(1 - v) * (m_r2_ref + m_r1 - alt_r1)
                + math.log(1 - v) * m_r1 if m_r1 > 0 else 0)
    def ll_real_exact(v):
        # log-likelihood of observing alt_r2/m_r2_ref among R2s and 0/m_r1 among R1s
        return (alt_r2 * math.log(v) + m_r2_ref * math.log(1 - v)
                + m_r1 * math.log(1 - v))
    v_hat = alt_r2 / (alt_r2 + m_r2_ref + m_r1)  # 7/75 molecule-level MLE (each mol once)
    ll_real_at_mle = ll_real_exact(v_hat)
    ll_artifact = (alt_r2 * math.log(alt_r2 / (alt_r2 + m_r2_ref)) + m_r2_ref * math.log(1 - alt_r2 / (alt_r2 + m_r2_ref)))
    out["likelihoods"] = dict(
        v_hat_molecule=round(v_hat, 4),
        loglik_real_at_mle=round(ll_real_at_mle, 4),
        loglik_artifact=round(ll_artifact, 4),
        bayes_factor_ln_artifact_over_real=round(ll_artifact - ll_real_at_mle, 3))
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "fragment_checks.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()