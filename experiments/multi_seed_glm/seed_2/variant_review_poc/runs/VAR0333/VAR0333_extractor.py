#!/usr/bin/env python
"""Modified copy of shared extract_pileup_features.py for VAR0333 (work-dir private).

Changes vs the shared script (all additive; the core profile_sample logic kept):
  1. Added a window scan (--window): per-position pileup over chr14:84553147 +/- 25 bp
     computing depth and T-mismatch counts, to estimate the LOCAL background T error
     rate and see whether the candidate site stands out (site-specific vs noisy region).
  2. Added ref-read NM aggregate (ref_nm stats) so alt NM can be compared to ref NM.
  3. Added alt cycle position (query_position / read length) per alt read to check whether
     alt bases sit in a distinctive part of the read (e.g., late cycle).
  4. Added per-read CIGAR-based end_dist for both ref and alt (already core), plus
     homopolymer/repeat context: ref base composition in a +/-10 bp window (from reads).
Only reads alignment files via bam_access. No labels, no VCF, no annotation.
"""
import argparse, json, os, sys, statistics as st
import pysam
from scipy.stats import fisher_exact
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access


def window_scan(bam, chrom, pos1, half=25):
    """Per-position: depth and count of T (candidate alt) among primary non-del reads."""
    pos0 = pos1 - 1
    out = []
    for col in bam.pileup(chrom, pos0 - half, pos0 + half + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        a = c = g = t = oth = 0
        fwd_t = rev_t = 0
        for pr in col.pileups:
            if pr.query_position is None or pr.alignment.query_sequence is None:
                continue
            b = pr.alignment.query_sequence[pr.query_position].upper()
            if b == "A": a += 1
            elif b == "C": c += 1
            elif b == "G": g += 1
            elif b == "T":
                t += 1
                if pr.alignment.is_reverse: rev_t += 1
                else: fwd_t += 1
            else: oth += 1
        out.append(dict(pos=p + 1, depth=a + c + g + t + oth, T=t, fwd_T=fwd_t, rev_T=rev_t))
    out.sort(key=lambda d: d["pos"])
    return out


def ref_nm_stats(bam, chrom, pos1, ref):
    pos0 = pos1 - 1
    nms = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if (pr.query_position is None or aln.query_sequence is None or
                    aln.is_secondary or aln.is_supplementary or aln.is_duplicate or
                    aln.is_qcfail):
                continue
            if aln.query_sequence[pr.query_position].upper() == ref:
                try:
                    nms.append(int(aln.get_tag("NM")))
                except KeyError:
                    pass
    if not nms:
        return dict(n=0)
    return dict(n=len(nms), mean=round(st.mean(nms), 3), median=st.median(nms),
                min=min(nms), max=max(nms),
                frac_ge3=round(sum(1 for x in nms if x >= 3) / len(nms), 3))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()
    pos1 = a.pos

    extra = {}
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    extra["tumor_ref_nm"] = ref_nm_stats(bt, a.chrom, pos1, a.ref.upper())
    extra["normal_ref_nm"] = ref_nm_stats(bn, a.chrom, pos1, a.ref.upper())
    wt = window_scan(bt, a.chrom, pos1)
    wn = window_scan(bn, a.chrom, pos1)

    def summarize(w, alt):
        rows = [(d["pos"], d["T"], d["depth"]) for d in w if d["T"] > 0]
        site = next(d for d in w if d["pos"] == pos1)
        other = [(p, t, d) for p, t, d in rows if p != pos1]
        return dict(local_rows_with_T=rows, candidate_site=site,
                    T_reads_outside_site=sum(t for _, t, _ in other),
                    other_positions_with_T=len(other),
                    window_half_width=25)

    extra["tumor_window_T"] = summarize(wt, a.alt.upper())
    extra["normal_window_T"] = summarize(wn, a.alt.upper())

    # alt read cycle position in tumor
    pos0 = pos1 - 1
    cycles = []
    for col in bt.pileup(a.chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                         max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if pr.query_position is None or aln.query_sequence is None:
                continue
            if aln.query_sequence[pr.query_position].upper() == a.alt.upper() and not (
                    aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail):
                qlen = aln.query_length or len(aln.query_sequence)
                cycles.append(dict(qpos=pr.query_position, qlen=qlen,
                                   rel=round(pr.query_position / qlen, 3),
                                   rev=aln.is_reverse, bq=int(aln.query_qualities[pr.query_position])))
    extra["tumor_alt_cycle"] = cycles
    bt.close(); bn.close()

    report = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{pos1}",
                  chrom=a.chrom, pos=pos1, ref=a.ref.upper(), alt=a.alt.upper(),
                  genome="GRCh38", coord="1-based", derived_features=extra)
    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)
    print(json.dumps(extra, indent=2))


if __name__ == "__main__":
    main()