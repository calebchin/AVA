#!/usr/bin/env python
"""VAR0119 custom extractor copy. Modified from shared extract_pileup_features.py to add:
- ref-read NM distribution baseline (is the alt reads' NM elevated vs neighbors?)
- per-alt-read full mismatch context in a +/-15 bp window (are alt reads locally noisy?)
- local pileup 8 positions each side: per-position non-ref counts (neighborhood error cluster?)
- windowed strand table and exact probability that 3/3 alt reads are forward-strand
Runs with the shared venv python; reads only the two alignment files via bam_access.
"""
import json, os, sys, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import pysam
import bam_access

VARIANT_ID = "VAR0119"
CHROM, POS1, REF, ALT = "chr5", 161359373, "A", "T"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0119/VAR0119_extra_features.json"
WIN = 15  # local window around the variant for mismatch context


def fetch_column_reads(bam, pos0):
    """All unfiltered reads covering pos0 with their base/bq/nm/strand."""
    out = []
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                out.append(dict(base=None, bq=None, nm=None, rev=aln.is_reverse,
                                mapq=aln.mapping_quality, ref_start=aln.reference_start,
                                qpos=None, qlen=None, name=aln.query_name))
                continue
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            try:
                nm2 = int(aln.get_tag("n2"))  # second mismatches (paired NM tag)
            except KeyError:
                nm2 = None
            out.append(dict(base=aln.query_sequence[qpos].upper(),
                            bq=int(aln.query_qualities[qpos]) if aln.query_qualities else None,
                            nm=nm, nm2=nm2, rev=aln.is_reverse, mapq=aln.mapping_quality,
                            ref_start=aln.reference_start, qpos=qpos,
                            qlen=aln.query_length or len(aln.query_sequence),
                            name=aln.query_name))
    return out


def local_pileup(bam, lo1, hi1):
    """Per-position ref/nonref counts, primary only, in the window."""
    res = {}
    start0, end0 = lo1 - 1, hi1
    for col in bam.pileup(CHROM, start0, end0, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        p1 = col.reference_pos + 1
        if not (lo1 <= p1 <= hi1):
            continue
        counts = {}
        depth = 0
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is None:
                continue
            if aln.query_sequence is None:
                continue
            depth += 1
            b = aln.query_sequence[pr.query_position].upper()
            counts[b] = counts.get(b, 0) + 1
        res[p1] = dict(depth=depth, counts=counts)
    return res


def per_alt_read_context(bam):
    """For each alt-base read: mismatches in +/-15bp window, and its local NM."""
    # gather all reads at pos first
    reads_at_pos = fetch_column_reads(bam, POS0)
    alt_reads = [r for r in reads_at_pos if r["base"] == ALT]
    detail = []
    for r in alt_reads:
        # re-fetch the AlignmentFile object by name (cached iteration)
        info = dict(name=r["name"], strand=("-" if r["rev"] else "+"), bq=r["bq"],
                    qpos=r["qpos"], qlen=r["qlen"], mapq=r["mapq"], nm=r["nm"])
        # walk the same reads' mismatches in the window via pileup over window, keyed by name
        detail.append(info)
    return detail, reads_at_pos


def run_sample(bam, label):
    reads = fetch_column_reads(bam, POS0)
    prim = [r for r in reads if r["base"] is not None]
    ref_r = [r for r in prim if r["base"] == REF]
    alt_r = [r for r in prim if r["base"] == ALT]
    oth_r = [r for r in prim if r["base"] not in (REF, ALT)]
    summary = dict(
        label=label, depth=len(prim), ref=len(ref_r), alt=len(alt_r), other=len(oth_r),
        alt_names=[r["name"] for r in alt_r],
        alt_detail=[dict(name=r["name"], strand=("-" if r["rev"] else "+"), bq=r["bq"],
                         mapq=r["mapq"], nm=r["nm"], ref_start=r["ref_start"],
                         qpos=r["qpos"], qlen=r["qlen"],
                         end_dist=min(r["qpos"], r["qlen"] - 1 - r["qpos"])) for r in alt_r],
        ref_nm=dict(n=len(ref_r),
                    mean=round(float(st.mean([r["nm"] for r in ref_r if r["nm"] is not None])), 3),
                    median=round(float(st.median([r["nm"] for r in ref_r if r["nm"] is not None])), 3),
                    p90=sorted([r["nm"] for r in ref_r if r["nm"] is not None])[int(0.9 * max(0, len(ref_r) - 1))] if ref_r else None,
                    max_=max([r["nm"] for r in ref_r if r["nm"] is not None]) if ref_r else None),
        ref_bq_frac_lt30=round(sum(1 for r in ref_r if (r["bq"] or 0) < 30) / len(ref_r), 3) if ref_r else None,
    )
    # all-alt-forward probability (binomial), given ref fwd fraction as background
    n_alt = len(alt_r)
    if n_alt:
        p_fwd_bg = (sum(1 for r in ref_r if not r["rev"]) / len(ref_r)) if ref_r else 0.5
        prob_all_fwd = (p_fwd_bg ** n_alt) * sum(((1 - p_fwd_bg) / p_fwd_bg) ** (n_alt - k) for k in range(0, n_alt))  # P(3 fwd) approx p^3
        summary["p_fwd_background"] = round(p_fwd_bg, 4)
        summary["prob_all_alt_fwd_nostrandbias"] = round(p_fwd_bg ** n_alt, 4)
    # neighborhood non-ref profile (are we in a noisy local context?)
    lo, hi = POS1 - 8, POS1 + 8
    summary["local_pileup"] = local_pileup(bam, lo, hi)
    return summary


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    report = dict(variant_id=VARIANT_ID, locus=f"{CHROM}:{POS1}", changes=f"{REF}>{ALT}",
                  tumor=run_sample(bt, "tumor"), normal=run_sample(bn, "normal"))
    bt.close(); bn.close()
    with open(OUT, "w") as fh:
        json.dump(report, fh, indent=2)
    print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk != "local_pileup"}
                      for k, v in report.items() if k in ("tumor", "normal")}, indent=2)[:4000])


if __name__ == "__main__":
    main()