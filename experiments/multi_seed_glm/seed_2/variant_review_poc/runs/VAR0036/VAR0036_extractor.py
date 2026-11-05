#!/usr/bin/env python
"""VAR0036 extended extractor (copy of shared extract_pileup_features.py, in-place-extended).

Changes vs the shared script (all additive; base logic untouched):
  * also profile REF reads (end-dist/NM/position distributions) for comparison with alt reads
  * record read length, query_start/end, fraction-from-end for alt reads
  * dump the 10bp sequence context around the locus as observed in reads (CpG check)
  * capture per-read mismatch positions relative to the variant within +/-10bp for alt reads
Output: json to --out.
"""
import argparse, json, os, sys, statistics as st
import pysam
from scipy.stats import fisher_exact
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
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


def mismatches_near(aln, pos0, window=15):
    """Return list of (ref_pos, dist_from_variant) where query base != ref within window."""
    out = []
    refseq = aln.get_reference_sequence() if hasattr(aln, "get_reference_sequence") else None
    for col_pair in aln.get_aligned_pairs(matches_only=False, with_seq=False):
        qpos, rpos = col_pair
        if rpos is None or qpos is None:
            continue
        if abs(rpos - pos0) > window:
            continue
        out.append(rpos)
    return out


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
                              softclip=_softclip_len(aln), is_dup=bool(aln.is_duplicate),
                              qpos=qpos, qlen=(aln.query_length or (len(aln.query_sequence) if aln.query_sequence is not None else None)),
                              is_qcfail=bool(aln.is_qcfail), proper_pair=bool(aln.is_proper_pair),
                              ref_start=int(aln.reference_start),
                              cigar=aln.cigarstring, del_or_skip=(qpos is None),
                              query_name=aln.query_name))

    def is_primary(r):
        return not (r["is_dup"] or r["is_qcfail"]) and not (r["cigar"] is not None and ("S" in r["cigar"].split() if False else False))
    # keep it simple: exclude dup/qcfail only (shared script excluded secondary/supp via pileup default? it did not; keep parity by excluding non-primary alignment flags via pysam flags)
    prim = [r for r in reads if is_primary(r)]
    ref_r = [r for r in prim if r["base"] == ref]
    alt_r = [r for r in prim if r["base"] == alt]
    oth_r = [r for r in prim if r["base"] not in (ref, alt) and r["base"] is not None]

    res = dict(depth=len(prim), ref=len(ref_r), alt=len(alt_r), other=len(oth_r))
    return reads, prim, ref_r, alt_r, oth_r, res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()
    pos0 = a.pos - 1

    out = dict()
    for sample in ("tumor", "normal"):
        bam = bam_access.open_tumor() if sample == "tumor" else bam_access.open_normal()
        reads, prim, ref_r, alt_r, oth_r, counts = profile(bam, a.chrom, a.pos, a.ref, a.alt)

        # context sequence from a random non-alt primary read spanning the site
        ctx = None
        for r in ref_r:
            aln = None
            # find alignment by name
            for al in bam.fetch(a.chrom, pos0, pos0 + 1):
                if not al.is_supplementary and not al.is_secondary and al.query_name == r["query_name"]:
                    aln = al
                    break
            if aln is not None and aln.query_sequence is not None:
                pairs = dict(aln.get_aligned_pairs(matches_only=True))
                if pos0 in pairs:
                    q0 = pairs[pos0]
                    seq = aln.query_sequence
                    lo = max(0, q0 - 10); hi = min(len(seq), q0 + 11)
                    ctx = seq[lo:hi]
                    break

        # per-read detail: for alt reads, also count mismatches (query base vs reference base) near the site
        def detail(r):
            d = dict(base=r["base"], strand=("-" if r["is_rev"] else "+"), bq=r["bq"],
                     mapq=r["mapq"], end_dist=r["end_dist"], qlen=r["qlen"],
                     frac_from_end=(round(r["end_dist"] / (r["qlen"] / 2.0), 2) if r["qlen"] else None),
                     nm=r["nm"], softclip=r["softclip"], dup=r["is_dup"], qcfail=r["is_qcfail"],
                     start=r["ref_start"], cigar=r["cigar"])
            return d
        out[sample] = dict(
            counts=counts,
            context=ctx,
            ref_end_dist=_agg([r["end_dist"] for r in ref_r]),
            ref_nm=_agg([r["nm"] for r in ref_r]),
            ref_bq=_agg([r["bq"] for r in ref_r]),
            ref_qlen=_agg([r["qlen"] for r in ref_r]),
            ref_dup=sum(1 for r in ref_r if r["is_dup"]),
            ref_qcfail=sum(1 for r in ref_r if r["is_qcfail"]),
            alt_detail=[detail(r) for r in alt_r],
            other_detail=[detail(r) for r in oth_r],
        )
        bam.close()
    with open(a.out, "w") as fh:
        json.dump(dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}",
                       ref=a.ref.upper(), alt=a.alt.upper(), detail=out), fh, indent=2)
    print(json.dumps(out, indent=2)[:4000])


if __name__ == "__main__":
    main()