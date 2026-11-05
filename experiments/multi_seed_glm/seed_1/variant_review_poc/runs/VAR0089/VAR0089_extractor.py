#!/usr/bin/env python
"""Modified copy of extract_pileup_features.py for VAR0089 supplementary features.

Changes vs the shared script (this file lives in the agent's own run dir;
the shared script was not touched):
  * adds ref-read NM / softclip baselines (to compare misalignment burden of
    alt reads vs the local background)
  * adds alt-base query-offset distribution along the read (fractions 0-1),
    to see whether alt base sits at a fixed offset (recurrent-error signature)
  * adds mate-distance / pair info for alt reads
  * adds alt-allele counts at the 8 flanking positions (context pileup),
    to detect a neighboring misalignment hotspot
  * adds tumor-vs-normal alt evidence at flanking positions
"""
import json, os, sys, statistics as st, argparse
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr7", 154400040, "T", "G"
POS0 = POS1 - 1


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


def read_col(bam, pos0):
    out = []
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            out.append(pr)
    return out


def profile(bam, pos0):
    prim = []
    for pr in read_col(bam, pos0):
        aln = pr.alignment
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
            continue
        qpos = pr.query_position
        if qpos is None:
            continue
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            nm = None
        qlen = aln.query_length or len(aln.query_sequence)
        b = aln.query_sequence[qpos].upper() if aln.query_sequence else None
        if b is None:
            continue
        prim.append(dict(base=b, qpos=qpos, qlen=qlen, nm=nm,
                         sc=softclip_len(aln), mapq=aln.mapping_quality,
                         rev=aln.is_reverse,
                         tlen=int(aln.template_length)))
    ref_r = [r for r in prim if r["base"] == REF]
    alt_r = [r for r in prim if r["base"] == ALT]
    return prim, ref_r, alt_r


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    prim_t, ref_t, alt_t = profile(bt, POS0)
    prim_n, ref_n, alt_n = profile(bn, POS0)
    rep = dict(variant_id="VAR0089_supplementary", locus=f"{CHROM}:{POS1}", ref=REF, alt=ALT)

    rep["tumor_ref_nm"] = agg([r["nm"] for r in ref_t])
    rep["tumor_ref_softclip"] = agg([r["sc"] for r in ref_t])
    rep["tumor_alt_offset_frac"] = agg([r["qpos"] / (r["qlen"] - 1) for r in alt_t])
    rep["tumor_alt_abs_qpos"] = agg([r["qpos"] for r in alt_t])
    rep["tumor_read_len"] = agg([r["qlen"] for r in prim_t])
    # tlen spread among alt reads (fragment-size structure)
    rep["tumor_alt_tlen_abs"] = agg([abs(r["tlen"]) for r in alt_t if r["tlen"] != 0])
    rep["tumor_ref_tlen_abs"] = agg([abs(r["tlen"]) for r in ref_t if r["tlen"] != 0])
    # alt counts per read offset bin (10% bins)
    bins = [0] * 10
    for r in alt_t:
        f = r["qpos"] / (r["qlen"] - 1)
        bins[min(9, int(f * 10))] += 1
    rep["tumor_alt_offset_bins_10pct"] = bins
    # NM=1 alt reads: check their single extra mismatch? NM includes the alt itself,
    # so NM==1 means the alt base is the ONLY mismatch -> clean reads.
    rep["tumor_alt_nm_hist"] = {str(k): sum(1 for r in alt_t if r["nm"] == k) for k in sorted({r["nm"] for r in alt_t})}
    rep["tumor_ref_nm_hist"] = {str(k): sum(1 for r in ref_t if r["nm"] == k) for k in sorted({r["nm"] for r in ref_t})[:6]}
    # flanking context: alt/ref/other base counts at +-1..8 bp in tumor and normal
    flank = {}
    for d in range(-8, 9):
        if d == 0:
            continue
        p0 = POS0 + d
        def counts(bam):
            c = dict(ref=0, alt=0, other=0, n=0)
            for pr in read_col(bam, p0):
                aln = pr.alignment
                if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                    continue
                qpos = pr.query_position
                if qpos is None or not aln.query_sequence:
                    continue
                b = aln.query_sequence[qpos].upper()
                c["n"] += 1
                if b == REF:
                    c["ref"] += 1
                elif b == ALT:
                    c["alt"] += 1
                else:
                    c["other"] += 1
            return c
        ct = counts(bt)
        cn = counts(bn)
        flank[str(d)] = dict(tumor=ct, normal=cn)
    rep["flanking_alt_context"] = flank
    bt.close(); bn.close()

    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence.json")
    with open(out) as fh:
        base = json.load(fh)
    base["supplementary"] = rep
    with open(out, "w") as fh:
        json.dump(base, fh, indent=2)
    print(json.dumps(rep, indent=2))
    print(f"# merged into {out}")


if __name__ == "__main__":
    main()